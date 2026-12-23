/*
 * Sender-based pressure routing for Aqua-Sim NG, as used in the STAMP article.
 *
 *   RE-PBR-type single-relay forwarding (Khasawneh et al. 2018) from a hello-based
 *   neighbour table. Near = true gives the nearest rule (link quality decreasing with
 *   distance); RankDepth = true gives the greedy rule (largest depth advance).
 *
 * Statistics are kept in static counters.
 */
#ifndef AQUA_SIM_ROUTING_PBRX_H
#define AQUA_SIM_ROUTING_PBRX_H

#include "aqua-sim-routing.h"
#include "aqua-sim-address.h"
#include "ns3/header.h"
#include "ns3/tag.h"
#include "ns3/random-variable-stream.h"
#include "ns3/event-id.h"
#include <map>
#include <set>
#include <deque>
#include <vector>
#include <cstring>
#include <string>

namespace ns3 {

/* Per-packet transmit range / power, read by AquaSimPhyCmn (power control). */
class PbrxTxTag : public Tag
{
public:
  PbrxTxTag () : m_range (-1), m_power (0) {}
  static TypeId GetTypeId (void);
  virtual TypeId GetInstanceTypeId (void) const;
  virtual uint32_t GetSerializedSize (void) const { return 16; }
  virtual void Serialize (TagBuffer i) const { i.WriteDouble (m_range); i.WriteDouble (m_power); }
  virtual void Deserialize (TagBuffer i) { m_range = i.ReadDouble (); m_power = i.ReadDouble (); }
  virtual void Print (std::ostream &os) const { os << "range=" << m_range << " power=" << m_power; }
  double m_range;
  double m_power;
};

class PbrxHeader : public Header
{
public:
  enum { DATA = 0, HELLO = 1, ACK = 2, PROBE = 3, PREPLY = 4, HOLE = 5, BEACON = 6, SINKACK = 7 };
  PbrxHeader ();
  static TypeId GetTypeId (void);
  virtual TypeId GetInstanceTypeId (void) const;
  virtual uint32_t GetSerializedSize (void) const;
  virtual void Serialize (Buffer::Iterator start) const;
  virtual uint32_t Deserialize (Buffer::Iterator start);
  virtual void Print (std::ostream &os) const;

  uint8_t type;
  uint16_t sender;      // node index of the transmitter
  uint16_t src;         // origin (node index)
  uint32_t seq;
  double gen;           // generation time (s)
  double depth;         // sender depth (pressure)
  double energy;        // sender residual energy
  double succ;          // unused (always 1)
  double txRange;       // range/power level used for this transmission
  double ival;          // hello: interval until the sender's next hello (neighbour expiry)
  uint8_t ok;           // sender has a route (void flag)
  std::vector<uint16_t> relays;          // ordered relay set / intended receiver
  std::vector<std::pair<uint16_t, float>> nbrs;   // unused (always empty)
};

struct PbrxNbr
{
  double t = -1, depth = 0, dist = 0, energy = 0, succ = 1, ival = 0;
  bool ok = true;
};

class AquaSimPbrx : public AquaSimRouting
{
public:
  static TypeId GetTypeId (void);
  AquaSimPbrx ();
  virtual ~AquaSimPbrx ();
  virtual bool Recv (Ptr<Packet> packet, const Address &dest, uint16_t protocolNumber);
  virtual int64_t AssignStreams (int64_t stream);

  void Start (uint16_t index, bool isSink);

  // ---- global (static) state shared by all nodes of one run
  static std::vector<AquaSimPbrx*> s_nodes;   // by index
  static uint16_t s_numSensors;
  static uint64_t s_gen, s_deliv, s_tx, s_probe, s_hello, s_dup;
  static double s_delaySum, s_ctrlEnergy;
  static std::set<std::pair<uint16_t, uint32_t>> s_delivered;
  static uint64_t s_txType[8], s_retx, s_dropRetx, s_dropVoid, s_rxOk, s_rxLinkLoss;
  static uint64_t s_winGen, s_winDel, s_backupFwd;
  static uint64_t s_phyRxN, s_phyRxErr; static double s_phyRxT, s_phyTxT;
  static void ResetStats ();
  static void Report ();
  static std::map<std::pair<uint16_t, uint32_t>, std::string> s_last;
  static const char *s_why;
  static uint64_t s_dupAck;

  double ResidualEnergy ();
  bool Dead ();
  double Depth ();
  Vector Pos ();
  bool m_isSink;
  uint16_t m_index;

  void GenData ();
  void Tick ();          // called every 10 s by the scenario (no action)

private:
  // configuration
  double m_R, m_helloInt, m_retime, m_slot, m_tPkt, m_sigmaD, m_txPowerW, m_e0;
  bool m_acoustic;
  bool m_useOk = true;
  bool m_fullPhase = false;
  bool m_rankDepth = false;
  double m_jitter = 0.0;
  bool m_near = false;   // link-quality term decreasing with distance (nearest rule)
  double m_SL, m_freq, m_rate;
  uint32_t m_dataBytes, m_helloBytes, m_ackBytes, m_ctrlBytes;
  int m_retx;

  Ptr<UniformRandomVariable> m_uni;
  Ptr<NormalRandomVariable> m_norm;

  std::map<uint16_t, PbrxNbr> m_nit;
  std::set<std::pair<uint16_t, uint32_t>> m_seen;
  std::set<std::pair<uint16_t, uint32_t>> m_custody;   // packets this node took responsibility for

  // sender-side stop-and-wait
  struct Pending { PbrxHeader h; int attempt = 0; int rec = 0; std::set<uint16_t> excl; bool active = false; };
  Pending m_pend;
  std::deque<PbrxHeader> m_queue;
  EventId m_ackTimer;
  double m_lastData = -1;
  EventId m_helloEvent;
  double m_sinkHello = 20.0;   // hello period of the sinks (s)

  // helpers
  void Transmit (PbrxHeader h, uint32_t bytes, double range);
  void ScheduleHello (double delay);
  void SendHello ();
  void TrySend ();
  void SendCurrent ();
  void AckTimeout (uint32_t token);
  void Confirmed ();
  void QueueAck (const PbrxHeader &h);
  void Observe (const PbrxHeader &h, double dist);
  bool HasRoute ();
  void Deliver (const PbrxHeader &h);
  void Monitor ();
  double Psr (double d, double range, double bits = 512);
  bool Fresh (const PbrxNbr &e, double now) const;
  void DropCustody (const PbrxHeader &h);
  double Gain (double range);
  bool ChooseRelays (PbrxHeader &h, double &range);
  std::vector<std::tuple<uint16_t, double, double, double, bool, double>> View ();
  uint32_t m_token = 0;
};

}  // namespace ns3
#endif
