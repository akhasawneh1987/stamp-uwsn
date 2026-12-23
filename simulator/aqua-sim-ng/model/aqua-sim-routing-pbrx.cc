/*
 * Sender-based pressure routing for Aqua-Sim NG (STAMP article) — see aqua-sim-routing-pbrx.h
 */
#include "aqua-sim-routing-pbrx.h"
#include "aqua-sim-header.h"
#include "aqua-sim-net-device.h"
#include "aqua-sim-energy-model.h"
#include "ns3/log.h"
#include "ns3/simulator.h"
#include "ns3/mobility-model.h"
#include "ns3/double.h"
#include "ns3/integer.h"
#include "ns3/uinteger.h"
#include "ns3/boolean.h"
#include <cmath>
#include <algorithm>
#include <tuple>

namespace ns3 {

NS_LOG_COMPONENT_DEFINE ("AquaSimPbrx");
NS_OBJECT_ENSURE_REGISTERED (AquaSimPbrx);
NS_OBJECT_ENSURE_REGISTERED (PbrxHeader);
NS_OBJECT_ENSURE_REGISTERED (PbrxTxTag);

// ------------------------------------------------------------------ tag / header
TypeId PbrxTxTag::GetTypeId (void)
{
  static TypeId tid = TypeId ("ns3::PbrxTxTag").SetParent<Tag> ().AddConstructor<PbrxTxTag> ();
  return tid;
}
TypeId PbrxTxTag::GetInstanceTypeId (void) const { return GetTypeId (); }

PbrxHeader::PbrxHeader ()
  : type (DATA), sender (0), src (0), seq (0), gen (0), depth (0), energy (0), succ (1),
    txRange (0), ival (0), ok (1) {}

TypeId PbrxHeader::GetTypeId (void)
{
  static TypeId tid = TypeId ("ns3::PbrxHeader").SetParent<Header> ().AddConstructor<PbrxHeader> ();
  return tid;
}
TypeId PbrxHeader::GetInstanceTypeId (void) const { return GetTypeId (); }

uint32_t PbrxHeader::GetSerializedSize (void) const
{
  return 1 + 2 + 2 + 4 + 8 * 6 + 1 + 1 + 2 * relays.size () + 2 + 6 * nbrs.size ();
}

void PbrxHeader::Serialize (Buffer::Iterator i) const
{
  auto wd = [&] (double v) { uint64_t u; memcpy (&u, &v, 8); i.WriteHtonU64 (u); };
  i.WriteU8 (type); i.WriteHtonU16 (sender); i.WriteHtonU16 (src); i.WriteHtonU32 (seq);
  wd (gen); wd (depth); wd (energy); wd (succ); wd (txRange); wd (ival);
  i.WriteU8 (ok);
  i.WriteU8 ((uint8_t) relays.size ());
  for (auto r : relays) i.WriteHtonU16 (r);
  i.WriteHtonU16 ((uint16_t) nbrs.size ());
  for (auto &n : nbrs) { i.WriteHtonU16 (n.first); float f = n.second; uint32_t u; memcpy (&u, &f, 4); i.WriteHtonU32 (u); }
}

uint32_t PbrxHeader::Deserialize (Buffer::Iterator i)
{
  auto rd = [&] () { uint64_t u = i.ReadNtohU64 (); double v; memcpy (&v, &u, 8); return v; };
  type = i.ReadU8 (); sender = i.ReadNtohU16 (); src = i.ReadNtohU16 (); seq = i.ReadNtohU32 ();
  gen = rd (); depth = rd (); energy = rd (); succ = rd (); txRange = rd (); ival = rd ();
  ok = i.ReadU8 ();
  uint8_t n = i.ReadU8 ();
  relays.clear ();
  for (int k = 0; k < n; k++) relays.push_back (i.ReadNtohU16 ());
  uint16_t m = i.ReadNtohU16 ();
  nbrs.clear ();
  for (int k = 0; k < m; k++)
    {
      uint16_t id = i.ReadNtohU16 (); uint32_t u = i.ReadNtohU32 (); float f; memcpy (&f, &u, 4);
      nbrs.push_back ({id, f});
    }
  return GetSerializedSize ();
}

void PbrxHeader::Print (std::ostream &os) const
{
  os << "type=" << (int) type << " sender=" << sender << " src=" << src << " seq=" << seq;
}

// ------------------------------------------------------------------ statics
std::vector<AquaSimPbrx*> AquaSimPbrx::s_nodes;
uint16_t AquaSimPbrx::s_numSensors = 0;
uint64_t AquaSimPbrx::s_gen = 0, AquaSimPbrx::s_deliv = 0, AquaSimPbrx::s_tx = 0,
         AquaSimPbrx::s_probe = 0, AquaSimPbrx::s_hello = 0, AquaSimPbrx::s_dup = 0;
double AquaSimPbrx::s_delaySum = 0, AquaSimPbrx::s_ctrlEnergy = 0;
std::set<std::pair<uint16_t, uint32_t>> AquaSimPbrx::s_delivered;
std::map<std::pair<uint16_t, uint32_t>, std::string> AquaSimPbrx::s_last;
std::map<std::pair<uint16_t, uint32_t>, std::string> s_hist;
#define TRK(h, what) do { if (s_trk) { s_last[std::make_pair ((h).src, (h).seq)] = (what); \
  char b_[96]; snprintf (b_, 96, " %.2f:%u:%s", Simulator::Now ().GetSeconds (), m_index, std::string (what).c_str ()); \
  s_hist[std::make_pair ((h).src, (h).seq)] += b_; } } while (0)
static bool s_trk = getenv ("PBRX_TRK") != nullptr;
uint64_t AquaSimPbrx::s_txType[8] = {0}, AquaSimPbrx::s_retx = 0, AquaSimPbrx::s_dropRetx = 0,
         AquaSimPbrx::s_dropVoid = 0, AquaSimPbrx::s_rxOk = 0, AquaSimPbrx::s_rxLinkLoss = 0;
uint64_t AquaSimPbrx::s_winGen = 0, AquaSimPbrx::s_winDel = 0, AquaSimPbrx::s_backupFwd = 0;
uint64_t AquaSimPbrx::s_phyRxN = 0, AquaSimPbrx::s_phyRxErr = 0; double AquaSimPbrx::s_phyRxT = 0, AquaSimPbrx::s_phyTxT = 0;

void AquaSimPbrx::ResetStats ()
{
  s_nodes.clear (); s_numSensors = 0;
  s_gen = s_deliv = s_tx = s_probe = s_hello = s_dup = 0;
  s_delaySum = s_ctrlEnergy = 0; s_delivered.clear (); s_winGen = s_winDel = 0;
  for (auto &x : s_txType) x = 0;
  s_retx = s_dropRetx = s_dropVoid = s_rxOk = s_rxLinkLoss = 0;
}

TypeId AquaSimPbrx::GetTypeId (void)
{
  static TypeId tid = TypeId ("ns3::AquaSimPbrx")
    .SetParent<AquaSimRouting> ()
    .AddConstructor<AquaSimPbrx> ()
    .AddAttribute ("Range", "Max range (m)", DoubleValue (250), MakeDoubleAccessor (&AquaSimPbrx::m_R), MakeDoubleChecker<double> ())
    .AddAttribute ("HelloInterval", "Fixed hello interval (s)", DoubleValue (100), MakeDoubleAccessor (&AquaSimPbrx::m_helloInt), MakeDoubleChecker<double> ())
    .AddAttribute ("Retime", "ACK timeout (s)", DoubleValue (1.0), MakeDoubleAccessor (&AquaSimPbrx::m_retime), MakeDoubleChecker<double> ())
    .AddAttribute ("SigmaD", "Ranging error (m)", DoubleValue (5.0), MakeDoubleAccessor (&AquaSimPbrx::m_sigmaD), MakeDoubleChecker<double> ())
    .AddAttribute ("TxPowerW", "Full transmit power (W)", DoubleValue (2.0), MakeDoubleAccessor (&AquaSimPbrx::m_txPowerW), MakeDoubleChecker<double> ())
    .AddAttribute ("E0", "Initial energy (J)", DoubleValue (100.0), MakeDoubleAccessor (&AquaSimPbrx::m_e0), MakeDoubleChecker<double> ())
    .AddAttribute ("Acoustic", "true: Thorp/noise PSR per link; false: range (disk) channel",
                   BooleanValue (true), MakeBooleanAccessor (&AquaSimPbrx::m_acoustic), MakeBooleanChecker ())
    .AddAttribute ("SL", "Source level (dB)", DoubleValue (112), MakeDoubleAccessor (&AquaSimPbrx::m_SL), MakeDoubleChecker<double> ())
    .AddAttribute ("FreqKHz", "Carrier (kHz)", DoubleValue (10), MakeDoubleAccessor (&AquaSimPbrx::m_freq), MakeDoubleChecker<double> ())
    .AddAttribute ("Rate", "Bit rate (bps)", DoubleValue (10000), MakeDoubleAccessor (&AquaSimPbrx::m_rate), MakeDoubleChecker<double> ())
    .AddAttribute ("DataBytes", "Data packet size", UintegerValue (64), MakeUintegerAccessor (&AquaSimPbrx::m_dataBytes), MakeUintegerChecker<uint32_t> ())
    .AddAttribute ("HelloBytes", "Hello size (bytes)", UintegerValue (64), MakeUintegerAccessor (&AquaSimPbrx::m_helloBytes), MakeUintegerChecker<uint32_t> ())
    .AddAttribute ("AckBytes", "ACK size", UintegerValue (8), MakeUintegerAccessor (&AquaSimPbrx::m_ackBytes), MakeUintegerChecker<uint32_t> ())
    .AddAttribute ("CtrlBytes", "PROBE/REPLY/BEACON/HOLE size", UintegerValue (64), MakeUintegerAccessor (&AquaSimPbrx::m_ctrlBytes), MakeUintegerChecker<uint32_t> ())
    .AddAttribute ("Retx", "Retransmissions", IntegerValue (3), MakeIntegerAccessor (&AquaSimPbrx::m_retx), MakeIntegerChecker<int> ())
    .AddAttribute ("SinkHello", "Hello period of the sinks (s)", DoubleValue (20.0), MakeDoubleAccessor (&AquaSimPbrx::m_sinkHello), MakeDoubleChecker<double> ())
    .AddAttribute ("RankDepth", "Greedy rule: pick the largest depth advance instead of the route cost", BooleanValue (false), MakeBooleanAccessor (&AquaSimPbrx::m_rankDepth), MakeBooleanChecker ())
    .AddAttribute ("HelloJitter", "Relative hello jitter (uniform +-)", DoubleValue (0.0), MakeDoubleAccessor (&AquaSimPbrx::m_jitter), MakeDoubleChecker<double> ())
    .AddAttribute ("FullPhase", "First hello at a uniform time in [0, HelloInterval] instead of [0, 10] s", BooleanValue (false), MakeBooleanAccessor (&AquaSimPbrx::m_fullPhase), MakeBooleanChecker ())
    .AddAttribute ("UseRouteFlag", "Exclude neighbours that advertise no route (route bit)", BooleanValue (true), MakeBooleanAccessor (&AquaSimPbrx::m_useOk), MakeBooleanChecker ())
    .AddAttribute ("Near", "Nearest rule: link quality decreases with distance (cost term d/dmax instead of 1-d/dmax)", BooleanValue (false), MakeBooleanAccessor (&AquaSimPbrx::m_near), MakeBooleanChecker ());
  return tid;
}

AquaSimPbrx::AquaSimPbrx () : m_isSink (false), m_index (0)
{
  m_uni = CreateObject<UniformRandomVariable> ();
  m_norm = CreateObject<NormalRandomVariable> ();
}
AquaSimPbrx::~AquaSimPbrx () {}

int64_t AquaSimPbrx::AssignStreams (int64_t stream)
{
  m_uni->SetStream (stream); m_norm->SetStream (stream + 1);
  return 2;
}

// ------------------------------------------------------------------ node helpers
Vector AquaSimPbrx::Pos () { return GetNetDevice ()->GetNode ()->GetObject<MobilityModel> ()->GetPosition (); }
double AquaSimPbrx::Depth () { return Pos ().z; }
double AquaSimPbrx::ResidualEnergy ()
{
  if (m_isSink) return m_e0;
  Ptr<AquaSimEnergyModel> em = GetNetDevice ()->EnergyModel ();
  return em ? em->GetEnergy () : m_e0;
}
bool AquaSimPbrx::Dead () { return !m_isSink && ResidualEnergy () <= 0; }

static double Thorp (double f) { double f2 = f * f; return 0.11 * f2 / (1 + f2) + 44 * f2 / (4100 + f2) + 2.75e-4 * f2 + 0.003; }
static double NoiseDb (double f)
{
  double lf = std::log10 (f);
  double v[4] = {17 - 30 * lf, 40 + 26 * lf - 60 * std::log10 (f + .03), 50 + 20 * lf - 40 * std::log10 (f + .4), -15 + 20 * lf};
  double s = 0; for (double x : v) s += std::pow (10, x / 10);
  return 10 * std::log10 (s);
}
static double TL (double d, double f) { d = std::max (d, 1.0); return 15 * std::log10 (d) + d / 1000 * Thorp (f); }

double AquaSimPbrx::Gain (double range) { return range >= m_R ? 1.0 : std::pow (10, (TL (range, m_freq) - TL (m_R, m_freq)) / 10); }

double AquaSimPbrx::Psr (double d, double range, double bits)
{
  if (d > range + 1e-9) return 0.0;
  if (!m_acoustic) return 0.98;
  double sl = m_SL - (TL (m_R, m_freq) - TL (range, m_freq));
  double snr = std::pow (10, (sl - TL (d, m_freq) - NoiseDb (m_freq) - 10 * std::log10 (m_rate)) / 10);
  double ber = 0.5 * std::erfc (std::sqrt (snr));
  return std::pow (1 - ber, bits);
}

// ------------------------------------------------------------------ start / traffic
void AquaSimPbrx::Start (uint16_t index, bool isSink)
{
  m_index = index; m_isSink = isSink;
  if (s_nodes.size () <= index) s_nodes.resize (index + 1, nullptr);
  s_nodes[index] = this;
  m_tPkt = m_dataBytes * 8.0 / m_rate;
  // primary must receive (Aqua-Sim hands a packet up after 2 airtimes), contend (MAC back-off up to 0.4 s) and be heard back
  m_slot = 2 * m_tPkt + 2 * m_R / 1500.0 + 0.4;
  if (isSink) { Simulator::Schedule (Seconds (m_uni->GetValue (0, 10)), &AquaSimPbrx::SendHello, this); return; }
  ScheduleHello (m_uni->GetValue (0, m_fullPhase ? m_helloInt : 10.0));
}

void AquaSimPbrx::GenData ()
{
  if (m_isSink || Dead ()) return;
  static std::map<uint16_t, uint32_t> seqs;
  PbrxHeader h;
  h.type = PbrxHeader::DATA; h.src = m_index; h.seq = seqs[m_index]++;
  h.gen = Simulator::Now ().GetSeconds ();
  s_gen++; s_winGen++;
  TRK (h, "gen");
  m_seen.insert ({h.src, h.seq});
  m_custody.insert ({h.src, h.seq});
  m_queue.push_back (h);
  TrySend ();
}

// ------------------------------------------------------------------ transmit
void AquaSimPbrx::Transmit (PbrxHeader h, uint32_t bytes, double range)
{
  if (Dead ()) return;
  h.sender = m_index; h.depth = Depth (); h.energy = ResidualEnergy ();
  h.succ = 1.0;
  h.txRange = range;
  h.ok = HasRoute ();
  Ptr<Packet> p = Create<Packet> ();
  p->AddHeader (h);
  AquaSimHeader ash;
  ash.SetSize (bytes);
  ash.SetSAddr (AquaSimAddress::ConvertFrom (GetNetDevice ()->GetAddress ()));
  ash.SetDAddr (AquaSimAddress::GetBroadcast ());
  ash.SetNextHop (AquaSimAddress::GetBroadcast ());
  ash.SetDirection (AquaSimHeader::DOWN);
  ash.SetNumForwards (1);
  ash.SetTimeStamp (Simulator::Now ());
  p->AddHeader (ash);
  PbrxTxTag tag; tag.m_range = range; tag.m_power = m_isSink ? 1e-9 : m_txPowerW * Gain (range);
  p->AddPacketTag (tag);
  if (h.type == PbrxHeader::DATA) { s_tx++; m_lastData = Simulator::Now ().GetSeconds (); }
  if (h.type < 8 && !m_isSink) s_txType[h.type]++;
  SendDown (p, AquaSimAddress::GetBroadcast (), Seconds (0));
}

// ------------------------------------------------------------------ hello / NIT
void AquaSimPbrx::ScheduleHello (double delay)
{
  m_helloEvent.Cancel ();
  m_helloEvent = Simulator::Schedule (Seconds (delay), &AquaSimPbrx::SendHello, this);
}

void AquaSimPbrx::SendHello ()
{
  if (Dead ()) return;
  PbrxHeader h; h.type = PbrxHeader::HELLO;
  double now = Simulator::Now ().GetSeconds ();
  double next = m_isSink ? m_sinkHello : m_helloInt;
  if (now < 90) next = 10 + m_uni->GetValue (-2, 2);   // bootstrap rounds
  h.ival = next;                                        // lets neighbours expire this entry after 3 missed hellos
  uint32_t bytes = m_helloBytes;
  Transmit (h, m_isSink ? 16 : bytes, m_R);
  if (!m_isSink) s_hello++;
  if (m_isSink) Simulator::Schedule (Seconds (next), &AquaSimPbrx::SendHello, this);
  else ScheduleHello (m_jitter > 0 ? next * m_uni->GetValue (1 - m_jitter, 1 + m_jitter) : next);
}

// a neighbour expires after three missed hellos of its own advertised interval
bool AquaSimPbrx::Fresh (const PbrxNbr &e, double now) const
{
  double iv = e.ival > 0 ? e.ival : m_helloInt;
  return now - e.t <= 3 * iv;
}

void AquaSimPbrx::Observe (const PbrxHeader &h, double dEst)
{
  double now = Simulator::Now ().GetSeconds ();
  bool isSinkSender = h.sender >= s_numSensors;
  PbrxNbr &e = m_nit[h.sender];
  e.t = now; e.depth = h.depth; e.dist = dEst; e.energy = isSinkSender ? m_e0 : h.energy;
  if (h.type == PbrxHeader::HELLO) e.ival = h.ival;
  e.succ = h.succ; e.ok = isSinkSender ? true : (bool) h.ok;
}

bool AquaSimPbrx::HasRoute ()
{
  if (m_isSink) return true;
  double now = Simulator::Now ().GetSeconds (), d = Depth ();
  for (auto &e : m_nit)
    {
      if (!Fresh (e.second, now)) continue;
      if (e.second.depth < d && e.second.ok && e.second.dist <= m_R) return true;
    }
  return false;
}

// candidates: id, depth, dist, energy, ok, succ
std::vector<std::tuple<uint16_t, double, double, double, bool, double>> AquaSimPbrx::View ()
{
  std::vector<std::tuple<uint16_t, double, double, double, bool, double>> out;
  double now = Simulator::Now ().GetSeconds ();
  for (auto &kv : m_nit)
    {
      const PbrxNbr &e = kv.second;
      if (!Fresh (e, now)) continue;
      double dep = e.depth, dist = e.dist;
      out.push_back (std::make_tuple (kv.first, dep, std::max (dist, 1.0), e.energy, e.ok, e.succ));
    }
  return out;
}

// ------------------------------------------------------------------ relay selection
bool AquaSimPbrx::ChooseRelays (PbrxHeader &h, double &range)
{
  h.relays.clear ();
  range = m_R;
  double my = Depth ();
  uint16_t N = s_numSensors;

  auto cands = View ();
  std::vector<std::tuple<uint16_t, double, double, double, bool, double>> up;
  for (auto &x : cands)
    {
      uint16_t j = std::get<0> (x);
      if (std::get<1> (x) < my && std::get<2> (x) <= m_R && (j >= N || std::get<4> (x) || !m_useOk)
          && !m_pend.excl.count (j))
        up.push_back (x);
    }
  if (up.empty ()) return false;
  std::vector<std::tuple<uint16_t, double, double, double, bool, double>> sinks;
  for (auto &x : up) if (std::get<0> (x) >= N) sinks.push_back (x);
  if (!sinks.empty ())
    {
      std::sort (sinks.begin (), sinks.end (), [] (auto &a, auto &b) { return std::get<2> (a) < std::get<2> (b); });
      h.relays.push_back (std::get<0> (sinks[0]));
      return true;
    }

  double reMax = 0, ddMax = 0;
  for (auto &x : up) { reMax = std::max (reMax, std::get<3> (x)); ddMax = std::max (ddMax, std::get<2> (x)); }
  std::vector<double> cost;
  for (auto &x : up)
    {
      double re = 1 - std::get<3> (x) / (reMax > 0 ? reMax : 1);
      double dd = std::get<2> (x) / (ddMax > 0 ? ddMax : 1);
      cost.push_back (re + (m_near ? dd : 1 - dd));
    }
  std::vector<size_t> order (up.size ());
  for (size_t k = 0; k < order.size (); k++) order[k] = k;
  std::sort (order.begin (), order.end (), [&] (size_t a, size_t b) { return cost[a] < cost[b]; });
  if (m_rankDepth)
    {
      size_t b = 0;
      for (size_t q = 1; q < up.size (); q++) if (std::get<1> (up[q]) < std::get<1> (up[b])) b = q;
      h.relays.push_back (std::get<0> (up[b])); return true;
    }
  h.relays.push_back (std::get<0> (up[order[0]]));
  return true;
}

// ------------------------------------------------------------------ sender side
void AquaSimPbrx::TrySend ()
{
  if (m_isSink || Dead () || m_pend.active || m_queue.empty ()) return;
  PbrxHeader h = m_queue.front ();
  m_queue.pop_front ();
  m_pend = Pending ();
  m_pend.h = h; m_pend.active = true;
  SendCurrent ();
}

void AquaSimPbrx::SendCurrent ()
{
  PbrxHeader &h = m_pend.h;
  double range;
  if (m_pend.attempt == 0)
    {
      if (!ChooseRelays (h, range))
        {
          m_pend.active = false; s_dropVoid++; TRK (h, "dropVoid"); DropCustody (h);
          if (getenv ("PBRX_DBG"))
            {
              int n = 0, sh = 0, shok = 0, shin = 0; double now = Simulator::Now ().GetSeconds ();
              double amin = 1e9, ivs = 0; for (auto &e : m_nit) { n++; if (e.second.depth < Depth ()) { sh++; if (e.second.ok) shok++; if (e.second.dist <= m_R) shin++; if (now - e.second.t < amin) { amin = now - e.second.t; ivs = e.second.ival; } } }
              fprintf (stderr, "AGE amin=%.1f ival=%.1f\n", amin, ivs);
              fprintf (stderr, "VOID t=%.0f node=%u z=%.0f nit=%d shallower=%d ok=%d inR=%d attempt=%d\n", now, m_index, Depth (), n, sh, shok, shin, m_pend.attempt);
            }
          Simulator::Schedule (Seconds (0), &AquaSimPbrx::TrySend, this);
          return;
        }
      h.txRange = range;
    }
  range = h.txRange;
  h.type = PbrxHeader::DATA;
  if (s_trk) { std::string r = "tx[a" + std::to_string (m_pend.attempt) + "]->"; for (auto q : h.relays) r += std::to_string (q) + ","; TRK (h, r); }
  Transmit (h, m_dataBytes, range);
  uint32_t tok = ++m_token;
  // relay hands the packet up after 2 airtimes, may back off up to 0.4 s, and its forward takes 1 airtime + propagation
  double to = std::max (m_retime, 3 * m_tPkt + 2 * range / 1500.0 + 0.4 + (h.relays.size () - 1) * m_slot + 0.2);
  m_ackTimer = Simulator::Schedule (Seconds (to), &AquaSimPbrx::AckTimeout, this, tok);
}

void AquaSimPbrx::AckTimeout (uint32_t token)
{
  if (token != m_token || !m_pend.active) return;
  if (m_pend.attempt < m_retx)
    {
      m_pend.attempt++; s_retx++;
      SendCurrent ();
      return;
    }
  m_pend.active = false; s_dropRetx++; TRK (m_pend.h, "dropRetx"); DropCustody (m_pend.h);
  TrySend ();
}

void AquaSimPbrx::Confirmed ()
{
  if (!m_pend.active) return;
  TRK (m_pend.h, std::string ("confirmed:") + s_why);
  m_ackTimer.Cancel ();
  ++m_token;
  m_pend.active = false;
  Simulator::Schedule (Seconds (0), &AquaSimPbrx::TrySend, this);
}

// ------------------------------------------------------------------ receiver side
void AquaSimPbrx::Deliver (const PbrxHeader &h)
{
  auto key = std::make_pair (h.src, h.seq);
  if (s_delivered.count (key)) { s_dup++; return; }
  s_delivered.insert (key);
  s_deliv++; s_winDel++;
  s_delaySum += Simulator::Now ().GetSeconds () - h.gen;
}

bool AquaSimPbrx::Recv (Ptr<Packet> p, const Address &dest, uint16_t protocolNumber)
{
  AquaSimHeader ash;
  p->RemoveHeader (ash);
  if (p->GetSize () < 10) return false;
  PbrxHeader h;
  p->RemoveHeader (h);
  if (Dead () || h.sender == m_index) return false;
  AquaSimPbrx *snd = (h.sender < s_nodes.size ()) ? s_nodes[h.sender] : nullptr;
  if (!snd) return false;
  double d = CalculateDistance (Pos (), snd->Pos ());
  // acoustic link errors on top of Aqua-Sim's collision model
  if (m_uni->GetValue () >= Psr (d, h.txRange, 8.0 * ash.GetSize ())) { s_rxLinkLoss++; return false; }
  s_rxOk++;
  double dEst = d + m_norm->GetValue () * m_sigmaD;
  auto key = std::make_pair (h.src, h.seq);

  switch (h.type)
    {
    case PbrxHeader::HELLO:
      if (!m_isSink) Observe (h, dEst);
      return true;
    case PbrxHeader::SINKACK:
      if (m_pend.active && m_pend.h.src == h.src && m_pend.h.seq == h.seq) { s_why = "sinkack"; Confirmed (); }
      return true;
    case PbrxHeader::ACK:
      if (!h.relays.empty () && h.relays[0] == m_index && m_pend.active && m_pend.h.src == h.src && m_pend.h.seq == h.seq)
        { s_why = h.ok ? "ack" : "ack-noroute"; Confirmed (); }
      return true;
    case PbrxHeader::HOLE:
      if (!m_isSink) m_nit.erase (h.sender);
      return true;
    default:
      break;
    }

  // ---------------- DATA
  m_lastData = Simulator::Now ().GetSeconds ();
  if (m_isSink)
    {
      bool forMe = std::find (h.relays.begin (), h.relays.end (), m_index) != h.relays.end ();
      if (forMe)
        {
          Deliver (h);
          PbrxHeader a; a.type = PbrxHeader::SINKACK; a.src = h.src; a.seq = h.seq;
          a.relays = {h.sender};
          Transmit (a, m_ackBytes, m_R);
        }
      return true;
    }
  // overhearing: implicit ACK for my pending packet (relay forwarded it)
  if (m_pend.active && m_pend.h.src == h.src && m_pend.h.seq == h.seq &&
      std::find (m_pend.h.relays.begin (), m_pend.h.relays.end (), h.sender) != m_pend.h.relays.end ())
    { s_why = "overheard"; Confirmed (); }
  auto it = std::find (h.relays.begin (), h.relays.end (), m_index);
  if (it == h.relays.end ()) return true;
  if (Depth () >= h.depth) return true;   // never accept a packet from a shallower node (prevents two-node loops)
  if (m_custody.count (key))
    {   // duplicate of a packet I hold or forwarded (my forward was not heard): short ACK
      s_dupAck++; TRK (h, "dupAck->" + std::to_string (h.sender));
      PbrxHeader a; a.type = PbrxHeader::ACK; a.src = h.src; a.seq = h.seq; a.relays = {h.sender};
      Transmit (a, m_ackBytes, m_R);
      return true;
    }
  m_seen.insert (key); m_custody.insert (key);
  TRK (h, "accepted");
  QueueAck (h);
  m_queue.push_back (h);
  TrySend ();
  return true;
}

// relay is busy (own packet in flight / queue): confirm custody at once so the previous hop does not retransmit
void AquaSimPbrx::QueueAck (const PbrxHeader &h)
{
  if (!(m_pend.active || !m_queue.empty ())) return;
  PbrxHeader a; a.type = PbrxHeader::ACK; a.src = h.src; a.seq = h.seq; a.relays = {h.sender};
  Transmit (a, m_ackBytes, m_R);
}

void AquaSimPbrx::Monitor () {}

// a node that dropped a packet no longer vouches for it: a retransmission is treated as new
void AquaSimPbrx::DropCustody (const PbrxHeader &h) { m_custody.erase (std::make_pair (h.src, h.seq)); }

const char *AquaSimPbrx::s_why = "";
uint64_t AquaSimPbrx::s_dupAck = 0;
void AquaSimPbrx::Report ()
{
  if (s_trk)
    {
      std::map<std::string, int> hist;
      for (auto &kv : s_last) if (!s_delivered.count (kv.first)) hist[kv.second]++;
      for (auto &kv : hist) fprintf (stderr, "  lost-last %s : %d\n", kv.first.c_str (), kv.second);
      fprintf (stderr, "  dupAck=%lu\n", (unsigned long) s_dupAck);
      int shown = 0;
      for (auto &kv : s_last)
        if (!s_delivered.count (kv.first) && kv.second == "confirmed:ack" && shown++ < 12)
          fprintf (stderr, "LOST %u/%u:%s\n", kv.first.first, kv.first.second, s_hist[kv.first].c_str ());
    }
  uint64_t qd = 0, qa = 0, pd = 0, pa = 0;
  for (auto *n : s_nodes)
    {
      if (!n || n->m_isSink) continue;
      bool dead = n->Dead ();
      (dead ? qd : qa) += n->m_queue.size ();
      if (n->m_pend.active) (dead ? pd : pa)++;
    }
  fprintf (stderr, "stranded: queueDead=%lu queueAlive=%lu pendDead=%lu pendAlive=%lu\n",
           (unsigned long) qd, (unsigned long) qa, (unsigned long) pd, (unsigned long) pa);
}

void AquaSimPbrx::Tick () {}

}  // namespace ns3
