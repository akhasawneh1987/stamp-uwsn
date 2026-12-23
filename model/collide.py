"""Hello/data loss from collisions, from first principles (unslotted ALOHA at the receiver,
half-duplex modem): a reception survives if no other transmission reaches the receiver and the
receiver does not transmit within a vulnerable window of 2*tau."""
import numpy as np

def q_success(lam, R, T, lam_pkt, N, tx_per_pkt, tau=64 * 8 / 1e4):
    n_nb = lam * 4 / 3 * np.pi * R ** 3            # nodes whose transmissions reach the receiver
    g = 1.0 / T + lam_pkt * tx_per_pkt / N          # transmissions per node per second
    return float(np.exp(-2 * tau * (n_nb + 1) * g))
