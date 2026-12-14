"""Packet success probability of the Aqua-Sim pbrx acoustic link (Thorp + Wenz, BPSK-like BER)."""
import numpy as np
from scipy.special import erfc

def thorp(f): f2 = f * f; return 0.11 * f2 / (1 + f2) + 44 * f2 / (4100 + f2) + 2.75e-4 * f2 + 0.003
def noise_db(f):
    lf = np.log10(f)
    v = [17 - 30 * lf, 40 + 26 * lf - 60 * np.log10(f + .03), 50 + 20 * lf - 40 * np.log10(f + .4), -15 + 20 * lf]
    return 10 * np.log10(sum(10 ** (x / 10) for x in v))
def tl(d, f): d = np.maximum(d, 1.0); return 15 * np.log10(d) + d / 1000 * thorp(f)

def make_psr(R=250.0, f=10.0, SL=112.0, rate=1e4, bits=512):
    N = noise_db(f) + 10 * np.log10(rate)
    def psr(d):
        d = np.asarray(d, float)
        snr = 10 ** ((SL - tl(d, f) - N) / 10)
        p = (1 - 0.5 * erfc(np.sqrt(snr))) ** bits
        return np.where(d <= R, p, 0.0)
    return psr
