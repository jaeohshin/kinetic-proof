"""
Score the same transport conditions two ways and compare.

delivered fraction   D = <exp(-k_ag T)> / <exp(-k_na T)>
                         the fraction of clusters still bound on arrival

engaged time         S(k) = E[min(t_unbind, T)] = (1 - <exp(-kT)>)/k
                     D = S(k_ag)/S(k_na)
                         total time a cluster stays engaged before the
                         cSMAC terminates its signal

Both equal 1 when transport is instantaneous, so the two are directly
comparable. Writes timescore.npy: columns are
f_out, T_sw, D_delivered, D_engaged, <exp(-k_ag T)>, <T>, then their s.d.
"""
import numpy as np
from abm import transit, DT, NS, RC, RCS, C

BETA = 0.1704                       # calibrated to v(R) = 26 nm/s
K_AG, K_NA = 8.92e-05, 2.24e-02     # two-bond cluster effective off-rates


def crossings(n, f_out, k_sw, seed, t_max=8000.0):
    """Crossing times with no unbinding, clusters released just inside the rim."""
    rg = np.random.default_rng(seed)
    occ = -np.ones((NS, NS), np.int64)
    pi = np.empty(n, np.int64); pj = np.empty(n, np.int64); placed = 0
    while placed < n:
        th = rg.random()*2*np.pi; rr = RC*(0.88 + 0.08*rg.random())
        i = int(C + rr*np.cos(th)); j = int(C + rr*np.sin(th))
        if (i-C)**2 + (j-C)**2 >= RC**2 or occ[i, j] >= 0:
            continue
        occ[i, j] = placed; pi[placed] = i; pj[placed] = j; placed += 1
    nb = np.ones(n, np.int64); st = np.zeros(n, np.int64)
    alive = np.ones(n, np.int64); tarr = -np.ones(n, np.int64)
    transit(pi, pj, nb, st, alive, occ, tarr, BETA, f_out, k_sw,
            DT, RCS**2, RC**2, int(t_max/DT), seed)
    return tarr[tarr >= 0]*DT, int((tarr < 0).sum())


def scores(T):
    eA, eN = np.mean(np.exp(-K_AG*T)), np.mean(np.exp(-K_NA*T))
    S = lambda k, e: (1.0 - e)/k
    return eA/eN, S(K_AG, eA)/S(K_NA, eN), eA, T.mean()


def main():
    F = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5]
    TSW = [3.0, 10.0, 30.0, 100.0, 300.0]
    seeds = [7, 11, 23, 41]
    rows = []
    for f in F:
        for Ts in ([0.0] if f == 0.0 else TSW):
            a = np.array([scores(crossings(2000, f, 0.0 if Ts == 0 else 1.0/Ts, s)[0])
                          for s in seeds])
            rows.append([f, Ts, *a.mean(0), *a.std(0)])
            print(f"f_out {f:.1f}  T_sw {Ts:5.0f}  "
                  f"D_delivered {rows[-1][2]:6.1f}  D_engaged {rows[-1][3]:6.2f}  "
                  f"<T> {rows[-1][5]:5.0f} s")
    np.save("timescore.npy", np.array(rows))


if __name__ == "__main__":
    main()
