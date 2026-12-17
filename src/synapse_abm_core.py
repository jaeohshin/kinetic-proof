
"""
Advective spatial proofreading in the immunological synapse.
Lattice agent-based model: Siokis et al. 2018 core + cluster avidity + anterograde waves.
Standalone: pip install numpy numba ; python synapse_abm.py
"""
import numpy as np, time, os, sys
try:
    from numba import njit, prange
    HAVE_NUMBA = True
except ImportError:                                   # degrade gracefully
    HAVE_NUMBA = False
    def njit(*a, **k):
        f = a[0] if a and callable(a[0]) else None
        return f if f else (lambda g: g)
    prange = range

# ------------------------------------------------------------------ parameters
R_UM, A_UM = 4.9, 0.07                 # synapse radius, lattice spacing (Siokis Table 1)
NS   = int(2*R_UM/A_UM)                # 140
RC   = R_UM/A_UM                       # 70 sites
RCSMAC = 1.25/A_UM                     # cSMAC readout radius, 17.9 sites
D_MONO, D_CPLX = 0.10, 0.06            # um^2/s
KOFF_TM, KOFF_CC = 0.1, 1.6            # TCR-pMHC, CD28-CD80
C_TM, C_CC = 1.00, 0.20                # actin coupling
V_RIM = 0.026                          # um/s at r=R
KON = 1.0                              # per apposed free pair per step (fast; binding is not limiting)

SP_TCR, SP_PMHC, SP_CD28, SP_CD80 = 0, 1, 2, 3
SIZE = np.array([15.0, 15.0, 10.0, 10.0])   # nm, complex height by species

@njit(cache=True)
def _r2(i, j, c):
    return (i-c)*(i-c) + (j-c)*(j-c)

@njit(cache=True)
def step_kernel(pos, side, spec, partner, nbond, occT, occA, state,
                n_steps, c, rc2, k_hop, k_off, cx, beta_rim, gamma,
                kappa, n_max, f_out, k_sw, dt, seed_state):
    """One block of n_steps random-sequential events. Returns (n_delivered, n_lost)."""
    n = pos.shape[0]
    delivered = 0; lost = 0
    s = seed_state
    for _ in range(n_steps):
        s = (s*6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        m = int((s >> 33) % n)
        if spec[m] == SP_PMHC or spec[m] == SP_CD80:      # move the T-side member of a pair
            continue
        if pos[m, 0] < 0:                                  # retired
            continue
        i = pos[m, 0]; j = pos[m, 1]
        bound = partner[m] >= 0

        # ---- bond chemistry on the cluster ----
        if bound:
            kof = k_off if spec[m] == SP_TCR else k_off
            nb = nbond[m]
            s = (s*6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
            u = ((s >> 11) & 0x1FFFFFFFFFFFFF) / 9007199254740992.0
            if u < nb*kof*dt:                              # one bond breaks
                nbond[m] -= 1
                if nbond[m] == 0:                          # cluster fully off
                    p = partner[m]
                    occA[i, j] = -1
                    partner[m] = -1; partner[p] = -1
                    pos[p, 0] = -1
                    lost += 1
                    continue
            elif u < nb*kof*dt + (n_max-nb)*kappa*dt:      # rebinding
                if nbond[m] < n_max:
                    nbond[m] += 1

            # ---- transport state: retrograde (0) or anterograde wave (1) ----
            s = (s*6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
            u = ((s >> 11) & 0x1FFFFFFFFFFFFF) / 9007199254740992.0
            if state[m] == 0:
                if u < f_out*k_sw*dt: state[m] = 1
            else:
                if u < (1.0-f_out)*k_sw*dt: state[m] = 0

        # ---- hop ----
        s = (s*6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        d = int((s >> 33) % 4)
        di = 0; dj = 0
        if   d == 0: di = 1
        elif d == 1: di = -1
        elif d == 2: dj = 1
        else:        dj = -1
        ni = i+di; nj = j+dj
        if ni < 0 or nj < 0 or ni >= occT.shape[0] or nj >= occT.shape[1]: continue
        d2 = _r2(ni, nj, c)
        if d2 >= rc2: continue
        if occT[ni, nj] >= 0: continue
        if bound and occA[ni, nj] >= 0 and occA[ni, nj] != partner[m]: continue

        acc = 1.0
        if bound:
            r_old = np.sqrt(_r2(i, j, c)); r_new = np.sqrt(d2)
            b = beta_rim*cx*(r_old/rc)                      # drift grows with r: v propto r
            if state[m] == 1: b = -b                        # anterograde wave reverses it
            acc = np.exp(-b*(r_new-r_old))
            if acc > 1.0: acc = 1.0
        s = (s*6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        u = ((s >> 11) & 0x1FFFFFFFFFFFFF) / 9007199254740992.0
        if u >= acc: continue

        occT[i, j] = -1; occT[ni, nj] = m
        pos[m, 0] = ni; pos[m, 1] = nj
        if bound:
            p = partner[m]
            occA[i, j] = -1; occA[ni, nj] = p
            pos[p, 0] = ni; pos[p, 1] = nj
            if d2 < RCSMAC*RCSMAC:                          # absorbed at the readout
                delivered += 1
                occT[ni, nj] = -1; occA[ni, nj] = -1
                partner[m] = -1; partner[p] = -1
                pos[m, 0] = -1; pos[p, 0] = -1
    return delivered, lost, s
