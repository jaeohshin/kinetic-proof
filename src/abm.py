"""
Agent-based lattice model of receptor-ligand cluster transport on the
immunological synapse disc.

Geometry and rates follow Siokis et al., Cell Reports 24, 1189 (2018).
One sweep is 1/K_HOP seconds, so DT is the time per attempted hop.

Kernels
-------
sweep     full dynamics: bond chemistry, wave switching, biased hop, absorption
transit   koff = 0, records the crossing time of every cluster
vprofile  mean radial displacement per sweep, binned by radius (drift calibration)
traj      koff = 0, records each cluster's radius every `every` sweeps
"""
import numpy as np
from numba import njit

# ---- geometry and rates (Siokis 2018 Table 1) ----
A_UM, R_UM, RCS_UM = 0.07, 4.9, 1.25
NS = 140; C = (NS-1)/2.0; RC = R_UM/A_UM; RCS = RCS_UM/A_UM
D_CPLX = 0.06                       # um^2/s
K_HOP  = D_CPLX/A_UM**2             # 12.24 /s  -> one sweep = 1/K_HOP seconds
DT     = 1.0/K_HOP
V_RIM  = 0.026                      # um/s at r = R

@njit(cache=True, fastmath=True)
def sweep(pi, pj, nb, st, alive, occ, nmax, koff, kappa, beta, f_out, k_sw,
          dt, rcs2, rc2, seed):
    n = pi.shape[0]; deliv = 0; lost = 0
    s = np.uint64(seed)
    A = np.uint64(6364136223846793005); B = np.uint64(1442695040888963407)
    for m in range(n):
        if alive[m] == 0: continue
        i = pi[m]; j = pj[m]
        # --- bond chemistry: n bonds break at n*koff, rebind at (nmax-n)*kappa ---
        s = s*A + B; u = np.float64(s >> np.uint64(11))/9007199254740992.0
        p_off = nb[m]*koff*dt; p_on = (nmax-nb[m])*kappa*dt
        if u < p_off:
            nb[m] -= 1
            if nb[m] == 0:
                alive[m] = 0; occ[i, j] = -1; lost += 1; continue
        elif u < p_off + p_on:
            nb[m] += 1
        # --- transport state: retrograde (0) <-> anterograde wave (1) ---
        if k_sw > 0.0:
            s = s*A + B; u = np.float64(s >> np.uint64(11))/9007199254740992.0
            if st[m] == 0:
                if u < f_out*k_sw*dt: st[m] = 1
            else:
                if u < (1.0-f_out)*k_sw*dt: st[m] = 0
        # --- biased hop ---
        s = s*A + B; d = np.int64((s >> np.uint64(33)) % np.uint64(4))
        di = 0; dj = 0
        if   d == 0: di = 1
        elif d == 1: di = -1
        elif d == 2: dj = 1
        else:        dj = -1
        ni = i+di; nj = j+dj
        if ni < 0 or nj < 0 or ni >= occ.shape[0] or nj >= occ.shape[1]: continue
        r2n = (ni-C)**2 + (nj-C)**2
        if r2n >= rc2: continue
        if occ[ni, nj] >= 0: continue
        ro = np.sqrt((i-C)**2 + (j-C)**2); rn = np.sqrt(r2n)
        b = beta*(ro/RC)                       # v proportional to r
        if st[m] == 1: b = -b                  # wave reverses the drift
        acc = np.exp(-b*(rn-ro))
        if acc < 1.0:
            s = s*A + B; u = np.float64(s >> np.uint64(11))/9007199254740992.0
            if u >= acc: continue
        occ[i, j] = -1; occ[ni, nj] = m; pi[m] = ni; pj[m] = nj
        if r2n < rcs2:                          # absorbed at the cSMAC readout
            alive[m] = 0; occ[ni, nj] = -1; deliv += 1
    return deliv, lost, np.int64(s >> np.uint64(1))

@njit(cache=True, fastmath=True)
def transit(pi, pj, nb, st, alive, occ, tarr, beta, f_out, k_sw, dt, rcs2, rc2, nsw, seed):
    """koff = 0: record the sweep index at which each cluster first reaches the cSMAC"""
    n = pi.shape[0]; s = np.uint64(seed)
    A = np.uint64(6364136223846793005); B = np.uint64(1442695040888963407)
    for k in range(nsw):
        done = True
        for m in range(n):
            if alive[m] == 0: continue
            done = False
            i = pi[m]; j = pj[m]
            if k_sw > 0.0:
                s = s*A + B; u = np.float64(s >> np.uint64(11))/9007199254740992.0
                if st[m] == 0:
                    if u < f_out*k_sw*dt: st[m] = 1
                else:
                    if u < (1.0-f_out)*k_sw*dt: st[m] = 0
            s = s*A + B; d = np.int64((s >> np.uint64(33)) % np.uint64(4))
            di = 0; dj = 0
            if   d == 0: di = 1
            elif d == 1: di = -1
            elif d == 2: dj = 1
            else:        dj = -1
            ni = i+di; nj = j+dj
            if ni < 0 or nj < 0 or ni >= occ.shape[0] or nj >= occ.shape[1]: continue
            r2n = (ni-C)**2 + (nj-C)**2
            if r2n >= rc2: continue
            if occ[ni, nj] >= 0: continue
            ro = np.sqrt((i-C)**2 + (j-C)**2); rn = np.sqrt(r2n)
            b = beta*(ro/RC)
            if st[m] == 1: b = -b
            acc = np.exp(-b*(rn-ro))
            if acc < 1.0:
                s = s*A + B; u = np.float64(s >> np.uint64(11))/9007199254740992.0
                if u >= acc: continue
            occ[i, j] = -1; occ[ni, nj] = m; pi[m] = ni; pj[m] = nj
            if r2n < rcs2:
                alive[m] = 0; occ[ni, nj] = -1; tarr[m] = k
        if done: break
    return 0

@njit(cache=True, fastmath=True)
def vprofile(pi, pj, st, occ, beta, dt, rc2, nsw, nbin, acc_dr, acc_n, seed):
    """mean radial displacement per sweep, binned by starting radius"""
    n = pi.shape[0]; s = np.uint64(seed)
    A = np.uint64(6364136223846793005); B = np.uint64(1442695040888963407)
    for k in range(nsw):
        for m in range(n):
            i = pi[m]; j = pj[m]
            ro = np.sqrt((i-C)**2 + (j-C)**2)
            bi = np.int64(ro/RC*nbin)
            if bi >= nbin: bi = nbin-1
            s = s*A + B; d = np.int64((s >> np.uint64(33)) % np.uint64(4))
            di = 0; dj = 0
            if   d == 0: di = 1
            elif d == 1: di = -1
            elif d == 2: dj = 1
            else:        dj = -1
            ni = i+di; nj = j+dj
            if 0 <= ni < occ.shape[0] and 0 <= nj < occ.shape[1]:
                r2n = (ni-C)**2 + (nj-C)**2
                if r2n < rc2 and occ[ni, nj] < 0:
                    rn = np.sqrt(r2n); b = beta*(ro/RC)
                    acc = np.exp(-b*(rn-ro))
                    ok = True
                    if acc < 1.0:
                        s = s*A + B; u = np.float64(s >> np.uint64(11))/9007199254740992.0
                        if u >= acc: ok = False
                    if ok:
                        occ[i,j] = -1; occ[ni,nj] = m; pi[m] = ni; pj[m] = nj
                        acc_dr[bi] += (rn-ro)
            acc_n[bi] += 1.0
    return 0

@njit(cache=True, fastmath=True)
def traj(pi, pj, st, occ, rec, beta, f_out, k_sw, dt, rc2, nsw, every, seed):
    """koff = 0: record each cluster's radius every `every` sweeps"""
    n = pi.shape[0]; s = np.uint64(seed)
    A = np.uint64(6364136223846793005); B = np.uint64(1442695040888963407)
    for k in range(nsw):
        if k % every == 0:
            t = k // every
            if t < rec.shape[1]:
                for m in range(n):
                    rec[m, t] = np.sqrt((pi[m]-C)**2 + (pj[m]-C)**2)
        for m in range(n):
            i = pi[m]; j = pj[m]
            if k_sw > 0.0:
                s = s*A + B; u = np.float64(s >> np.uint64(11))/9007199254740992.0
                if st[m] == 0:
                    if u < f_out*k_sw*dt: st[m] = 1
                else:
                    if u < (1.0-f_out)*k_sw*dt: st[m] = 0
            s = s*A + B; d = np.int64((s >> np.uint64(33)) % np.uint64(4))
            di = 0; dj = 0
            if   d == 0: di = 1
            elif d == 1: di = -1
            elif d == 2: dj = 1
            else:        dj = -1
            ni = i+di; nj = j+dj
            if ni < 0 or nj < 0 or ni >= occ.shape[0] or nj >= occ.shape[1]: continue
            r2n = (ni-C)**2 + (nj-C)**2
            if r2n >= rc2: continue
            if occ[ni, nj] >= 0: continue
            ro = np.sqrt((i-C)**2 + (j-C)**2); rn = np.sqrt(r2n)
            b = beta*(ro/RC)
            if st[m] == 1: b = -b
            acc = np.exp(-b*(rn-ro))
            if acc < 1.0:
                s = s*A + B; u = np.float64(s >> np.uint64(11))/9007199254740992.0
                if u >= acc: continue
            occ[i, j] = -1; occ[ni, nj] = m; pi[m] = ni; pj[m] = nj
    return 0
