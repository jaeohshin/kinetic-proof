"""
Render the transport comparison movie: one-way flow against outward waves at
the same flow speed, with clusters nucleating continuously at the rim.

Pure numpy, so it runs without numba; the paper's numbers come from abm.py.
Writes transport.mp4. Needs ffmpeg on PATH.
"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.animation import FFMpegWriter

A_UM, R_UM, RCS_UM, NS = 0.07, 4.9, 1.25, 140
C = (NS-1)/2.0; RC = R_UM/A_UM; RCS = RCS_UM/A_UM
D_CPLX = 0.06; DT = A_UM**2/D_CPLX; BETA = 0.1704
K_AG, K_NA = 8.92e-05, 2.24e-02
COND = [("One-way  $f_{\\rm out}=0$", 0.0, 0.0),
        ("Waves  $f_{\\rm out}=0.5$, $T_{\\rm sw}=3$ s", 0.5, 1/3.0)]
NPC, NF, EVERY, BEND = 700, 400, 42, 11000
BG, FG, DIM = "#0B1220", "#E8EDF5", "#8A94A6"
AG, NA, AG2, NA2 = "#4DA3FF", "#FF5A5A", "#9BC7FF", "#FFB3B3"
DASH = (0, (5, 2.5))


def simulate(n_ag, n_na, f_out, k_sw, seed, nf, every, birth_end):
    """Clusters nucleate at the rim at a constant rate and are absorbed at r_c.

    No excluded volume: at these densities it does not change the picture.
    Fates: 0 travelling, 1 delivered, 2 unbound, 3 not yet nucleated.
    """
    rg = np.random.default_rng(seed); n = n_ag + n_na; nsw = nf*every
    koff = np.r_[np.full(n_ag, K_AG), np.full(n_na, K_NA)]
    born = rg.integers(0, birth_end, size=n)
    th = rg.random(n)*2*np.pi; rr = RC*(0.90 + 0.06*rg.random(n))
    pi = np.round(C + rr*np.cos(th)).astype(np.int32)
    pj = np.round(C + rr*np.sin(th)).astype(np.int32)
    st = np.zeros(n, bool); alive = np.zeros(n, bool); fate = np.full(n, 3, np.int8)
    P = np.zeros((nf, n, 2), np.int16); F = np.zeros((nf, n), np.int8)
    for k in range(nsw):
        nb = np.flatnonzero(born == k)
        if nb.size:
            alive[nb] = True; fate[nb] = 0
        if k % every == 0:
            f = k//every; P[f, :, 0] = pi; P[f, :, 1] = pj; F[f] = fate
        a = np.flatnonzero(alive)
        if a.size == 0:
            continue
        die = rg.random(a.size) < koff[a]*DT
        if die.any():
            d = a[die]; alive[d] = False; fate[d] = 2; a = a[~die]
            if a.size == 0:
                continue
        if k_sw > 0:
            # read the state once, then assign: otherwise a cluster that has just
            # turned outward is turned straight back in the same step
            u = rg.random(a.size); sa = st[a]
            st[a[(~sa) & (u < f_out*k_sw*DT)]] = True
            st[a[sa & (u < (1-f_out)*k_sw*DT)]] = False
        d = rg.integers(4, size=a.size)
        di = np.where(d == 0, 1, np.where(d == 1, -1, 0)).astype(np.int32)
        dj = np.where(d == 2, 1, np.where(d == 3, -1, 0)).astype(np.int32)
        ni = pi[a] + di; nj = pj[a] + dj
        ro = np.hypot(pi[a]-C, pj[a]-C); r2n = (ni-C)**2 + (nj-C)**2
        rn = np.sqrt(r2n); b = BETA*(ro/RC); b = np.where(st[a], -b, b)
        ok = (r2n < RC**2) & (rg.random(a.size) < np.minimum(1.0, np.exp(-b*(rn-ro))))
        m = a[ok]; pi[m] = ni[ok]; pj[m] = nj[ok]
        arr = m[(pi[m]-C)**2 + (pj[m]-C)**2 < RCS**2]
        if arr.size:
            alive[arr] = False; fate[arr] = 1
    return P, F


def main():
    out = [simulate(NPC, NPC, f, ks, 17, NF, EVERY, BEND) for _, f, ks in COND]
    T = np.arange(NF)*EVERY*DT
    cum = np.zeros((4, NF))
    for p, (_, F) in enumerate(out):
        cum[2*p] = [np.sum(F[f, :NPC] == 1) for f in range(NF)]
        cum[2*p+1] = [np.sum(F[f, NPC:] == 1) for f in range(NF)]
    rg = np.random.default_rng(3)
    pr = RCS*np.sqrt(rg.random(2*NPC)); pt = rg.random(2*NPC)*2*np.pi
    park = np.c_[C + pr*np.cos(pt), C + pr*np.sin(pt)]
    plt.rcParams.update({"figure.facecolor": BG, "axes.facecolor": BG,
                         "savefig.facecolor": BG, "text.color": FG,
                         "axes.labelcolor": FG, "xtick.color": DIM,
                         "ytick.color": DIM, "font.size": 12,
                         "savefig.bbox": "standard"})
    fig = plt.figure(figsize=(16, 7.6), dpi=100)
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.12], wspace=0.22,
                          left=0.035, right=0.975, top=0.795, bottom=0.125)
    fig.text(0.5, 0.955, "Spatial proofreading in the immunological synapse "
             "\u2014 net inward transport", ha="center", fontsize=19, weight="bold")
    fig.text(0.55, 0.908, "$R$ = 4.9 $\\mu$m \u00b7 $r_c$ = 1.25 $\\mu$m \u00b7 "
             "$v_R$ = 26 nm/s \u00b7 $D_c$ = 0.06 $\\mu$m$^2$/s \u00b7 700 clusters "
             "of each ligand, nucleated at the rim", ha="center", fontsize=11.5, color=DIM)
    fig.text(0.5, 0.048, "Cluster off-rates 8.9$\\times$10$^{-5}$/s (agonist) and "
             "2.2$\\times$10$^{-2}$/s (non-agonist).  Discrimination over 8 seeds of "
             "2000 clusters: 14.2 one-way, 56.4 with waves.", ha="center",
             fontsize=10.5, color=DIM)
    fig.text(0.5, 0.016, "On-screen counts are a single run. Delivered clusters are "
             "parked inside the readout, which the model absorbs at its edge.",
             ha="center", fontsize=10.5, color=DIM)
    sc_t, sc_a, txt = [], [], []
    for p, (lab, _, _) in enumerate(COND):
        ax = fig.add_subplot(gs[p]); ax.set_facecolor(BG)
        ax.add_patch(Circle((0, 0), R_UM, fc="#121B2E", ec="#2A3752", lw=1.6, zorder=1))
        ax.add_patch(Circle((0, 0), RCS_UM, fc="#17233C", ec="#3C4C70", lw=1.4, zorder=2))
        ax.text(RCS_UM*0.74, RCS_UM*0.74, "readout", ha="left", va="bottom",
                fontsize=10, color="#C3CDDD", zorder=9)
        sc_a.append(ax.scatter([], [], s=5, c=AG, alpha=0.35, lw=0, zorder=3))
        sc_t.append(ax.scatter([], [], s=13, c=AG, lw=0, zorder=5))
        ax.set_xlim(-5.3, 5.3); ax.set_ylim(-6.0, 5.3)
        ax.set_aspect("equal"); ax.axis("off")
        ax.set_title(lab, fontsize=14, color=FG, pad=10)
        txt.append(ax.text(0, -5.85, "", ha="center", va="bottom", fontsize=11.5, color=FG))
    axl = fig.add_subplot(gs[2]); axl.set_facecolor(BG)
    for s in ("top", "right"):
        axl.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        axl.spines[s].set_color("#2A3752")
    lines = []
    for c, lw, ls in ((AG, 2.8, "-"), (NA, 2.8, "-"), (AG2, 1.9, DASH), (NA2, 1.9, DASH)):
        ln, = axl.plot([], [], color=c, lw=lw, ls=ls, zorder=5); lines.append(ln)
    axl.set_xlim(0, NF*EVERY*DT); axl.set_ylim(0, 745)
    axl.set_xlabel("time (s)", fontsize=13)
    axl.set_ylabel("clusters delivered to the readout", fontsize=13)
    axl.set_title("Delivery", fontsize=14, color=FG, pad=10)
    for i, (c, ls, nm) in enumerate(((AG, "-", "one-way, agonist"),
                                     (AG2, DASH, "waves, agonist"),
                                     (NA, "-", "one-way, non-agonist"),
                                     (NA2, DASH, "waves, non-agonist"))):
        y = 0.285 - 0.052*i
        axl.plot([0.56, 0.635], [y, y], color=c, ls=ls, lw=2.4,
                 transform=axl.transAxes, clip_on=False)
        axl.text(0.655, y, nm, transform=axl.transAxes, fontsize=10.5, color=DIM, va="center")
    clock = fig.text(0.037, 0.908, "", fontsize=13.5, color=FG, family="monospace")
    idx = np.arange(2*NPC)
    w = FFMpegWriter(fps=24, bitrate=5600,
                     metadata=dict(title="Net inward transport and spatial proofreading"))
    with w.saving(fig, "transport.mp4", dpi=100):
        for f in range(NF):
            for p, (P, F) in enumerate(out):
                trav = F[f] == 0; arr = F[f] == 1; xy = (P[f]-C)*A_UM
                sc_t[p].set_offsets(xy[trav])
                sc_t[p].set_color(np.where(idx[trav] < NPC, AG, NA))
                sc_a[p].set_offsets((park[arr]-C)*A_UM)
                sc_a[p].set_color(np.where(idx[arr] < NPC, AG, NA))
                txt[p].set_text(f"delivered    agonist {int(cum[2*p][f]):3d}"
                                f"    non-agonist {int(cum[2*p+1][f]):3d}")
            for i in range(4):
                lines[i].set_data(T[:f+1], cum[i][:f+1])
            clock.set_text(f"t = {T[f]:6.0f} s  ({int(T[f])//60:02d}:{int(T[f]) % 60:02d})")
            w.grab_frame()
    plt.close(fig)


if __name__ == "__main__":
    main()
