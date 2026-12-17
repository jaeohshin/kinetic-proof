# Open questions

State as of 17 December 2026 (commit adding this file). Each item says
what is unresolved, where it sits in the manuscript, and what would
settle it.

## 1. The square-root law fits less tightly than it did

At the N = 2 operating point the simulation gives discrimination 14.2.
Eq. (1), the diffusive law, predicts 16.5 — a 16% gap. Eq. (2), the
advective law, predicts 310.5.

The conclusion is unaffected: the advective law is wrong by a factor of
22, the diffusive law by 16%. But an earlier run, under a different
cluster-placement convention, gave 15.9 against 16.5, a 4% gap, and that
tighter agreement was quoted in earlier drafts. The present number comes
from the convention in `src/score_engaged_time.py`, which every other
number in the manuscript now shares.

Where: Section 4, "Motion and scaling law".

To settle: decide whether the residual is a placement artefact, a
finite-lattice effect, or a real limitation of the 1D law applied to
radial geometry. Appendix B derives the radial correction; comparing
against it rather than against Eq. (1) is the obvious next check.

## 2. Part of the gain map falls below 1.00

Over 1266 usable grid points the median gain is 1.61x and the maximum
2.36x. 43 points fall below 1.00x, the smallest 0.95x. All sit at
k_off(non-agonist) * tau <~ 0.3, where neither ligand decays much over a
crossing.

An earlier, coarser map reported no points below 1.00x and a maximum of
4.10x; both differences come from the grid, not from the physics. The
sub-1.0 region was previously flagged as possibly tail noise. It is real.

Where: Section 5, "Robustness"; Table 3; Appendix H.

To settle: nothing numerical is outstanding. What is open is whether to
present the mechanism as strictly non-negative, which it is not, or to
state the regime in which it helps, which is what the manuscript now
does.

## 3. T_sw is unmeasured

The wave switching time sets the magnitude of the only surviving effect.
Discrimination rises monotonically as T_sw falls, with no optimum, so
the model supports tunability but not tuning. At T_sw = 300 s, longer
than the crossing time, the effect nearly vanishes (15.1 against 14.2).

Where: Section 7, first paragraph.

To settle: measure the persistence time of anterograde runs in the
assay of Kumari et al. 2025. The quantity needed is the mean duration of
a single outward excursion, not the outward fraction, which is already
reported.

## 4. Two scorings, both defensible

The manuscript scores the fraction of complexes still bound on arrival
at the cSMAC. But the cSMAC is also where signalling terminates, so the
output might instead be the time a complex stays engaged before arriving.

Both are computed. They agree on direction and nearly on magnitude
(gain 2.26x vs 2.15x at the measured outward fraction; control-to-WASP
ratio 1.71x vs 1.69x). They disagree on absolute level: engaged time is
capped at k_off(non-agonist) * <T> = 4.21, against an equilibrium ratio
of 251, so under that reading transport costs discrimination rather
than creating it.

Where: Section 7; Figure 5; `src/score_engaged_time.py`.

To settle: an experiment that distinguishes signal accumulated during
transit from signal read at arrival. Whether cSMAC arrival terminates or
reports the signal is the underlying question.

## 5. The 2D off-rate ranking is contested, and the model depends on it

The mechanism requires that the agonist unbind more slowly than the
non-agonist. Force-free single-molecule imaging supports this. The
micropipette adhesion-frequency assay gives the opposite ranking, with
the agonist unbinding fastest.

The two assays differ in applied load, and agonist complexes are the
ones whose lifetime rises with force, so the rankings need not be
reconcilable at a single load. The model is falsified if the micropipette
ranking holds in an intact synapse.

Where: Section 2, after Table 1.

## 6. Not modelled

- **Force-dependent lifetime.** Off-rates are force-independent. Catch
  bonds under actin-driven load would make the effective lifetime depend
  on radial position through the local flow speed.
- **Size-based segregation.** The simulation carries one transported
  species, so it reproduces the transport of Siokis et al. 2018 but not
  its bull's-eye organisation. Whether the full two-species model changes
  the Peclet number is untested.
- **Cell-cell geometry.** Parameters derive from supported-bilayer
  experiments. The measured D ~ 1/N scaling for membrane-bound oligomers
  is attributed to substrate contact, which a cell-cell synapse lacks.
  Saffman-Delbruck and that scaling give Pe = 2.4 and Pe = 21 at N = 10.
- **Cluster density.** kappa = 224 /s corresponds to a partner spacing of
  7.3 nm, at the upper end of reported microcluster densities.

## 7. Figure note

`figures/fig_scan.png` panel (a): the automated layout check flags the
"one-way" label as overlapping a line. By eye it sits clear below the
dashed baseline. Treated as a false positive.
