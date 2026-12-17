# Open questions

State as of 17 December 2026. Each item says what is unresolved, where it
sits in the manuscript, and what would settle it.

## 1. How long is one outward run?

`T_sw`, the time a cluster spends in the outward state, is unmeasured, and
it decides how much of the zero-drift limit the waves reach: 103% at
T_sw = 1 s, 71% at 10 s, 31% at 100 s. The controlling quantity is the
length of a single outward run, `v * T_sw`, against the disc radius. The
outward fraction, which is measured, fixes only the nominal net drift
`v(1 - 2 f_out)`; it does not fix how much of that drift reduction
survives the boundary.

Where: Section 5, "Two routes, one variable"; Figure 4b; Section 7.

To settle: measure the persistence time of a single anterograde run in
the assay of Kumari et al. 2025 — not the outward fraction, which is
already reported.

## 2. Does bidirectionality buy anything beyond the net drift?

Within these simulations, no. At every nominal net drift below 0.6,
sending clusters outward recovers less discrimination than simply slowing
the flow by the same factor (Figure 4a); at zero nominal drift it reaches
59.2 by slowing against 42.2 with waves at T_sw = 10 s. The reason is
geometric: an outward run that would carry a cluster past the rim is
truncated there, so alternating between two biased states rectifies into a
residual inward drift.

The case for waves is therefore biological, not physical. The cell cannot
switch off retrograde flow, which also supplies the load for the
catch-bond step; it can set the outward fraction, and WASP does.

Where: Section 5; Section 7, second paragraph.

To settle: nothing numerical. What remains open is whether some property
of bidirectional transport not captured here — correlated runs, spatially
structured waves, coupling to cluster size — does more than reduce net
drift.

## 3. The square-root law fits to 16%, not 4%

At the N = 2 operating point the simulation gives 14.2 against 16.5 from
the diffusive law and 310.5 from the advective one. The conclusion holds —
the advective law is wrong by a factor of 22 — but an earlier run under a
different cluster-placement convention gave 15.9, and that tighter
agreement appeared in earlier drafts. All numbers now come from one
convention, the one in `src/score_engaged_time.py`.

Where: Section 4, "Motion and scaling law".

To settle: compare against the radial correction of Appendix B rather
than against the 1D law.

## 4. Two scorings, and where a ligand sits between them

The manuscript scores the fraction of complexes still bound on arrival at
the cSMAC. The cSMAC is also where signalling terminates, so the output
might instead be the time a complex stays engaged before arriving.

This is not an open hypothesis: Cemerski et al. 2008 showed that which
applies depends on ligand quality, the cSMAC lowering the integrated
signal of long-lived ligands and raising that of weak ones. The two
scorings here are therefore the two limits of one system.

Both are computed. They agree on direction and nearly on magnitude (gain
2.26x vs 2.15x at the measured outward fraction; control-to-WASP ratio
1.71x vs 1.69x) and disagree on absolute level: engaged time is capped at
k_off(non-agonist) * <T> = 4.21, against an equilibrium ratio of 251.

Where: Section 7; Figure 6; `src/score_engaged_time.py`.

To settle: a model that contains the signalling-degradation balance of
Cemerski 2008, so that a ligand's position between the two limits is
computed rather than assumed.

## 4a. What the prior work already covers

Reviewers will ask. Mossman et al. 2005 showed that microclusters trapped
at the periphery signal for longer; Cemerski 2007 and 2008 showed that a
weak agonist forming a cSMAC poorly stimulates more than wild-type, with
a continuum model; Siokis 2020 proposed centripetal flow as an affinity
modulator in an agent-based model. None computes ligand discrimination
as a function of transport, names the scaling law it obeys, or compares
ligands of different lifetime under changed transport. That boundary is
stated in Section 1 and should stay there.

## 5. The 2D off-rate ranking is contested, and the model depends on it

The mechanism requires that the agonist unbind more slowly than the
non-agonist. Force-free single-molecule imaging supports this. The
micropipette adhesion-frequency assay gives the opposite ranking.

The two assays differ in applied load, and agonist complexes are the ones
whose lifetime rises with force, so the rankings need not be reconcilable
at a single load. The model is falsified if the micropipette ranking holds
in an intact synapse.

Where: Section 2, after Table 1.

## 6. Not modelled

- **Force-dependent lifetime.** Off-rates are force-independent. Catch
  bonds under actin-driven load would make the effective lifetime depend
  on radial position through the local flow speed.
- **Size-based segregation.** One transported species, so the model
  reproduces the transport of Siokis et al. 2018 but not its bull's-eye.
  Whether the full two-species model changes the Peclet number is untested.
- **Cell-cell geometry.** Parameters derive from supported bilayers. The
  measured D ~ 1/N scaling for membrane-bound oligomers is attributed to
  substrate contact, which a cell-cell synapse lacks. Saffman-Delbruck and
  that scaling give Pe = 2.4 and Pe = 21 at N = 10.
- **Cluster density.** kappa = 224 /s corresponds to a partner spacing of
  7.3 nm, at the upper end of reported microcluster densities.

## 7. Figure note

`figures/fig_scan.png` panel (a): the automated layout check flags the
"one-way" label as overlapping a line. By eye it sits clear below the
dashed baseline. Treated as a false positive.
