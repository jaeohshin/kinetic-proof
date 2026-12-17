# kinetic-proof

Net inward transport sets spatial proofreading in the immunological
synapse.

## What is here

A theory of spatial proofreading under directed transport, an agent-based
simulation of cluster transport on the synapse disc, and the manuscript.

The central negative result: the mature synapse runs at Peclet number
**2.1**, so its transport is diffusive and discrimination follows the
square-root law of diffusive spatial proofreading, not the linear
advective law. The advective hypothesis is stated, tested and rejected.

The positive result: discrimination is set by the **net inward drift**,
not by how that drift is produced. Slowing the flow and sending a
fraction of clusters outward fall on one curve while the outward runs are
short, rising from 14.2 at full drift to 59.2 at zero. Roughly 40% of TCR
microclusters do move outward, carried by anterograde actin waves coupled
through WASP, which places the synapse near zero net drift.

Waves are not an efficient route to it: at the measured switching time
they recover 71% of the zero-drift value, because the rim truncates long
outward runs. Their interest is that the outward fraction is a knob the
cell is observed to turn, while the flow speed, which also supplies the
load for the catch-bond step, is not.

The result survives a change of scoring. If arrival at the cSMAC ends
signalling rather than reading it out, the quantity to score is the time
a cluster stays engaged before arrival. Both scorings give the same
direction and nearly the same gain (2.26x vs 2.15x at the measured
outward fraction); the absolute discrimination differs, because engaged
time is capped at k_off(non-agonist) * <T> by the length of the journey.
See `src/score_engaged_time.py` and `figures/scoring.png`.

All numbers in the manuscript come from a single cluster-placement
convention, the one in `src/score_engaged_time.py`.

## Layout

```
paper/     manuscript source (LaTeX) and compiled PDF
figures/   figures, one PNG each
src/       simulation kernels and analysis
video/     transport.mp4, one-way against outward waves
```

## Scope

The model treats the lifetime-dependent component of discrimination,
upstream of T cell activation proper. Binding is not activation: see the
manuscript's Background and Scope sections.

## Reproducing

Simulation kernels are numba-compiled and run on CPU. One 2000-cluster
replicate takes about 0.05 s.

```
pip install numpy numba matplotlib scipy
python -c "import src.abm"
```

## Open questions

What is unresolved, and what would settle each item: `OPEN_QUESTIONS.md`.
