# kinetic-proof

Spatial proofreading in the immunological synapse: does bidirectional
transport sharpen ligand discrimination?

## What is here

A theory of spatial proofreading under directed transport, an agent-based
simulation of cluster transport on the synapse disc, and the manuscript.

The central negative result: the mature synapse runs at Peclet number
**2.1**, so its transport is diffusive and discrimination follows the
square-root law of diffusive spatial proofreading, not the linear
advective law. The advective hypothesis is stated, tested and rejected.

The surviving positive result: **bidirectional** transport (outward
anterograde actin waves interleaved with inward retrograde flow) raises
discrimination 14.2 -> 32.1 at the measured outward fraction, at a cost
of 2% of delivery. The gain is controlled by a single dimensionless
group, k_off(agonist) * tau.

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
