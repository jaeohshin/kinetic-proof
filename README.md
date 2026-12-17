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
discrimination 14.7 -> 32.8 at the measured outward fraction, at a cost
of 2% of delivery. The gain is controlled by a single dimensionless
group, k_off(agonist) * tau.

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
