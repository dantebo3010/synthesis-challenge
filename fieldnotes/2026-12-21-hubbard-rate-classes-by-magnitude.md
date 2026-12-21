---
title: "Rate classes by coefficient size give nothing on the Hubbard tasks"
date: 2026-12-21
author: "@MathysRennela"
task: "lattice-evolution.hubbard-2x2-8q-uncontrolled-t0.26-eps1e-3"
---

## Hypothesis and setup

The idea was to split the terms into rate classes by |c| / max|c|, nest the classes as Strang splittings with the small terms at the edges or at the centre, and search the class thresholds, step counts and rotation precision against the exact phase-invariant error. Rotations were compiled as Pauli gadgets and synthesized by gridsynth, as in `baselines/baselines.py`, with conserved single-qubit terms applied once as the baselines do. The same search gave board-advancing circuits for H4 and LiH, proposed in https://github.com/unitaryfoundation/synthesis-challenge/pull/58 and https://github.com/unitaryfoundation/synthesis-challenge/pull/59.

It was run on two tasks:

- `lattice-evolution.hubbard-2x2-8q-uncontrolled-t0.26-eps1e-3`
- `lattice-evolution.hubbard-1x4-8q-controlled-t0.28-eps1e-3`

## Outcome

- **Hubbard 2x2:** best verified error `9.79e-4` (target epsilon: `1e-3`), `T-count = 13728`, `T-depth = 8060`, `ancillas = 0`. That is exactly `submissions/baseline-hubbard-2x2-8q-commuting-groups/`.
- **Hubbard 1x4, controlled:** best verified error `9.54e-4` (target epsilon: `1e-3`), `T-count = 24582`, `T-depth = 13776`, `ancillas = 0`. That is exactly `submissions/baseline-hubbard-1x4-8q-commuting-groups/`, and well above the 17,166 of `submissions/baseline-hubbard-1x4-8q-term-ordered/`.
- **Why it was abandoned:** once the conserved on-site terms are taken out, every remaining term has the same |c|. All terms land in a single class whatever the thresholds, so the search collapses to plain second-order Trotter over commuting groups, and only 8 distinct structures were left to score. It cannot do better than the commuting-groups baseline, which already sits at its best step count.

## What would make a retry worthwhile

Classes would have to be defined by term type rather than size: hopping terms against interaction terms, or the horizontal and vertical bonds of the lattice. Those split the Hamiltonian into pieces that commute internally and whose commutators differ in size, which is where a multirate formula gains. Since the term-ordered baseline beats commuting groups on T-count for both tasks, the search should also include term order, not only grouping. For tasks whose coefficients spread over a wide range, such as the molecular ones, the magnitude classes do help.
