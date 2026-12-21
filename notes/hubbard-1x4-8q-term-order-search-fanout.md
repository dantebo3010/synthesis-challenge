# Term order found by annealing, with control fan-out

## Approach

The circuit is a symmetric second-order product formula for the controlled 1x4 Hubbard evolution, with qubit 0 as control. Each rotation is a controlled Pauli gadget with a balanced CNOT tree, synthesized by gridsynth (Ross-Selinger, via pygridsynth), as in `baselines/baselines.py`. The 8 conserved single-qubit Z terms are applied once, exactly, as the baselines do. What is searched is the order of the other 16 terms within a step.

- **Cost model:** a step is an order of the terms forward, then reversed. Consecutive rotations that commute collapse into one layer, where two halves of the same term merge into one rotation. That happens at the centre of each step and across step boundaries. So the order sets both the Trotter error and the rotation count.
- **Scoring:** each order was scored by the exact phase-invariant error of its product formula, from the dense 256-dimensional unitary, and by its predicted T-count at the best step count. The prediction adds Trotter and synthesis error in quadrature, with the synthesis error growing like the square root of the number of rotations. It reproduces both the term-ordered and commuting-groups baselines to within 2%.
- **Search:** simulated annealing over orders, moving or swapping one term at a time, in 4 chains of 1,200 steps. Chains started from the task's own order, from the greedy commuting groups, and from a random order.
- **Control fan-out:** the control is copied onto 3 clean ancillas at the start, with CNOTs that are undone at the end. The terms of each disjoint layer take their controls from the 4 copies in turn, so up to 4 controlled rotations run in parallel. This is the fan-out of the baseline's ancilla-fanout variant. It changes neither the T-count nor the error, only the T-depth.
- **Tuning:** the 4 best orders were synthesized, and their rotation precision was tuned against the pinned verifier. A point counts only if it passes with the same 0.98 ε headroom the baselines use.

## Key parameters and reproducibility

- **Task:** `lattice-evolution.hubbard-1x4-8q-controlled-t0.28-eps1e-3`
- **Order found:** each step applies 5 hopping terms, the 4 on-site ZZ interactions, then the other 7 hopping terms, mirrored back. Each of these 3 parts commutes internally, so a step is 5 layers of rotations, and the outer and centre layers merge across halves.
- **Steps:** 6, with 125 rotations in all.
- **Rotation precision:** 1.35e-5 per rotation, the same for every rotation.
- **Ancillas:** 3, holding copies of the control.
- **Source code:** the search script is not published. The gadget compilation and synthesis are those of `baselines/baselines.py`.

## Results and tradeoffs

T-count 13,822, T-depth 6,730, 3 ancillas, verified error 9.03e-4. Against `submissions/baseline-hubbard-1x4-8q-ancilla-fanout/` (24,582 and 12,696 with 3 ancillas), that is 44% fewer T gates and 47% less T-depth. The same circuit without fan-out has T-depth 9,018, so the 3 ancillas lower the T-depth by 25%.

The search rediscovered a split by term type: hopping, interaction, hopping. `fieldnotes/2026-12-21-hubbard-rate-classes-by-magnitude.md` had pointed there, after splitting by coefficient size gave nothing. The parts of that split are large commuting sets, which pack into wide disjoint layers, and that is what fan-out needs to run controlled rotations in parallel.
