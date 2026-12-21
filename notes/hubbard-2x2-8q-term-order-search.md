# Term order found by annealing against the exact Trotter error

## Approach

The circuit is a symmetric second-order product formula for the 2x2 Hubbard evolution. Each rotation is a Pauli gadget with a balanced CNOT tree, built with `pauli_gadget` from `baselines/baselines.py` and synthesized by gridsynth (Ross-Selinger, via pygridsynth). The 8 conserved single-qubit Z terms are applied once, exactly, as the baselines do. What is searched is the order of the other 20 terms within a step.

- **Cost model:** a step is an order of the terms forward, then reversed. Consecutive rotations that commute collapse into one layer, where two halves of the same term merge into one rotation. That happens at the centre of each step and across step boundaries. So the order sets both the Trotter error and the rotation count.
- **Scoring:** each order was scored by the exact phase-invariant error of its product formula, from the dense 256-dimensional unitary, and by its predicted T-count at the best step count. The prediction adds Trotter and synthesis error in quadrature, with the synthesis error growing like the square root of the number of rotations. It reproduces both the term-ordered and commuting-groups baselines to within 1%.
- **Search:** simulated annealing over orders, moving or swapping one term at a time, in 4 chains of 1,200 steps; 3 of the 4 chains reached the same predicted T-count. Two chains started from the task's own order, one from the greedy commuting groups, and one from a random order.
- **Tuning:** the 4 best orders were synthesized, and their rotation precision was tuned against the pinned verifier. A point counts only if it passes with the same 0.98 ε headroom the baselines use.

## Key parameters and reproducibility

- **Task:** `lattice-evolution.hubbard-2x2-8q-uncontrolled-t0.26-eps1e-3`
- **Order found:** each step applies 8 hopping terms, the 4 on-site ZZ interactions, then the other 8 hopping terms, mirrored back. Each of these 3 parts commutes internally, so a step is 5 layers of rotations, and the outer and centre layers merge across halves.
- **First hopping part (8 terms):** `IIIIIXZX`, `IIIIIYZY`, `IIIIYZYI`, `IIYZYIII`, `IXZXIIII`, `IYZYIIII`, `XZZZZZXI`, `YZYIIIII`.
- **Second hopping part (8 terms):** `IIIIXZXI`, `IIIXZXII`, `IIIYZYII`, `IIXZXIII`, `IXZZZZZX`, `IYZZZZZY`, `XZXIIIII`, `YZZZZZYI`.
- **Note on the split:** both parts mix X-type and Y-type hopping terms across bonds. Splits that keep the XZX and YZY terms of each bond together have a larger Trotter error, so the split matters.
- **Steps:** 6, with 152 rotations in all, plus the 8 conserved terms.
- **Rotation precision:** 1.35e-5 per rotation, the same for every rotation.
- **Source code:** the search script is not published. Gadgets and synthesis come from `baselines/baselines.py`, but the order of the gadgets within each commuting layer is this search's own, so the CNOT count differs from what the baseline's builder would give for the same order.

## Results and tradeoffs

T-count 8,144, T-depth 4,546, no ancillas, verified error 8.86e-4. Against `submissions/baseline-hubbard-2x2-8q-term-ordered/` (12,718 and 12,382), that is 36% fewer T gates and 63% less T-depth. Against `submissions/baseline-hubbard-2x2-8q-commuting-groups/` (13,728 and 8,060), it is 41% fewer T gates and 44% less T-depth.

The search rediscovered a split by term type: hopping, interaction, hopping. `fieldnotes/2026-12-21-hubbard-rate-classes-by-magnitude.md` had pointed there, after splitting by coefficient size gave nothing. Both parts of the hopping split hold 8 terms, and each part commutes internally, so a step costs about 25 rotations, against 38 for the task's own order. The task allows 4 ancillas, which this circuit does not use. Parity ancillas could lower its T-depth further.

Several splits of the hopping terms into two commuting sets of 8 have the same Trotter error and T-count. The search scored Trotter error and T-count only, so it did not choose among them for T-depth, and some of them give a lower T-depth than this one.
