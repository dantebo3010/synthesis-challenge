# Term order found by annealing, with parity ancillas

## Approach

The circuit is a symmetric second-order product formula for the 2x2 Hubbard evolution. Each rotation is a Pauli gadget with a balanced CNOT tree, synthesized by gridsynth (Ross-Selinger, via pygridsynth), as in `baselines/baselines.py`. The 8 conserved single-qubit Z terms are applied once, exactly, as the baselines do. What is searched is the order of the other 20 terms within a step.

- **Cost model:** a step is an order of the terms forward, then reversed. Consecutive rotations that commute collapse into one layer, where two halves of the same term merge into one rotation. That happens at the centre of each step and across step boundaries. So the order sets both the Trotter error and the rotation count.
- **Scoring:** each order was scored by the exact phase-invariant error of its product formula, from the dense 256-dimensional unitary, and by its predicted T-count at the best step count. The prediction adds Trotter and synthesis error in quadrature, with the synthesis error growing like the square root of the number of rotations. It reproduces both the term-ordered and commuting-groups baselines to within 1%.
- **Search:** simulated annealing over orders, moving or swapping one term at a time, in 4 chains of 1,200 steps; 3 of the 4 chains reached the same predicted T-count. Chains started from the task's own order, from the greedy commuting groups, and from a random order.
- **Parity ancillas:** each commuting layer is split into chunks of up to 4 terms that commute qubit by qubit. A chunk shares one basis change per qubit, computes each term's parity into its own ancilla, rotates the 4 ancillas in parallel, and uncomputes. This is the gadget of the baseline's parity-ancillas variant. It leaves the T-count unchanged and lowers the T-depth. The 8 conserved Z terms are applied the same way, in 2 chunks.
- **Tuning:** the 4 best orders were synthesized, and their rotation precision was tuned against the pinned verifier. A point counts only if it passes with the same 0.98 ε headroom the baselines use.

## Key parameters and reproducibility

- **Task:** `lattice-evolution.hubbard-2x2-8q-uncontrolled-t0.26-eps1e-3`
- **Order found:** each step applies 8 hopping terms, the 4 on-site ZZ interactions, then the other 8 hopping terms, mirrored back. Each of these 3 parts commutes internally, so a step is 5 layers of rotations, and the outer and centre layers merge across halves.
- **Steps:** 6, with 152 rotations in all, plus the 8 conserved terms.
- **Rotation precision:** 2.78e-5 per rotation, the same for every rotation. It was found by scanning precisions looser than the 1.35e-5 used without ancillas, where the verified error stayed under 0.98 ε.
- **Ancillas:** 4, all returned to |0>.
- **Source code:** the search script is not published. The gadget compilation and synthesis are those of `baselines/baselines.py`.

## Results and tradeoffs

T-count 7,984, T-depth 3,896, 4 ancillas, verified error 8.52e-4. Against `submissions/baseline-hubbard-2x2-8q-term-ordered/` (12,718 and 12,382), that is 37% fewer T gates and 69% less T-depth. Against `submissions/baseline-hubbard-2x2-8q-commuting-groups/` (13,728 and 8,060), it is 42% fewer T gates and 52% less T-depth.

The same order without ancillas, at precision 1.35e-5, has T-count 8,144 and T-depth 4,546. At that precision the 4 ancillas lower the T-depth by 13%, to 3,944. The looser precision then saves another 160 T gates. The verified error is not monotone in the requested precision, since the error of each gridsynth word varies, so the scan kept the loosest precision that passed: 8.52e-4 here, against 9.76e-4 at 1.52e-5.
