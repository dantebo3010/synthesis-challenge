# Multirate Trotter with a searched error budget for Heisenberg 10q

## Approach

The circuit is a symmetric second-order product formula for the 10-qubit Heisenberg task. Its rotations are compiled as Pauli gadgets with balanced CNOT trees and synthesized by gridsynth (Ross-Selinger, via pygridsynth), as in `baselines/baselines.py`. What changes is how the error budget is spent.

- **Rate classes:** the 37 terms are split by |c| / max|c|. The largest |c| is 1.0, and the smallest is a single Z field of 0.025 on qubit 0. The next smallest term is 0.23, so the field term forms a class of its own.
- **Nesting:** the field term is the outer Strang splitting. Half of it is applied at each edge of the sequence, and the other 36 terms get 6 second-order Trotter steps between those halves, as greedy commuting groups with adjacent halves merged.
- **Search:** 420 distinct structures were enumerated: two class thresholds, a drop threshold, step multipliers per class, and edge or centre placement for each outer class. Each was scored by the exact phase-invariant error of its product formula, with no synthesis.
- **Error model:** each structure's T-count was predicted at the loosest rotation precision whose total error fits 0.98 ε. The model adds Trotter error and synthesis error in quadrature, with the synthesis error growing like the square root of the number of rotations. On this task the fitted constant came out between 1.7 and 2.0.
- **Tuning:** the 6 best predicted structures were synthesized, and their rotation precision was tuned against the pinned verifier, by bisection and then a dense scan of looser precisions. A point counts only if it passes with the same 0.98 ε headroom the baselines use.

## Key parameters and reproducibility

- **Task:** `lattice-evolution.heisenberg-10q-uncontrolled-t0.11-eps1e-3`
- **Classes:** threshold 0.2 of max|c|. No terms dropped.
- **Steps:** 6 for the 36 larger terms, 1 for the field term.
- **Rotation precision:** 1.1382823452540493e-5 per rotation, the same for every rotation. This is not what separates the entry from the baseline: every precision from 1.105e-5 to 1.165e-5, the baseline's own tuned value included, gives the same circuit.
- **Source code:** the search script is not published, but the circuit rebuilds from this description with `baselines/baselines.py`: the grouped 6-step circuit over the 36 terms with |c| >= 0.2 max|c|, with one `ZIIIIIIIII` gadget of angle c t before it and one after it, passed through `peephole_circuit`.

## Results and tradeoffs

T-count 16,682, T-depth 3,510, no ancillas, verified error 9.41e-4. Against `submissions/baseline-heisenberg-10q-commuting-groups/` (17,202 and 3,414), that is 3.0% fewer T gates for 2.8% more T-depth: a record (a new tradeoff point on the frontier), not a significant record.

The whole gain is the placement of the field term. The baseline applies it inside each of the 6 steps, 12 rotations in all; here it is applied twice, at the edges, so the entry uses 311 rotations against 321. The other rotations, and the commuting groups apart from the field term, are unchanged, which accounts for the 520 T gates saved. The Trotter error this adds is small, because the field is weak. The gain is limited because only one term is small. A larger gain on this task would need a better ordering of the coupling terms within each step.
