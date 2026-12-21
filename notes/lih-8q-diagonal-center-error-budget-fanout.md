# Diagonal terms at the centre, a searched error budget and control fan-out for controlled LiH

## Approach

The circuit is a symmetric second-order product formula for the controlled LiH evolution, with qubit 0 as control. Each rotation is a controlled Pauli gadget: a balanced CNOT tree with the rotation split into Rz(a/2) and Rz(-a/2) around a CNOT from the control. The identity term becomes a single relative phase on the control. Rotations are synthesized by gridsynth (Ross-Selinger, via pygridsynth), as in `baselines/baselines.py`. What changes is where the terms sit in the step and how the error budget is spent.

- **Term split:** the 104 non-identity terms split into the 36 Z-type (diagonal) terms and the 68 others. The search reached this split as a threshold of 0.12 max|c|, but any threshold from 0.05 to 0.16 of max|c| gives the same split, because the 36 largest terms are exactly the diagonal ones.
- **Placement:** the 68 off-diagonal terms form the outer Strang splitting, in greedy commuting groups with half of them at each edge of the step. The 36 diagonal terms commute with each other, so they sit at the centre and each is applied once at its full angle. Every term runs once per step, at the same rate.
- **Control fan-out:** the control is copied onto 3 clean ancillas at the start, with CNOTs that are undone at the end. The terms of each disjoint layer of a commuting group take their controls from the 4 copies as the layers allow: of the 172 controlled gadgets, 121 use qubit 0, 33 the first ancilla and 9 each the other two. This is the fan-out of the baseline's ancilla-fanout variant. It changes neither the T-count nor the error, only the T-depth.
- **Search:** 5,852 distinct structures were enumerated: two class thresholds, a drop threshold, step multipliers per class, and edge or centre placement for each outer class. Each was scored by the exact phase-invariant error of its product formula, with no synthesis. The error includes the block where the control is 0.
- **Error model:** each structure's T-count was predicted at the loosest rotation precision whose total error fits 0.98 ε. The model adds Trotter error and synthesis error in quadrature, with the synthesis error growing like the square root of the number of rotations. On this task the fitted constant came out between 1.4 and 1.7.
- **Tuning:** the 8 best predicted structures were synthesized, and their rotation precision was tuned against the pinned verifier, by bisection and then a dense scan of looser precisions. A point counts only if it passes with the same 0.98 ε headroom the baselines use.

## Key parameters and reproducibility

- **Task:** `molecular-evolution.lih-8q-controlled-t0.63-eps1e-3`
- **Split:** the 36 Z-type terms at the centre, the 68 others at the edges. No terms dropped.
- **Steps:** 1.
- **Rotation precision:** 1.68e-5 per rotation, the same for every rotation.
- **Rotations:** 345, against 409 for the baseline.
- **Ancillas:** 3, holding copies of the control.
- **Source code:** the search script is not published. The structure is the baseline recipe (`trotter2-gridsynth-grouped`, 1 step) with the sweep reversed, so that the diagonal group lands at the centre of the step instead of the edges, and the precision retuned. The gadget compilation and synthesis are those of `baselines/baselines.py`.

## Results and tradeoffs

T-count 17,516, T-depth 12,290, 3 ancillas, verified error 9.02e-4. Against `submissions/baseline-lih-8q-ancilla-fanout/` (19,688 and 12,126 with 3 ancillas), that is 11.0% fewer T gates for 1.4% more T-depth. The same circuit without fan-out has T-depth 14,198.

The gain in T-count comes from the number of rotations, not from their precision. The baseline's greedy grouping already makes the 36 diagonal terms its first group, but places that group at the edges, where a single symmetric step applies it twice. Moving it to the centre applies each diagonal term once, which removes 64 rotations (409 against 345). The price is a higher Trotter error: 0.76 ε here against 0.44 ε for the baseline, both computed exactly, so the rotations must be tighter, 1.68e-5 against the baseline's 3.19e-5, or about 50.8 T gates per rotation against 48.1.

The fan-out lowers the T-depth by 13% here, against 19% in the baseline. The depth is limited by the chains of gadgets on the system qubits rather than by the control: with a single ancilla, giving each controlled CNOT whichever copy keeps the T-depth lowest under the verifier's T-depth rule gives 12,334, so the second and third copies buy only 44 layers between them. The same greedy assignment with all 3 ancillas gives 12,288, within 2 of the circuit as submitted.
