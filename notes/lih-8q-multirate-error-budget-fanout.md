# Rate classes, a searched error budget and control fan-out for controlled LiH

## Approach

The circuit is a symmetric second-order product formula for the controlled LiH evolution, with qubit 0 as control. Each rotation is a controlled Pauli gadget: a balanced CNOT tree with the rotation split into Rz(a/2) and Rz(-a/2) around a CNOT from the control. The identity term becomes a single relative phase on the control. Rotations are synthesized by gridsynth (Ross-Selinger, via pygridsynth), as in `baselines/baselines.py`. What changes is how terms are ordered and how the error budget is spent.

- **Rate classes:** the 104 non-identity terms are split by |c| / max|c|. Here, 68 small terms and 36 large ones. Each class is applied as greedy commuting groups, and adjacent halves of the same group are merged.
- **Control fan-out:** the control is copied onto 3 clean ancillas at the start, with CNOTs that are undone at the end. The terms of each disjoint layer of a commuting group take their controls from the 4 copies in turn, so up to 4 controlled rotations run in parallel. This is the fan-out of the baseline's ancilla-fanout variant. It changes neither the T-count nor the error, only the T-depth.
- **Nesting:** the small terms form the outer Strang splitting: half of them at each edge of the step, with the large terms in between. One step is enough, because the exact Trotter error of this ordering is 0.76 ε.
- **Search:** 5,852 distinct structures were enumerated: two class thresholds, a drop threshold, step multipliers per class, and edge or centre placement for each outer class. Each was scored by the exact phase-invariant error of its product formula, with no synthesis. The error includes the block where the control is 0.
- **Error model:** each structure's T-count was predicted at the loosest rotation precision whose total error fits 0.98 ε. The model adds Trotter error and synthesis error in quadrature, with the synthesis error growing like the square root of the number of rotations. On this task the fitted constant came out between 1.4 and 1.7.
- **Tuning:** the 8 best predicted structures were synthesized, and their rotation precision was tuned against the pinned verifier, by bisection and then a dense scan of looser precisions. A point counts only if it passes with the same 0.98 ε headroom the baselines use.

## Key parameters and reproducibility

- **Task:** `molecular-evolution.lih-8q-controlled-t0.63-eps1e-3`
- **Classes:** threshold 0.12 of max|c|. No terms dropped.
- **Steps:** 1, with the small terms at the edges.
- **Rotation precision:** 1.68e-5 per rotation, the same for every rotation.
- **Ancillas:** 3, holding copies of the control.
- **Source code:** the search script is not published. The gadget compilation and synthesis are those of `baselines/baselines.py`.

## Results and tradeoffs

T-count 17,516, T-depth 12,290, 3 ancillas, verified error 9.02e-4. Against `submissions/baseline-lih-8q-ancilla-fanout/` (19,688 and 12,126 with 3 ancillas), that is 11.0% fewer T gates for 1.4% more T-depth. The same circuit without fan-out has T-depth 14,198.

The fan-out lowers the T-depth less here than in the baseline: by 13%, against 19% there. A likely cause: splitting the terms into two rate classes splits the commuting groups too, so the disjoint layers are smaller and fewer rotations share a layer. Packing the layers across class boundaries, where terms commute, could recover part of that.
