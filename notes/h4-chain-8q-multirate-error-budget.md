# Multirate Trotter with a searched error budget

## Approach

The circuit is a symmetric second-order product formula for the H4 chain. Its rotations are compiled as Pauli gadgets with balanced CNOT trees and synthesized by gridsynth (Ross-Selinger, via pygridsynth), as in `baselines/baselines.py`. What changes is how the error budget is spent.

- **Rate classes:** the 184 non-identity terms are split by |c| / max|c| into three classes: 100 large terms, 64 medium terms and the 20 smallest. Each class is applied as greedy commuting groups, and adjacent halves of the same group are merged.
- **Nesting:** the classes are nested Strang splittings. The 20 smallest terms are applied once, at the centre of the whole sequence. The medium and large terms get 4 Trotter steps, with the medium terms at the centre of each step. Every variant considered is a symmetric second-order formula.
- **Search:** about 13,900 structures were enumerated: two class thresholds, a drop threshold, step multipliers per class, and edge or centre placement for each outer class. Each was scored by the exact phase-invariant error of its product formula, with no synthesis. That error is cheap to compute here, because the system space has dimension 256.
- **Error model:** each structure's T-count was predicted at the loosest rotation precision whose total error fits 0.98 ε. The model adds Trotter error and synthesis error in quadrature, with the synthesis error growing like the square root of the number of rotations. On this task the fitted constant came out between 1.8 and 2.3.
- **Tuning:** the 8 best predicted structures were synthesized, and their rotation precision was tuned against the pinned verifier, by bisection and then a dense scan of looser precisions. A point counts only if it passes with the same 0.98 ε headroom the baselines use.

## Key parameters and reproducibility

- **Task:** `molecular-evolution.h4-chain-8q-uncontrolled-t0.62-eps1e-3`
- **Classes:** thresholds 0.07 and 0.025 of max|c|. No terms dropped.
- **Steps:** 4 for the medium and large terms, 1 for the 20 smallest.
- **Rotation precision:** 9.4e-6 per rotation, the same for every rotation.
- **Source code:** the search script is not published. The gadget compilation and synthesis are those of `baselines/baselines.py`.

## Results and tradeoffs

T-count 66,024, T-depth 53,612, no ancillas, verified error 8.59e-4. Against `submissions/baseline-h4-chain-8q-multirate/` (66,864 and 55,946), that is 1.3% fewer T gates and 4.2% less T-depth, both under the 5% significance bar.

The gain comes from placing terms by size. The baseline applies every term above its small-term cut at the full rate. Here a medium class sits at the centre of each step, which lowers the Trotter error enough to save some rotations. A second search, re-ranked with the fitted error constant, found the same best circuit, so this family of structures appears to be exhausted near this point. Larger gains would need term ordering, or choosing among several synthesized words per rotation so that their errors cancel.
