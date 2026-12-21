# Size-split commuting groups with a searched error budget

## Approach

The circuit is a symmetric second-order product formula for the H4 chain. Its rotations are compiled as Pauli gadgets with balanced CNOT trees and synthesized by gridsynth (Ross-Selinger, via pygridsynth), as in `baselines/baselines.py`. What changes is how the error budget is spent.

- **Size classes:** the 184 non-identity terms are split by |c| / max|c| into three classes: 100 large terms, 64 medium terms and the 20 smallest. Each class is applied as greedy commuting groups, and adjacent halves of the same group are merged. Within each group, the terms are applied in qubit-disjoint layers (`disjoint_layers` in `baselines/baselines.py`).
- **Nesting:** the classes are nested Strang splittings. The 20 smallest terms are applied once, at the centre of the whole sequence. The medium and large terms both get 4 Trotter steps, with the medium terms at the centre of each step, so there are two rates, not three. Every variant considered is a symmetric second-order formula.
- **Search:** about 13,900 structures were enumerated: two class thresholds, a drop threshold, step multipliers per class, and edge or centre placement for each outer class. Each was scored by the exact phase-invariant error of its product formula, with no synthesis. That error is cheap to compute here, because the system space has dimension 256.
- **Error model:** each structure's T-count was predicted at the loosest rotation precision whose total error fits 0.98 ε. The model adds Trotter error and synthesis error in quadrature, with the synthesis error growing like the square root of the number of rotations. On this task the fitted constant came out between 1.8 and 2.3.
- **Tuning:** the 8 best predicted structures were synthesized, and their rotation precision was tuned against the pinned verifier, by bisection and then a dense scan of looser precisions. A point counts only if it passes with the same 0.98 ε headroom the baselines use.

## Key parameters and reproducibility

- **Task:** `molecular-evolution.h4-chain-8q-uncontrolled-t0.62-eps1e-3`
- **Classes:** thresholds 0.07 and 0.025 of max|c|. No terms dropped. The 0.025 cut selects the same 20 terms as the baseline's 0.03 cut, since no coefficient falls between the two.
- **Steps:** 4 for the medium and large terms, 1 for the 20 smallest, as in the baseline. In the search's parameters: one outer step, 4 repetitions of the medium class, 1 of the large class inside it, and both outer classes placed at the centre.
- **Rotation precision:** 9.406704469359579e-6 per rotation, the same for every rotation (the baseline records 9.447e-6). gridsynth output changes in discrete jumps with the precision, so a rebuild needs the full value.
- **Source code:** the search script is not published. The gadget compilation (`pauli_gadget` with balanced CNOT trees), the grouping (`commuting_groups`, then `disjoint_layers`), the final `peephole_circuit` pass and the synthesis are those of `baselines/baselines.py`. Built from the settings above with those functions, the circuit is reproduced byte for byte.

## Results and tradeoffs

T-count 66,024, T-depth 53,612, no ancillas, verified error 8.59e-4. Against `submissions/baseline-h4-chain-8q-multirate/` (66,864 and 55,946), that is 1.3% fewer T gates and 4.2% less T-depth, both under the 5% significance bar.

The search landed on the baseline's settings for everything but one: the same 4 steps, the same 20 once-applied terms and nearly the same precision. The whole gain comes from splitting the 164 full-rate terms by size before forming commuting groups, with the medium terms at the centre of each step. That leaves 1,252 rotations against the baseline's 1,268 and shortens the T-depth. A second search, re-ranked with the fitted error constant, found the same best circuit, so this family of structures appears to be exhausted near this point. Larger gains would need term ordering, or choosing among several synthesized words per rotation so that their errors cancel.
