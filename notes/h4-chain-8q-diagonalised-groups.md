# Multirate H4 formula with simultaneously diagonalised commuting groups

## Approach

This entry reimplements the simultaneous diagonalisation of Pauli clusters of van den Berg and Temme, [Circuit optimization of Hamiltonian simulation by simultaneous diagonalization of Pauli clusters](https://arxiv.org/abs/2003.13599) (arXiv:2003.13599). It applies the method to the product formula of `submissions/h4-chain-8q-multirate-error-budget/`.

- **Product formula:** the structure of that entry, rebuilt from its note. The 184 non-identity terms split by |c| / max|c| into 100 large terms (above 0.07), 64 medium terms and the 20 smallest (at most 0.025). Each class forms greedy commuting groups in task-file order (`commuting_groups` in `baselines/baselines.py`). The large and medium terms get 4 symmetric second-order steps, with the medium groups at the centre of each step. The 20 smallest terms are applied once, forward then back, at the centre of the whole sequence. Adjacent halves of the same group merge. That gives 1,252 rotations, the same count as that entry.
- **Diagonalisation:** the strings of each group are split greedily into sets that are independent over GF(2), at most 8 to a set on 8 qubits. For each set, one Clifford C maps Z on qubit k to the k-th string, so the set's rotations act on distinct qubits, all in parallel. Between two consecutive sets, the Clifford `C_b† C_a` is synthesised once from its tableau. The 1,252 rotations fall into 252 sets.
- **Synthesis:** each Rz goes through gridsynth (Ross-Selinger, via pygridsynth 2.0.0) through the `GridSynth` wrapper of `baselines/baselines.py`, at one precision for every rotation. The final `peephole_circuit` pass of that file is applied.
- **Tuning:** the precision was tuned by bisection and then a scan of looser values. Each candidate was scored with an exact simulation in the original frame, and the chosen point was confirmed with the pinned verifier.

What differs from the paper: the paper targets CNOT count and depth. Here the gain is T-depth, because the board's counter synchronises the two qubits of every CNOT, and the molecular terms overlap on almost every qubit, so their Pauli gadgets run one after another. The tableau is synthesised by Gaussian elimination, not with the paper's own Clifford synthesis. The added Cliffords bring the dense-op count to 4,738, under the task's cap of 6,000.

## Key parameters and reproducibility

- **Task:** `molecular-evolution.h4-chain-8q-uncontrolled-t0.62-eps1e-3`
- **Classes and steps:** thresholds 0.07 and 0.025 of max|c|. 4 steps for the large and medium terms, 1 for the 20 smallest.
- **Rotation precision:** 1.0285064775906258e-5 per rotation, the same for every rotation. gridsynth output changes in discrete jumps with the precision, so a rebuild needs the full value.
- **Clifford synthesis:** stim 1.16.0, `Tableau.from_stabilizers(..., allow_underconstrained=True)`, then `to_circuit("elimination")`, which emits only H, S and CNOT.
- **Source code:** the builder script is not published. Rebuilding needs the structure above, stim for the Cliffords, and `commuting_groups`, `GridSynth` and `peephole_circuit` from `baselines/baselines.py`.

## Results and tradeoffs

T-count 65,812, T-depth 13,620, no ancillas, verified error 9.52e-4. Against `submissions/h4-chain-8q-multirate-error-budget/` (66,024 and 53,612), the same product formula as Pauli gadgets, that is 0.3% fewer T gates and 75% less T-depth. Against `submissions/baseline-h4-chain-8q-multirate/` (66,864 and 55,946), it is 1.6% fewer T gates and 76% less T-depth.

The T-depth falls by about the average set size: 1,252 rotations in 252 sets is about 5 rotations per layer. The T-count barely moves, because the rotations are the same. Its precision ended up slightly looser than that entry's 9.41e-6. Lower T-counts would need fewer rotations, for example by term ordering within the multirate structure, or a choice of words per rotation whose synthesis errors cancel.
