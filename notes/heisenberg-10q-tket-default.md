# TKET (pytket 2.18.6) with default settings

## Approach

A public compiler run as it is, to show what general compilation costs next to circuits tuned to this task. It is not meant to compete, and existing entries need fewer T gates.

- **Input:** a second-order Suzuki formula over the Pauli terms in task-file order, with nothing special-cased for this task.
- **Compiler:** TKET (pytket 2.18.6): one `PauliExpBox` per term, then the `PauliSimp` pass with its default settings. TKET stops at Rz rotations, which go through gridsynth (`pygridsynth 2.0.0`, with the `GridSynth` wrapper in `baselines/baselines.py`).
- **Cleanup:** `peephole_circuit` from `baselines/baselines.py`.

## Key parameters and reproducibility

- **Task:** `lattice-evolution.heisenberg-10q-uncontrolled-t0.11-eps1e-3`
- **Tuned on the exact error:** the number of steps (5) and one shared rotation precision (3.5481338923357457e-06). Nothing else was, so the entry is `general`.
- **Source code:** `spikes/public_compilers.py`, with versions pinned in `spikes/public_compilers.txt`. Rebuild with `spikes/public_compilers.py tket lattice-evolution.heisenberg-10q-uncontrolled-t0.11-eps1e-3 --steps 5 --precision 3.5481338923357457e-06`.

## Results and tradeoffs

Verified: T-count 17,558, T-depth 12,262, 0 ancillas, error 9.215e-04. `fieldnotes/2026-12-22-public-compilers.md` compares three compilers on all five scored tasks.
