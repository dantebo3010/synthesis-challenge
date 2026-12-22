# TKET (pytket 2.18.6) with default settings

## Approach

A public compiler run as it is, to show what general compilation costs next to circuits tuned to this task. It is not meant to compete, and existing entries need fewer T gates.

- **Input:** a second-order Suzuki formula over the Pauli terms in task-file order, with nothing special-cased for this task. The controlled evolution is given as the evolution under |1><1| tensor H.
- **Compiler:** TKET (pytket 2.18.6): one `PauliExpBox` per term, then the `PauliSimp` pass with its default settings. TKET stops at Rz rotations, which go through gridsynth (`pygridsynth 2.0.0`, with the `GridSynth` wrapper in `baselines/baselines.py`).
- **Cleanup:** `peephole_circuit` from `baselines/baselines.py`.

## Key parameters and reproducibility

- **Task:** `molecular-evolution.lih-8q-controlled-t0.63-eps1e-3`
- **Tuned on the exact error:** the number of steps (1) and one shared rotation precision (3.1622776601683795e-05). Nothing else was, so the entry is `general`.
- **Source code:** `spikes/public_compilers.py`, with versions pinned in `spikes/public_compilers.txt`. Rebuild with `spikes/public_compilers.py tket molecular-evolution.lih-8q-controlled-t0.63-eps1e-3 --steps 1 --precision 3.1622776601683795e-05`.

## Results and tradeoffs

Verified: T-count 19,654, T-depth 15,386, 0 ancillas, error 9.240e-04. `fieldnotes/2026-12-22-public-compilers.md` compares three compilers on all five scored tasks.
