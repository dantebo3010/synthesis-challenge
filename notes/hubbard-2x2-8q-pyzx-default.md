# PyZX 0.10.9 with default settings

## Approach

A public compiler run as it is, to show what general compilation costs next to circuits tuned to this task. It is not meant to compete, and existing entries need fewer T gates.

- **Input:** a second-order Suzuki formula over the Pauli terms in task-file order, with nothing special-cased for this task.
- **Compiler:** PyZX 0.10.9: one phase gadget per term, then `teleport_reduce` and `basic_optimization` with their default settings. PyZX stops at Rz rotations, which go through gridsynth (`pygridsynth 2.0.0`, with the `GridSynth` wrapper in `baselines/baselines.py`).
- **Cleanup:** `peephole_circuit` from `baselines/baselines.py`.

## Key parameters and reproducibility

- **Task:** `lattice-evolution.hubbard-2x2-8q-uncontrolled-t0.26-eps1e-3`
- **Tuned on the exact error:** the number of steps (8) and one shared rotation precision (5.011872336272715e-06). Nothing else was, so the entry is `general`.
- **Source code:** `spikes/public_compilers.py`, with versions pinned in `spikes/public_compilers.txt`. Rebuild with `spikes/public_compilers.py pyzx lattice-evolution.hubbard-2x2-8q-uncontrolled-t0.26-eps1e-3 --steps 8 --precision 5.011872336272715e-06`.

## Results and tradeoffs

Verified: T-count 24,244, T-depth 24,186, 0 ancillas, error 7.858e-04. `fieldnotes/2026-12-22-public-compilers.md` compares three compilers on all five scored tasks.
