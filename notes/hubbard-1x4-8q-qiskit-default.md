# Qiskit 2.6.3 with default settings

## Approach

A public compiler run as it is, to show what general compilation costs next to circuits tuned to this task. It is not meant to compete, and existing entries need fewer T gates.

- **Input:** a second-order Suzuki formula over the Pauli terms in task-file order, with nothing special-cased for this task. The controlled evolution is given as the evolution under |1><1| tensor H.
- **Compiler:** Qiskit 2.6.3: `PauliEvolutionGate` with `SuzukiTrotter` (order 2), `transpile` to Clifford+Rz at its default optimization level, then Qiskit's own `gridsynth_rz` for every rotation. The transpiler may relabel qubits, and the script undoes that.
- **Cleanup:** `peephole_circuit` from `baselines/baselines.py`.

## Key parameters and reproducibility

- **Task:** `lattice-evolution.hubbard-1x4-8q-controlled-t0.28-eps1e-3`
- **Tuned on the exact error:** the number of steps (4) and one shared rotation precision (8.91250938133744e-06). Nothing else was, so the entry is `general`.
- **Source code:** `spikes/public_compilers.py`, with versions pinned in `spikes/public_compilers.txt`. Rebuild with `spikes/public_compilers.py qiskit lattice-evolution.hubbard-1x4-8q-controlled-t0.28-eps1e-3 --steps 4 --precision 8.91250938133744e-06`.

## Results and tradeoffs

Verified: T-count 19,972, T-depth 10,683, 0 ancillas, error 9.172e-04. `fieldnotes/2026-12-22-public-compilers.md` compares three compilers on all five scored tasks.
