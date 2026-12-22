# Qiskit 2.6.3 with default settings

## Approach

A public compiler run as it is, to show what general compilation costs next to circuits tuned to this task. It is not meant to compete, and existing entries need fewer T gates.

- **Input:** a second-order Suzuki formula over the Pauli terms in task-file order, with nothing special-cased for this task.
- **Compiler:** Qiskit 2.6.3: `PauliEvolutionGate` with `SuzukiTrotter` (order 2), `transpile` to Clifford+Rz at its default optimization level, then Qiskit's own `gridsynth_rz` for every rotation. The transpiler may relabel qubits, and the script undoes that.
- **Cleanup:** `peephole_circuit` from `baselines/baselines.py`.

## Key parameters and reproducibility

- **Task:** `lattice-evolution.hubbard-2x2-8q-uncontrolled-t0.26-eps1e-3`
- **Tuned on the exact error:** the number of steps (8) and one shared rotation precision (1.1885022274370164e-05). Nothing else was, so the entry is `general`.
- **Source code:** `spikes/public_compilers.py`, with versions pinned in `spikes/public_compilers.txt`. Rebuild with `spikes/public_compilers.py qiskit lattice-evolution.hubbard-2x2-8q-uncontrolled-t0.26-eps1e-3 --steps 8 --precision 1.1885022274370164e-05`.

## Results and tradeoffs

Verified: T-count 23,023, T-depth 13,341, 0 ancillas, error 9.581e-04. `fieldnotes/2026-12-22-public-compilers.md` compares three compilers on all five scored tasks.
