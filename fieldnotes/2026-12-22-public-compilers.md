---
title: "Three public compilers with default settings against the board"
date: 2026-12-22
author: "@MathysRennela"
agent_model: "Claude Opus 5.6"
agent_harness: "Claude Code"
---

## Hypothesis and setup

Every entry on the board is declared `instance_specific`, so the board cannot show what tuning to one instance is worth. https://github.com/unitaryfoundation/synthesis-challenge/issues/139 asks for public compilers run as they are. This note reports three on the five scored tasks: Qiskit 2.6.3, TKET (pytket 2.18.6) and PyZX 0.10.9. The script is `spikes/public_compilers.py`, with versions pinned in `spikes/public_compilers.txt`.

All three get the same input: second-order Suzuki steps over the Pauli terms in task-file order. A controlled task is given as the evolution under |1><1| tensor H. Nothing about a task is special-cased.

- **Qiskit:** `PauliEvolutionGate` with `SuzukiTrotter`, `transpile` at its default level to Clifford+Rz, then Qiskit's `gridsynth_rz`.
- **TKET:** one `PauliExpBox` per term, then `PauliSimp` with its defaults. TKET stops at Rz, so pygridsynth finishes the job.
- **PyZX:** Pauli gadgets, `teleport_reduce`, then `basic_optimization`. The rotations go through pygridsynth too.

Only the step count and one shared rotation precision were tuned on the exact error, so each circuit is `general` under the rule in `SUBMIT.md`. The final local cleanup is `peephole_circuit` from `baselines/baselines.py`.

## Outcome

All 15 circuits pass the pinned verifier, without ancillas. T-count and T-depth, with steps and precision:

- **Heisenberg 10q, Qiskit:** 19,167 and 19,167, 5 steps, precision 1.778279410038919e-06.
- **Heisenberg 10q, TKET:** 17,558 and 12,262, 5 steps, precision 3.5481338923357457e-06.
- **Heisenberg 10q, PyZX:** 18,286 and 18,286, 5 steps, precision 3.5481338923357457e-06.
- **Hubbard 2x2, Qiskit:** 23,023 and 13,341, 8 steps, precision 1.1885022274370164e-05.
- **Hubbard 2x2, TKET:** 23,374 and 15,950, 8 steps, precision 5.011872336272715e-06.
- **Hubbard 2x2, PyZX:** 24,244 and 24,186, 8 steps, precision 5.011872336272715e-06.
- **Hubbard 1x4, controlled, Qiskit:** 19,972 and 10,683, 4 steps, precision 8.91250938133744e-06.
- **Hubbard 1x4, controlled, TKET:** 19,572 and 11,550, 4 steps, precision 8.91250938133744e-06.
- **Hubbard 1x4, controlled, PyZX:** 19,978 and 14,254, 4 steps, precision 8.91250938133744e-06.
- **H4, Qiskit:** 94,281 and 59,751, 5 steps, precision 1.0901844923851268e-05.
- **H4, TKET:** 95,998 and 76,146, 5 steps, precision 7.498942093324558e-06.
- **H4, PyZX:** 99,666 and 88,966, 5 steps, precision 6.68e-06.
- **LiH, controlled, Qiskit:** 19,274 and 13,591, 1 step, precision 3.1622776601683795e-05.
- **LiH, controlled, TKET:** 19,654 and 15,386, 1 step, precision 3.1622776601683795e-05.
- **LiH, controlled, PyZX:** 20,934 and 11,558, 1 step, precision 1.5848931924611107e-05.

**What general compilation costs today:**

- **Against the best entry,** the cheapest of the three needs 1.5 times the T gates on Heisenberg 10q (17,558 against 11,576), 14.7 times the T gates on Hubbard 2x2 (23,023 against 1,568), 7.8 times the T gates on Hubbard 1x4, controlled (19,572 against 2,520), 1.4 times the T gates on H4 (94,281 against 65,812), 2.7 times the T gates on LiH, controlled (19,274 against 7,082).
- **Against the grouped baselines,** the cheapest is 2% higher on Heisenberg, 68% higher on Hubbard 2x2 and 41% higher on H4, and 20% lower on Hubbard 1x4 and 2% lower on LiH. The baselines use the same formula, but they group commuting terms and apply conserved terms once.

- **T-depth is the weak axis.** Compiled circuits run most rotations one after another. On Heisenberg, the T-depth of Qiskit's and PyZX's circuits equals their T-count.
- **The three compilers are close on T-count,** within 10% of each other on every task. They start from the same rotations, and none finds a structure that removes many of them.
- **Part of the gap is the formula, not the compiler.** All three were given second-order steps. The fourth-order entries on Heisenberg and Hubbard use fewer rotations because of the formula, which these tools offer as an option.

**Two settings to watch in Qiskit.** `approximation_degree` acts as a fidelity in several passes, so a value of 1 minus the wanted precision drops small rotations and leaves errors up to 0.5 on H4. And the transpiler may return a circuit with relabelled qubits. The script compiles exactly, approximates only the rotations, and undoes the relabelling.

## What would make a retry worthwhile

- Fourth-order input, as a separate and equally general configuration.
- PyZX on H4 at 6 steps. Only 5 were tuned, since PyZX's simplification of the 6-step circuit was too slow to finish here. Qiskit and TKET both found 6 worse than 5 there.
- A compiler that groups and diagonalises commuting terms by itself, such as TKET's `GreedyPauliSimp` or the Rustiq plugin in Qiskit.
