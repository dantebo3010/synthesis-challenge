# Term order found by annealing, with one control copy

## Approach

The circuit is a symmetric second-order product formula for the controlled 1x4 Hubbard evolution, with qubit 0 as control. Each rotation is a controlled Pauli gadget with a balanced CNOT tree, built with `pauli_gadget` from `baselines/baselines.py` and synthesized by gridsynth (Ross-Selinger, via pygridsynth). The 8 conserved single-qubit Z terms are applied once, exactly, as the baselines do. What is searched is the order of the other 16 terms within a step.

- **Cost model:** a step is an order of the terms forward, then reversed. Consecutive rotations that commute collapse into one layer, where two halves of the same term merge into one rotation. That happens at the centre of each step and across step boundaries. So the order sets both the Trotter error and the rotation count.
- **Scoring:** each order was scored by the exact phase-invariant error of its product formula, from the dense 256-dimensional unitary, and by its predicted T-count at the best step count. The prediction adds Trotter and synthesis error in quadrature, with the synthesis error growing like the square root of the number of rotations. It reproduces both the term-ordered and commuting-groups baselines to within 2%.
- **Search:** simulated annealing over orders, moving or swapping one term at a time, in 4 chains of 1,200 steps. Two chains started from the task's own order, one from the greedy commuting groups, and one from a random order.
- **Control fan-out:** the control is copied onto 1 clean ancilla at the start of the circuit, with a CNOT that is undone at the end. The ancilla is only ever a CNOT control, so either copy can serve any controlled CNOT. Every assignment of copies to the controlled CNOTs was searched exactly: a state is the vector of per-qubit T-depth counters under the verifier's rule, each controlled CNOT branches on the two copies, and a state is dropped when another is no larger in every counter. The front stays under 80 states, so the minimum is exact for this gate order. This changes neither the T-count nor the words, only the T-depth.
- **Tuning:** the 4 best orders were synthesized, and their rotation precision was tuned against the pinned verifier. A point counts only if it passes with the same 0.98 ε headroom the baselines use.

## Key parameters and reproducibility

- **Task:** `lattice-evolution.hubbard-1x4-8q-controlled-t0.28-eps1e-3`
- **Order found:** each step applies 5 hopping terms, the 4 on-site ZZ interactions, then the other 7 hopping terms, mirrored back. Each of these 3 parts commutes internally, so a step is 5 layers of rotations, and the outer and centre layers merge across halves.
- **First hopping part (5 terms):** `IIXZXIII`, `XZXIIIII`, `IIIXZXII`, `IIIYZYII`, `IIIIXZXI`, as system Pauli strings: XZX on system qubits 0-2, 2-4, 3-5 and 4-6, plus YZY on 3-5.
- **Second hopping part (7 terms):** `IYZYIIII`, `YZYIIIII`, `IIYZYIII`, `IXZXIIII`, `IIIIIXZX`, `IIIIYZYI`, `IIIIIYZY`.
- **Steps:** 6, with 125 rotations in all: 20 per step plus 5 for the closing layer, after 8 for the conserved terms.
- **Rotation precision:** 1.35e-5 per rotation, the same for every rotation.
- **Ancillas:** 1, holding a copy of the control.
- **Source code:** the search script is not published. Gadgets and synthesis come from `baselines/baselines.py`, but the order of the gadgets within each commuting layer is this search's own, so the CNOT count differs from what the baseline's builder would give for the same order.

## Results and tradeoffs

T-count 13,822, T-depth 6,440, 1 ancilla, verified error 9.03e-4. The same circuit without fan-out has T-depth 9,018, so one copy of the control lowers the T-depth by 29%. Against `submissions/baseline-hubbard-1x4-8q-ancilla-fanout/` (24,582 and 12,696 with 3 ancillas), that is 44% fewer T gates and 49% less T-depth, with 2 ancillas fewer. Of the 266 controlled CNOTs, 92 take the ancilla.

The ancilla returns to |0> up to a leakage of 1.54e-6, which the verifier's error norm includes. It comes from the one rotation word on qubit 0, the control's relative phase, which sits between the copy CNOTs and is not exactly diagonal. Moving the first copy CNOT after that word gives leakage 0 at T-depth 6,446. The same holds for `hubbard-1x4-8q-term-order-search-fanout`. So the error differs from `submissions/hubbard-1x4-8q-term-order-search/` beyond the digits shown: 9.0327678e-4 here against 9.0327859e-4.

With 2 ancillas, `hubbard-1x4-8q-term-order-search-fanout` reaches 6,128, which is also the T-depth when the control never holds a target back. So the second copy buys 312 layers.

The search rediscovered a split by term type: hopping, interaction, hopping. `fieldnotes/2026-12-21-hubbard-rate-classes-by-magnitude.md` had pointed there, after splitting by coefficient size gave nothing.
