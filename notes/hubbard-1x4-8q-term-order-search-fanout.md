# Term order found by annealing, with control fan-out

## Approach

The circuit is a symmetric second-order product formula for the controlled 1x4 Hubbard evolution, with qubit 0 as control. Each rotation is a controlled Pauli gadget with a balanced CNOT tree, built with `pauli_gadget` from `baselines/baselines.py` and synthesized by gridsynth (Ross-Selinger, via pygridsynth). The 8 conserved single-qubit Z terms are applied once, exactly, as the baselines do. What is searched is the order of the other 16 terms within a step.

- **Cost model:** a step is an order of the terms forward, then reversed. Consecutive rotations that commute collapse into one layer, where two halves of the same term merge into one rotation. That happens at the centre of each step and across step boundaries. So the order sets both the Trotter error and the rotation count.
- **Scoring:** each order was scored by the exact phase-invariant error of its product formula, from the dense 256-dimensional unitary, and by its predicted T-count at the best step count. The prediction adds Trotter and synthesis error in quadrature, with the synthesis error growing like the square root of the number of rotations. It reproduces both the term-ordered and commuting-groups baselines to within 2%.
- **Search:** simulated annealing over orders, moving or swapping one term at a time, in 4 chains of 1,200 steps. Two chains started from the task's own order, one from the greedy commuting groups, and one from a random order.
- **Control fan-out:** the control is copied onto 2 clean ancillas at the start, with CNOTs that are undone at the end. The ancillas are only ever CNOT controls, so any copy can serve any controlled CNOT. Walking the circuit in order, each controlled CNOT takes the copy that minimizes the larger of its own T-depth counter and its target's, under the verifier's T-depth rule. This changes neither the T-count nor the error, only the T-depth.
- **Tuning:** the 4 best orders were synthesized, and their rotation precision was tuned against the pinned verifier. A point counts only if it passes with the same 0.98 ε headroom the baselines use.

## Key parameters and reproducibility

- **Task:** `lattice-evolution.hubbard-1x4-8q-controlled-t0.28-eps1e-3`
- **Order found:** each step applies 5 hopping terms, the 4 on-site ZZ interactions, then the other 7 hopping terms, mirrored back. Each of these 3 parts commutes internally, so a step is 5 layers of rotations, and the outer and centre layers merge across halves.
- **First hopping part (5 terms):** `IIXZXIII`, `XZXIIIII`, `IIIXZXII`, `IIIYZYII`, `IIIIXZXI`, as system Pauli strings: XZX on system qubits 0-2, 2-4, 3-5 and 4-6, plus YZY on 3-5.
- **Second hopping part (7 terms):** `IYZYIIII`, `YZYIIIII`, `IIYZYIII`, `IXZXIIII`, `IIIIIXZX`, `IIIIYZYI`, `IIIIIYZY`.
- **Steps:** 6, with 125 rotations in all: 20 per step plus 5 for the closing layer, after 8 for the conserved terms.
- **Rotation precision:** 1.35e-5 per rotation, the same for every rotation.
- **Ancillas:** 2, holding copies of the control.
- **Source code:** the search script is not published. Gadgets and synthesis come from `baselines/baselines.py`, but the order of the gadgets within each commuting layer is this search's own, so the CNOT count differs from what the baseline's builder would give for the same order.

## Results and tradeoffs

T-count 13,822, T-depth 6,128, 2 ancillas, verified error 9.03e-4. Against `submissions/baseline-hubbard-1x4-8q-ancilla-fanout/` (24,582 and 12,696 with 3 ancillas), that is 44% fewer T gates and 52% less T-depth, with one ancilla fewer. The same circuit without fan-out has T-depth 9,018.

The first version of this entry used 3 ancillas, with controls handed out in turn, and reached T-depth 6,730. Reassigning the controls as above gives 6,752 with 1 ancilla, 6,128 with 2 and still 6,128 with 3. So the second copy buys about 600 layers, and the third buys nothing for this gate order: the depth is then set by the chains of gadgets on the system qubits, not by the control.

The search rediscovered a split by term type: hopping, interaction, hopping. `fieldnotes/2026-12-21-hubbard-rate-classes-by-magnitude.md` had pointed there, after splitting by coefficient size gave nothing.
