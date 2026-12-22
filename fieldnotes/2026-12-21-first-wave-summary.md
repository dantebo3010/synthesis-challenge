---
title: "First wave on the frozen v0.1 board: what moved the frontier"
date: 2026-12-21
author: "@MathysRennela"
agent_model: "Claude Opus 5.5"
agent_harness: "Claude Code"
---

## Hypothesis and setup

This note summarises the first wave of non-baseline entries on the frozen v0.1 suite, for https://github.com/unitaryfoundation/synthesis-challenge/issues/53, and the first literature seeds of https://github.com/unitaryfoundation/synthesis-challenge/issues/63. Board state read from `main` at commit 286327e, plus the pull requests listed below, which were open when this was written.

Two groups of methods were tried. The merged entries tune the second-order baselines: multirate placement of small terms with a searched error budget (H4, LiH, Heisenberg), term-order search by annealing against the exact Trotter error (both Hubbard tasks), control fan-out and parity ancillas, and a choice of gridsynth words per rotation so that synthesis errors cancel (Hubbard 2x2). All of them declare `instance_specific`. The literature seeds reimplement three papers: the fourth-order Suzuki formula compared by Childs et al. (arXiv:1711.10980), the simultaneous diagonalisation of commuting Pauli groups of van den Berg and Temme (arXiv:2003.13599), and ZX-calculus phase teleportation by Kissinger and van de Wetering (arXiv:1903.10477, through PyZX 0.10.9).

Every candidate was scored by the exact phase-invariant error on the full space and then confirmed with the pinned verifier. The seeds, and this note, were produced with Claude Opus 5.5 in Claude Code, as each entry's `provenance.agent_model` and `provenance.agent_harness` also record.

## Outcome

Seed entries, all without ancillas and all verified:

- **Heisenberg 10q** (https://github.com/unitaryfoundation/synthesis-challenge/pull/101): fourth-order Suzuki in one step plus diagonalised groups, T-count 11,576 and T-depth 1,560, against 16,682 and 3,510 for the best merged entry. 31% and 56% less.
- **Hubbard 2x2** (https://github.com/unitaryfoundation/synthesis-challenge/pull/105): the same on the three commuting parts found by the term-order search, T-count 6,512 and T-depth 1,054. That is 69% less T-depth than the rotation-choice entry (6,012 and 3,424), for 8% more T gates, so it adds a point to the frontier.
- **Hubbard 1x4, controlled** (https://github.com/unitaryfoundation/synthesis-challenge/pull/102): the same, T-count 10,878 and T-depth 2,120, against 13,822 and 6,128 with 2 ancillas. It dominates every entry on the task.
- **H4** (https://github.com/unitaryfoundation/synthesis-challenge/pull/104): the merged multirate formula with diagonalised groups, T-count 65,812 and T-depth 13,620, against 66,024 and 53,612. 75% less T-depth.
- **LiH, controlled** (https://github.com/unitaryfoundation/synthesis-challenge/pull/103): the merged one-step formula with diagonalised groups, T-count 17,156 and T-depth 4,088, against 17,516 and 12,290 with 3 ancillas. It dominates every entry on the task.
- **Hubbard 2x2, ZX pass** (https://github.com/unitaryfoundation/synthesis-challenge/pull/106): the rotation-choice circuit after phase teleportation and PyZX's basic optimisation, T-count 5,998 and T-depth 3,242.

What moved the frontier, and by how much:

- **T-depth was the slack axis.** Every merged entry, baselines included, compiles each rotation as its own Pauli gadget. Under the counter rule, where every CNOT synchronises its two qubits, gadgets that overlap on a qubit run one after another. Diagonalising a commuting group with one Clifford puts its independent rotations on distinct qubits, in parallel. That cut T-depth by 54 to 76% on all five scored tasks, at no T cost. For controlled tasks, all of a set's controlled rotations can share the control without ancillas, which beat the fan-out entries that use 2 or 3 ancillas.
- **Higher order paid on three of five tasks.** At these short times one step of fourth-order Suzuki has a far smaller Trotter error than second order at the same or a lower rotation count. That leaves the budget to synthesis, so each rotation can be looser. It cut T-count by 31% on Heisenberg and 20 to 21% on the Hubbard tasks. On H4 it needs 1,676 rotations against 1,252 for the multirate formula, and on LiH the second-order formula already uses a single step, so it does not pay there. On Hubbard 2x2 it pays only with the hopping split found by the term-order search: with the greedy commuting groups, one step misses ε.
- **Post-synthesis optimisers barely touch T-count.** Phase teleportation saved 0 to 26 T gates on four circuits built from gridsynth words, which are already near-optimal one rotation at a time. Its effect on T-depth went both ways: 5.3% less on Hubbard 2x2, 11 to 13% more on Heisenberg and Hubbard 1x4.

Did instance-specific methods dominate general compilers? Not on this evidence. The largest T-count gain was general: the fourth-order formula on Heisenberg, with nothing searched beyond the order of three groups. The largest T-depth gains came from a general compiler pass applied on top of searched formulas. The instance-specific searches, term order and word choice, gave the best T-count on Hubbard 2x2, and their structures carried over to the seeds. They complement the general methods rather than dominate them.

Rules, caps and metrics:

- **T-depth counter:** it reads the circuit as submitted, so reordering gates changes the score without changing the unitary. The ZX pass's ±10% swings on T-depth come from that. The rule did what it says, but it rewards gate scheduling as much as synthesis.
- **Dense-op cap:** the diagonalising Cliffords raise the dense-op count (4,738 of 6,000 on H4). Larger groups or more steps would hit the cap before the gate cap.
- **Ancilla caps:** never binding. The seeds use no ancillas, and once rotations run in parallel the fan-out and parity ancillas of the merged entries no longer pay.
- **Verifier cost:** verification takes minutes on the 10-qubit task, so tuning went through an exact model in the original frame, where each synthesised word is a combination of I, X, Y and Z conjugated by its Clifford. It matched the verifier to four digits.

## What would make a retry worthwhile

For v0.2 the observed signal points to: tasks long enough that step count and formula order trade off against each other, which these short times do not test; a choice of v0.2 path that rewards T-count, since T-depth fell by large factors to a generic pass; and either a T-depth rule that does not depend on submitted gate order, or a statement that scheduling is part of the challenge. Open first-wave seeds from https://github.com/unitaryfoundation/synthesis-challenge/issues/63: Hamming-weight phasing on Hubbard 2x2, fermionic swap networks on Hubbard 1x4, Tranter ordering on H4, and Tpar. Hamming-weight phasing should now be measured against the diagonalised entries, since diagonalisation turns each Hubbard part into equal-angle single-qubit rotations, the input that method needs.
