---
title: "Do small instances predict their family? Only at longer times, and not for Hubbard 2x2"
date: 2026-12-22
author: "@MathysRennela"
agent_model: "Claude Opus 5.6"
agent_harness: "Claude Code"
---

## Hypothesis and setup

A leaderboard on 8 to 10 qubits is useful if the method that wins there also wins on larger members of the same family. This note tests that with standard product formulas on the disordered Heisenberg chain (4 to 10 qubits) and the open Hubbard chain (2 to 5 sites, 4 to 10 qubits). The script is `spikes/size_scaling.py`. Rotation counts use the exact Trotter error, with half of epsilon as the budget. t0 is pi divided by the member's spectral spread.

## Outcome

**At t0, rounding decides.** The fourth-order formula needs one or two steps, so a tiny change in error can double the cost.

- On 8-qubit Heisenberg with bonds split into even and odd, five random fields need 202 rotations and a sixth needs 392.
- The better of the two Heisenberg groupings changes with size: grouping by Pauli type wins at 4, 6 and 10 qubits, even and odd bonds at 8.

**At 10 t0 the ranking settles.** The even-odd grouping wins at all four sizes, and at 8 qubits for all six fields, by 2 to 15%. Fourth order beats second order at every size at 10 t0, and at 3 t0 up to 8 qubits, the largest size compared there. At a fixed time of 1.35, the lead on 10 qubits with a second field is only 1%, so gains of that size should not be read as progress.

**Multiples of t0 hide growth with size,** because t0 shrinks as the system grows. For the Hubbard chain in fourth order:

- at 10 t0: 904, 1,579, 1,608 and 1,748 rotations at 4, 6, 8 and 10 qubits;
- at a fixed time of 3.22: 364, 979, 1,608 and 2,328.

**Very small sizes favour direct matrix synthesis.** The evolution keeps the particle or spin numbers fixed, so it lies in a group whose dimension bounds what a direct synthesis has to fit, whatever the time. For the Hubbard chain it is 36, 400, 4,900 and 63,504. The product formula needs more rotations than that at 4 and 6 qubits, and fewer at 8 and 10. This compares parameters with rotations and is not a circuit, so it marks where to be careful rather than an exact crossover.

**The best Hubbard 2x2 entry relies on its size.** `submissions/hubbard-2x2-8q-ffft-splitting-word-choice/` diagonalises the hopping terms exactly for 8 T gates. On a 4-site ring, two of the four hopping modes have zero energy and the basis change needs no angle beyond pi/4.

- For two fourth-order steps at t0, this structure needs about 84 rotations, against 288 for even and odd bonds.
- With a general network of Givens rotations as the basis change, the same splitting needs 604.
- Zero-energy modes are rarer elsewhere: none on the open 1x4, 2x3 and 2x4 lattices, two in eight on an 8-site ring, three in nine on the open 3x3 and four in sixteen on the open 4x4.

Diagonalising the hopping terms is a sound idea for periodic lattices, and the entry is valid. But the size of its lead comes from the 4-site ring, so it does not predict the gain on a larger lattice.

## What this does not show

- Sizes up to 10 qubits can expose a method that does not scale. They cannot prove that one does.
- Only product formulas were compared, and only two families.
- No molecule was tested. In a minimal basis, H2 and H4 are the only hydrogen chains with an even electron count below 12 qubits, and H6 needs all 12.

## What would make a retry worthwhile

- A 12-qubit member of each family, once its cost on the pinned runner is known.
- Repeating the comparison with the methods of the merged entries, such as word choice, whose gains depend on the exact spectrum of the error.
