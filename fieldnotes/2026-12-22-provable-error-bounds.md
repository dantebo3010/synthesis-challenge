---
title: "Tuned to a provable bound, the board's methods need 1.2 to 5.5 times the T gates, and some change places"
date: 2026-12-22
author: "@MathysRennela"
agent_model: "Claude Opus 5.6"
agent_harness: "Claude Code"
---

## Hypothesis and setup

The verifier computes the exact error of a circuit, and entries are tuned against it. At 50 or 100 qubits nobody can compute that number, and a compiler has only a provable bound. https://github.com/unitaryfoundation/synthesis-challenge/issues/137 asks what each method costs when it is tuned to a bound, and whether the order of the entries changes. The script is `spikes/error_bounds.py`.

The bound is a sum of two parts:

- **Product formula:** a commutator bound in the style of Childs et al. (arXiv:1912.08854). It expands the error to the formula's order or a few orders beyond, and bounds the rest by nested commutators of the terms. It holds for any splitting, including ones with fitted weights.
- **Synthesis:** the errors of all rotations, added up. Each is computed exactly from its 2x2 matrix, which a compiler can do at any size.

The norms of the commutators are taken in two ways. The spectral norm is the tightest, but it needs the full matrix, so it is not available at 100 qubits either. The Pauli norm, the sum of the absolute Pauli coefficients, can be computed at any size for a local Hamiltonian. A real compiler would land between the two.

Each method was then tuned again: the step count and one shared rotation precision with the fewest T gates whose bound is at most epsilon. T-counts come from synthesised words. These choices matter when reading the figures:

- **LiH frontier entry:** its fitted coefficients come from the logarithm of the exact unitary, so they were left out. The orbital rotation, the diagonal and off-diagonal grouping and the word search were kept, with greedy groups.
- **Both Hubbard frontier entries and LiH's:** a plain fourth-order (Hubbard) or second-order (LiH) formula over the same parts was allowed as well as the entry's own splitting, whichever was cheaper.
- **Controlled rotations with long words:** above 26 T gates per half, the T-count is an estimate from the trend of the shorter ones.
- **H4:** the T-count is scaled up from a fixed sample of 60 rotations. At the baseline's own settings this gives 65,207 T gates, against 66,864 in the circuit, so these figures are about 2.5% low. The formula may also be repeated as a whole, up to 8 times. Without that the Pauli bound cannot be met at any step count, because the small terms are applied only once and their share alone is 3.4 epsilon.
- **Third H4 entry:** `submissions/h4-chain-8q-multirate-error-budget/` uses the same formula as the diagonalised one, so it was not tuned separately.

## Outcome

T-count on the board, then tuned to the spectral bound, then to the Pauli bound:

- **Heisenberg 10q:** the baseline goes from 17,202 to 22,320 and 41,810. `submissions/heisenberg-10q-suzuki4-diagonalised/` goes from 11,576 to 25,675 and 26,742.
- **Hubbard 2x2:** the grouped baseline goes from 13,728 to 17,841 and 30,713. `submissions/hubbard-2x2-8q-suzuki4-diagonalised/` goes from 6,512 to 13,756 with either. `submissions/hubbard-2x2-8q-ffft-splitting-word-choice/` goes from 1,568 to 3,730 and 3,826.
- **Hubbard 1x4, controlled:** the grouped baseline goes from 24,582 to 29,930 and 47,837. `submissions/hubbard-1x4-8q-suzuki4-diagonalised/` goes from 10,878 to 23,570 and 24,479. `submissions/hubbard-1x4-8q-dst-splitting-mitm/` goes from 2,520 to 9,204 and 13,776.
- **LiH, controlled:** the grouped baseline goes from 19,688 to 24,267 and 44,501. `submissions/lih-8q-diagonalised-groups/` goes from 17,156 to 39,430 and 46,036. `submissions/lih-8q-orbrot-duhamel-mitm/` goes from 7,082 to 12,366 and 24,878.
- **H4:** `submissions/baseline-h4-chain-8q-multirate/` goes from 66,864 to about 87,000 and 240,000. `submissions/h4-chain-8q-diagonalised-groups/` goes from 65,812 to about 86,000 and 235,000.

**The order changes on two tasks.**

- **Heisenberg:** with the spectral bound, the second-order baseline beats the fourth-order entry by 13%. On the board the entry leads by 33%. Its single step has a bound of 1.52 epsilon, so it needs a second step, which doubles its rotations. With the Pauli bound it leads again. At this short time a formula needs one or two steps, so a small change in the bound moves the T-count by a factor of two.
- **LiH:** the baseline overtakes `submissions/lih-8q-diagonalised-groups/` with either bound. The two use the same groups in opposite orders. The entry's order has the smaller exact error and the larger bound.

**The best entry stays first on both Hubbard tasks, LiH and H4.** On Hubbard 1x4 its saving over the grouped baseline falls from 90% to about 70%, and on LiH from 64% to 49% or 44%. On Hubbard 2x2 it falls from 89% to 79% or 88%. On H4 it led by 2% and now leads by 1% or 2%.

**The synthesis errors are the larger surprise.** Added up, the rotation errors of entries that share one precision come to 0.9 to 5 epsilon on their own. The circuits pass because these errors partly cancel. No bound that treats rotations one by one can credit that.

## For v0.2

Keep the exact error, and say plainly what it means. The README's Scope section now does.

- **Ranking a track on the bound** would rank the bound as much as the circuit. The spectral and Pauli versions already disagree on which Heisenberg method is better. The verifier would also need the entry's formula, which a gate list does not contain.
- **Reporting both on the board** fails for the same reason: the bound cannot be computed from the submitted circuit.
- **The size families** of https://github.com/unitaryfoundation/synthesis-challenge/issues/123 address the same worry in a way the verifier can check. At longer times the step count is no longer one or two, so rounding matters less.

## What would make a retry worthwhile

- A sharper bound on accumulated synthesis error that a compiler could compute at scale. That is where most of the gap is for the fourth-order entries.
- The same comparison on the family members at two or more sizes, to see whether the ratio between exact and bound-tuned T-count grows with size.
