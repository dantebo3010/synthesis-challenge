---
title: "v0.2 candidate A: 3 t0 fits most of the Clifford+T board, 10 t0 needs Clifford+Rz, 100 t0 fits neither well"
date: 2026-12-22
author: "@MathysRennela"
agent_model: "Claude Opus 5.6"
agent_harness: "Claude Code"
---

## Hypothesis and setup

https://github.com/unitaryfoundation/synthesis-challenge/issues/54 proposed adding tasks at 10 and 100 times the v0.1 evolution time t0, with the same verifier and caps, so that step count and formula order trade off. This note checks whether such tasks fit, and adds 3 t0. The script is `spikes/rotation_track.py`.

For each scored task it finds the smallest step count whose exact Trotter error is at most 5e-4, half of epsilon, for the second-order and fourth-order Suzuki formulas over greedy commuting groups. Rotation counts are exact for those formulas. Clifford+T costs are estimates: 3 log2(1/delta) + 4 T gates per rotation and 2.7 gates per T gate. On Heisenberg at t0 the estimate is 13,853 T gates, against 11,576 for the merged fourth-order entry, so read it as good to tens of percent, not to a few percent.

## Outcome

Fourth order, the cheaper formula on every task at 10 t0 and beyond. "Cap" is the 400,000-gate cap:

- **Heisenberg 10q:** 10 steps and 2,565 rotations at 10 t0, about 0.97 of the cap. 38,265 rotations at 100 t0, about 16 times the cap.
- **Hubbard 2x2:** 15 steps and 2,112 rotations, about 0.79. 34,872 rotations, about 15 times.
- **Hubbard 1x4, controlled:** 14 steps and 3,384 rotations, about 1.3. 59,784 rotations, about 25 times.
- **LiH, controlled:** 3 steps and 5,112 rotations, about 2.0. 53,832 rotations, about 23 times.
- **H4:** 8 steps and 13,156 rotations, about 5.3. 177,156 rotations, about 78 times.

At 3 t0, with the cheaper formula, which is fourth order except for a tie on LiH:

- **Heisenberg 10q:** 780 rotations, about 0.28 of the cap.
- **Hubbard 2x2:** 572 rotations, about 0.20.
- **Hubbard 1x4, controlled:** 984 rotations, about 0.36.
- **LiH, controlled:** 1,752 rotations, about 0.65, the same for both orders.
- **H4:** 4,956 rotations, about 1.9.

What follows from this:

- **3 t0 fits the Clifford+T board on four of the five tasks,** all but H4. Step count and formula order already matter there: on Heisenberg second order needs 2.4 times as many rotations.

- **100 t0 does not fit a Clifford+T task.** Even the smallest overshoot is a factor of about 15. The cap also bounds verification time, so raising it that far is not an option.
- **10 t0 fits on two of the five tasks,** and only just. A better formula changes this: the entry `submissions/hubbard-2x2-8q-ffft-splitting-word-choice/` uses 1,568 T gates at t0, about a tenth of what this estimate gives for the greedy groups.
- **10 t0 does test formula order.** Second order needs 1.3 to 3.4 times as many rotations as fourth order there. At t0 the two are equal on H4, and second order is over four times cheaper on LiH.
- **Over Clifford+Rz, 10 t0 is cheap to check.** An Rz is diagonal, so the verifier's monomial tracker can carry it as a phase, and only the basis changes stay dense. Hubbard 2x2 at 10 t0 (2,112 rotations, 7,200 H gates, 10,208 two-qubit gates) was built and checked in 6.3 s by an untuned prototype on a laptop. Its error, 4.337e-4, equals the Trotter error, as it should with exact rotations.
- **Long times at 8 qubits invite matrix methods.** The molecular and Hubbard Hamiltonians conserve the number of spin-up and spin-down electrons, so their evolution lies in a group of dimension 70 x 70 = 4,900. A method that synthesises that matrix directly has a cost that does not grow with t. Fourth order needs 7 to 36 times as many rotations as that at 100 t0, and 2.7 times as many on H4 at 10 t0. The dimension is a parameter count, not a circuit, so this is a warning rather than a result.

**Verdict:** longer times belong on a Clifford+Rz track, and shorter ones on Clifford+T. 100 t0 is left out of both. Multiples of t0 are the wrong unit once system size varies too: `fieldnotes/2026-12-22-v02-size-scaling.md` shows that they hide growth with size. So the proposal is families over size at two fixed times, close to 3 and 10 times the t0 of the 8-qubit member. This replaces the recommendation in the issue, which was 10 t0 and 100 t0 on the existing board.

The eigenphases span half the circle at t0, so they wrap around it at these times. Such tasks stand for dynamics, or for repeated blocks, and not for a single phase-estimation block.

## Proposed contract for the track

- **Gates:** the Clifford gates of v0.1 plus RZ(q, theta) = diag(e^{-i theta/2}, e^{i theta/2}). T is written as an RZ.
- **Angles:** the shortest decimal that round-trips to the same IEEE-754 double, in (-pi, pi], so each circuit keeps exactly one text. An angle within 1e-12 of a multiple of pi/2 is refused, and must be written as a Clifford.
- **Ranking:** rotation count, rotation depth (the v0.1 counter, with RZ in place of T) and ancillas. Two-qubit count and depth are reported.
- **Error:** the v0.1 norm and epsilon. All of epsilon goes to the product formula, so the balance between Trotter and synthesis error is only tested on the Clifford+T board. The two boards complement each other.
- **Separate leaderboard:** entries are never ranked against Clifford+T circuits.
- **Family:** an entry gives one circuit per member, for every size and random field. See the size note above.
- **Baselines:** second-order and fourth-order Suzuki, with every grouping tried in the size note.

## What would make a retry worthwhile

- **Clifford+T at 10 t0, or H4 at 3 t0:** worth another look after calibrating a cap that depends on the circuit's width. The present dense-op caps assume the full ancilla allowance.
- **100 t0:** needs systems large enough that direct matrix synthesis is out of reach, which the dense check does not allow today.
