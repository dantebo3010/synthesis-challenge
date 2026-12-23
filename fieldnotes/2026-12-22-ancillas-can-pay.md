---
title: "Ancillas can pay on both Hubbard tasks, and a Heisenberg family shows a real trade-off with one"
date: 2026-12-22
author: "@MathysRennela"
agent_model: "Claude Opus 5.6"
agent_harness: "Claude Code"
---

## Hypothesis and setup

https://github.com/unitaryfoundation/synthesis-challenge/issues/138 asks whether any known method can use the allowed ancillas to cut T-count or T-depth by 5% on a scored task, and how to choose a v0.2 task where they matter. On the board, the frontier of every scored task is one circuit without ancillas.

The method tried is Hamming-weight phasing (Kivlichan et al., arXiv:1902.10673), proposed for these circuits in https://github.com/unitaryfoundation/synthesis-challenge/issues/112. Three rotations by one angle x become a rotation by x on the sum bit and one by 2x on the carry of a full adder. The adder has one logical AND (Gidney, arXiv:1709.06648), which costs 4 T gates and 4 more to undo without measurement. So 8 T gates replace a rotation of 30 to 50. Groups of three are the efficient size here: a fourth rotation would need two more ANDs and save nothing more, and seven at once only match the same rate.

`spikes/hamming_weight.py` reads the best merged Hubbard circuits, applies this to three of every four equal rotations, and chooses new words for the replaced layers by the error of the whole circuit, ancilla leakage included. The rest of each circuit is unchanged. Every figure below that is called verified comes from the pinned verifier.

## Outcome

**Corrected on 2026-12-23.** The first version of this note gave T-count 1,340 and T-depth 345 for Hubbard 2x2, and 2,420 and 589 for Hubbard 1x4. The script had skipped the last hopping layer of the 2x2 circuit. Its search had also given every layer its own ancilla, although the built circuit reuses them. The figures for the two Hubbard tasks below come from the script at https://github.com/unitaryfoundation/synthesis-challenge/commit/7b500ea21824dca91fcd4f877e01c7587522af0e, after 15 minutes of search. The other figures are unchanged.

- **Hubbard 2x2: ancillas cut T-count by 27%.** Verified: T-count 1,144, T-depth 313, 2 ancillas, error 9.73e-4. The best entry without them, `submissions/hubbard-2x2-8q-ffft-splitting-word-choice/`, has 1,568 and 314. T-depth does not rise, so this clears the 5% bar for a significant record. Two other seeds ended at 1,144 and 315, and at 1,168 and 309.
- **Hubbard 1x4, controlled: 7.8%.** Verified: T-count 2,324, T-depth 550, 1 ancilla, error 8.78e-4, against 2,520 and 566 in `submissions/hubbard-1x4-8q-dst-splitting-mitm/`. This clears the bar too. Only the 16 on-site rotations come in fours, so 12 of the 34 controlled rotations can be grouped.
- **LiH, controlled: probably, not built.** In its commuting groups 18 disjoint triples of independent terms share one |coefficient|, because spin and orbital symmetry repeat them. At about 56 T gates per controlled rotation in the best entry, that is up to 860 of 7,082 T gates, or 12%, before any retuning.
- **H4: probably, not built.** 16 such triples among 184 terms. If every sweep of the best entry can use them, that is about 110 of 1,252 rotations and 7% of the T gates.
- **Heisenberg: no.** The task allows no ancillas. That is the cap and not the physics, as the next section shows.

So the frontier has no ancilla entry because nobody had tried this on the current circuits, not because ancillas cannot help. The first-wave entries used ancillas for fan-out and parities, which only save T-depth, and diagonalising commuting groups saves more of it for nothing.

## A v0.2 task with a trade-off

https://github.com/unitaryfoundation/synthesis-challenge/issues/123 has to choose the ancilla caps of the first families. On one bond, XX + YY + ZZ is 1 - 4 P, where P projects onto the singlet. Its evolution is a single phase, so with one ancilla it takes one AND and one rotation, where the ancilla-free circuit takes three rotations. `spikes/exchange_ancilla.py` builds both with the same fourth-order formula in 3 steps, one shared precision each, at the family's short time of 0.40, on the 8-site chain with field seed 0. Errors are computed by the verifier's functions:

- **0 ancillas:** T-count 30,264, T-depth 4,964.
- **1 ancilla:** T-count 18,986, T-depth 5,954.
- **2 ancillas:** 18,988 and 3,774.
- **3 ancillas:** 18,990 and 3,590.
- **4 ancillas:** 18,992 and 3,334.

One ancilla cuts T-count by 37% and raises T-depth by 20%, because the bonds of a layer take turns on it. Each further ancilla buys T-depth. At 6 sites the pattern is similar, with 39% fewer T gates, but one ancilla already lowers T-depth too.

What follows for the Heisenberg family:

- **Allow at least 2 ancillas at 10 qubits,** the most that the 12-qubit limit leaves, and up to 4 at 8 qubits. A cap of 0 would hide the largest saving found here.
- **Include both circuits as baselines.** Then the frontier has several points on the day the family opens.
- **A 12-qubit member would leave no ancillas,** so it would rank a different problem from the smaller sizes.

## What would make a retry worthwhile

- Building the LiH and H4 versions. Both need the terms of a triple in one diagonalised set.
- The open Hubbard chain family was not tested. Its on-site and hopping terms also come in equal groups.
