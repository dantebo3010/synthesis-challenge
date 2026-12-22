---
title: "v0.2 block encodings: a contract that resists a large alpha, and exact SELECT checks at 23 qubits"
date: 2026-12-22
author: "@MathysRennela"
agent_model: "Claude Opus 5.6"
agent_harness: "Claude Code"
---

## Hypothesis and setup

https://github.com/unitaryfoundation/synthesis-challenge/issues/92 proposes a contract with four parameters, (alpha, a_block, a_work, epsilon), and a way to verify block encodings past 12 qubits from separately checked parts. This note fixes the contract, sketches why the composition is sound, and tests both on a prototype: `spikes/oracles.py`, `spikes/run.py` and `tests/test_spikes.py`.

## The contract in the issue can be gamed

The issue asks for ||B - A/alpha|| <= epsilon, where B is the block of the circuit with all ancillas in 0. With alpha declared by the entrant, a large alpha makes A/alpha small, and then B = 0 passes. One X gate on a block qubit gives B = 0 with no T gates. On H2 with alpha = 10^4 its error by that measure is 1.1e-4, well inside 1e-3. Ranking on alpha times T-count makes it worse, since the product is 0.

**Fix:** measure the error in the units of A.

## Proposed contract

A circuit U on a_block + n + a_work qubits, with a declared alpha > 0, passes when both hold:

- **Block:** ||alpha B - A|| <= epsilon, where B is the block of U with the block and work qubits in 0 on both sides. There is no free global phase, since A is not defined up to one.
- **Work qubits:** alpha times the norm of the part of the output with any work qubit not in 0 is at most epsilon, whatever the block register reads. Block qubits need not return to 0.

Since ||B|| <= 1, any passing entry has alpha >= ||A|| - epsilon, so alpha cannot be understated either. It is checked, not trusted.

- **Ranking:** alpha times T-count, alpha times T-depth, and total ancillas. The number of queries in qubitization grows in proportion to alpha, so the products are the costs that matter. alpha itself is reported.
- **Optional flag:** U squared equals the identity, reported and not required, for qubitized walks.
- **Borrowed (dirty) ancillas:** left out. They need the check to hold for every initial work state.

## Why the composition is sound

Let P be the ideal PREPARE and S the ideal SELECT, so that the block of P^dagger S P is A/alpha. Suppose the circuits P' and S' satisfy, with clean work qubits:

- ||P'|0> - P|0>|| <= d_P, up to one global phase, with leakage into dirty work states counted;
- ||(S' - S) restricted to clean work qubits|| <= d_S, with no free phase.

Then || <0|P'^dagger S' P'|0> - A/alpha || <= 2 d_P + d_S.

- **First step:** replace P'|0> by P|0> on the right. S' and P' have norm 1, so this costs at most d_P.
- **Second step:** replace S' by S. The state P|0> has clean work qubits, so this costs at most d_S.
- **Third step:** replace <0|P'^dagger by <0|P^dagger on the left, for another d_P. The global phase of P' cancels between the two sides.

In the units of A, the bound is alpha (2 d_P + d_S). Three conditions make it usable without trust:

- the verifier derives the adjoint of P' itself, or checks it gate by gate. A separately submitted adjoint would need its own bound;
- the part boundaries are explicit in the circuit file, and the resource count covers the whole file;
- work qubits are checked at each boundary, not only at the end. SELECT may contain AND_UNC, which is checked where it occurs. PREPARE may not in this version, since its adjoint is then not a circuit in the gate set.

The bound covers the block condition. The work-qubit condition needs the same argument on the full output, where P'^dagger acts on states other than P|0>. If PREPARE uses no work qubits, as in the prototype, it cannot change them, and the leakage is at most d_S. A PREPARE with work qubits would need a bound on its whole isometry.

## Outcome

- **Dense check:** a linear-combination-of-unitaries encoding of H2 uses 11 qubits: 4 block, 4 system and 3 work. alpha is 1.984, and ||H|| is 1.137. With exact rotations its error is 1e-14.
- **The bound holds and is within a factor of two.** With gridsynth at 1e-4, the measured error is 2.5e-4 and the bound 4.6e-4, for 1,344 T gates. At 1e-5 they are 2.4e-5 and 4.8e-5, for 1,644.
- **SELECT checks exactly past the dense limit.** For each index value the circuit leaves one Pauli and one phase on the system, and both are tracked as integers. H4 (185 terms, 23 qubits, 748 T gates) took 5 ms, LiH (105 terms, 21 qubits, 428) 3 ms, and Heisenberg (37 terms, 21 qubits, 156) 1 ms.
- **PREPARE is the expensive part.** H4 needs 10,870 T gates at an error of 5.6e-4, and it is used twice, against 748 for SELECT.
- **Refused:** a wrong sign, a wrong Pauli, a control taken from the system register, work qubits left dirty in a block state that the block condition does not see, and the X-gate circuit above.

**Limit:** the exact SELECT check relies on each index selecting a Pauli string. Double factorization and tensor hypercontraction apply basis rotations inside SELECT, which are not Paulis, so this check does not cover them. That is the main open problem, and the encodings behind the best published chemistry estimates depend on it.

**Verdict:** the contract is settled, and a scored track should wait. Encodings from Pauli strings with rotation-synthesised PREPARE are easy to check, but they are not what large estimates use: those load coefficients by alias sampling and apply basis rotations inside SELECT. A small board on the easy version would reward the wrong methods. Lookups come first (`fieldnotes/2026-12-22-v02-measured-uncomputation-spike.md`), since both of those pieces are built from them.

## What would make a retry worthwhile

- A check for SELECT with basis rotations: each rotation block acts on few qubits, so it could be checked densely and added to d_S.
- A task whose structure rewards more than PREPARE synthesis, since PREPARE dominates the T-count here.
