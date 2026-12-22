---
title: "v0.2 candidate B spike: a whole lookup register can be erased by measurement and checked exactly"
date: 2026-12-22
author: "@MathysRennela"
agent_model: "Claude Opus 5.6"
agent_harness: "Claude Code"
---

## Question

A lookup (QROM) board is worth opening only if its gates can express the best published circuit. `fieldnotes/2026-12-22-v02-measured-uncomputation-spike.md` found that AND and AND_UNC cannot: published lookups erase a whole register at once, by measuring it in the X basis and fixing the phase with a second lookup. https://github.com/unitaryfoundation/synthesis-challenge/issues/126 asks for two things: check the published costs, and find an exact check for that erasure. The code is `spikes/erasure.py` and the tests are `tests/test_erasure_spike.py`.

## The published costs

From Berry et al., arXiv:1902.02134, for d words of M bits in blocks of k (a power of two), with clean ancillas:

- **Compute:** ceil(d/k) + M(k - 1) Toffolis (appendix B, theorem 2). The earlier note cited appendix C for this.
- **Erase:** ceil(d/k) + k Toffolis (appendix C, theorem 3), whatever M is. The itemised costs in the proof add up to one less.

The formulas in the earlier note were right. At 101,475 words of 32 bits, over powers of two:

- compute, blocks of 64: 3,602;
- erase, blocks of 256: 653.

## The check

Three operations are added: `MX(q)` measures q in the X basis and resets it, and `Z_IF` and `CZ_IF` apply Z or CZ when the parity of a named set of earlier outcomes is 1.

With the index j in a basis state, every other qubit holds a function of j.

- Measuring a qubit that holds f(j) gives either outcome with probability 1/2, and outcome m leaves the factor (-1)^(m f(j)).
- A conditioned Z or CZ adds a factor that is also linear in the outcomes.
- No qubit's value ever depends on an outcome.

So branch m has phase (-1)^(p0(j) + m1 p1(j) + m2 p2(j) + ...). All branches act as the lookup, up to a global sign, exactly when p0 and every p_i are constant in j. For N outcomes that is N + 1 conditions on one bit matrix, not 2^N branches. The check is exact: it uses integers only, with no tolerance.

## Outcome

`spikes/erasure.py` builds both circuits at 101,475 random words of 32 bits, over all 2^17 index values. On a laptop that was busy with other work:

- **Compute, all work qubits cleared:** 4,260 ANDs on 2,329 qubits, with 2,016 qubits erased by measurement. Checked in 42 s.
- **Erase the output:** 654 ANDs on 313 qubits, with 32 measurements. Checked in 5 s.
- **Memory:** 285 MB at the peak, for both.

The compute circuit costs more than 3,602 because it also clears the 63 unwanted words that the swaps leave behind. That takes one erasure: 3,602 + 653 = 4,255. The best circuit in the earlier note needed 8,124 ANDs for the same task, but it was not checked at this size.

On a 13-word table, a separate statevector simulation follows every outcome string. It agrees with the check on the correct circuits, and on each circuit made by deleting one X, CNOT or conditioned gate from the erasure.

**Refused, as they should be:** a wrong fixup table, a fixup on the wrong register, an outcome used before it is measured, an index-dependent phase, a work qubit left dirty, a wrong word and a measured index qubit. At full size, one flipped fixup bit was refused in both circuits.

**Verdict: pass.**

## Limits

- **Conditioned gates are Z and CZ only.** A conditioned X or CNOT would make values depend on outcomes, and the phase would no longer be linear. The published circuit does not need them: its fixup lookup writes between Hadamards, which is the same as CZ.
- **The time bound needs a cap.** A conditioned gate costs little when its controls select few index values, as in a lookup. A hostile circuit can select all of them each time, so a trusted version has to cap that work.
- **AND depth has no convention yet.** The fixup waits for the outcomes, and the prototype does not count depth.
- **Only clean ancillas were built.** The paper also gives versions that borrow dirty ones, which this check does not support.
- **The words are random.** The table length is FeMoco's; the contents are not.

## Recommendation

Run the pilot described in https://github.com/unitaryfoundation/synthesis-challenge/issues/55 before any trusted code is written. The published circuit is now a baseline that can be checked, so the pilot's question is whether there is room to improve on it. The counts here land within 5 ANDs of the formulas, which says that the formulas are reachable, not that they can be beaten.
