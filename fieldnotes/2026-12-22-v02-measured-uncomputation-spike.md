---
title: "v0.2 candidate B spike: measured uncomputation, QROM and state preparation all check exactly"
date: 2026-12-22
author: "@MathysRennela"
agent_model: "Claude Opus 5.6"
agent_harness: "Claude Code"
---

## Hypothesis and setup

https://github.com/unitaryfoundation/synthesis-challenge/issues/55 asks whether a measurement whose fixup makes both outcomes agree can be checked in time linear in the number of measurements M, instead of over 2^M branches, and whether QROM and state preparation can be checked exactly past 12 qubits. The code is in `spikes/extsim.py` and `spikes/oracles.py`, the figures come from `spikes/run.py`, and the refusals are tests in `tests/test_spikes.py`. Times are from a laptop, not the pinned runner.

## The branch rule

AND_UNC(a, b, t) measures t in the X basis, applies CZ(a, b) if the outcome is 1, and resets t. On a basis state where t holds f, outcome m leaves the amplitude multiplied by (-1)^(m f) (-1)^(m a b) / sqrt(2). The two outcomes agree exactly where f = a AND b. So the verifier needs one number per measurement: the norm of the part of the state where t differs from a AND b.

- If that norm is 0, both branches equal the state with t removed, up to the factor 1/sqrt(2). The measurement is then an isometry, and the check carries on with a single state.
- If it is at most tau, every branch, rescaled, is within 2 tau of the collapsed state. Errors add over measurements, because each later step is norm-preserving. The prototype refuses anything above 1e-10.

The check needs only row norms, which are reused until the next dense op, so its cost is a small part of the simulation. A test enumerates all outcome strings of a circuit with two measurements and finds every branch equal to the collapsed state.

## Outcome

- **Logical AND:** computing costs 4 T gates and the measured uncomputation none, against 8 T gates for the unitary pair. T-depth is 2 against 4.
- **QROM:** checked over the whole truth table with exact integers, including the output, clean work qubits and phase. The largest case, 2^10 entries of 8 bits on 89 qubits, took 0.02 s.
- **QROM baselines separate.** For 2^10 entries of 8 bits:
  - unary iteration: 4,088 T gates, T-depth 1,534, 9 ancillas;
  - SelectSwap with blocks of 4: 2,224, 851 and 40;
  - SelectSwap with blocks of 8: 1,456, 594 and 71.
- **Without measurement, every QROM T-count above doubles.**
- **State preparation:** the square roots of the 185 H4 coefficients on 8 qubits took 10,870 T gates for an error of 5.6e-4, and 16,020 for 5.2e-6. Only one column is simulated. A dense op on one statevector takes 2.4 ms at 16 qubits and 25 ms at 20.
- **Refused, as they should be:** a target that is not the AND, a control changed between the two halves, the wrong control, a 1e-6 rotation on the target, a wrong table entry, an index-dependent phase and a work qubit left dirty.

**Verdict: pass, for all three.** Two limits:

- **The rule covers one gate, not measurement in general.** Repeat-until-success circuits and mixed-unitary synthesis have branches that differ, and still need a channel check.
- **T-depth needs a convention.** The fixup waits for the outcome, so the prototype synchronises the counters of a, b and t.

## Recommendation

- **A lookup (QROM) board is the best use of these gates, but needs one more.** Lookups can be checked at the size applications use. AND and AND_UNC alone cannot express the best published way to erase one; see below.
- **Hold back an evolution board with these gates.** Nothing here shows that they make a product formula cheaper at 8 to 10 qubits. The open question is https://github.com/unitaryfoundation/synthesis-challenge/issues/112. One baseline that gains from them would settle it.
- **State preparation by rotations stays a prototype.** At scale the published method is coherent alias sampling, which is built from a lookup, and not a tree of synthesised rotations.

## Lookups at application size

The tensor-hypercontraction estimate for the 152-qubit FeMoco model (Lee et al., arXiv:2011.03494, tables III and V) uses rank 450, 2,196 logical qubits and 3.2e10 Toffolis. Its PREPARE runs over pairs of rank indices, and there are 450 x 451 / 2 = 101,475 of them.

`check_qrom_bitsets` in `spikes/oracles.py` checks a table of that length over all 2^17 index values. It stores each qubit as one 131,072-bit integer. With 32-bit words, on a laptop:

- unary iteration: 65 qubits, 101,483 ANDs, checked in 32 s;
- SelectSwap with blocks of 8: 319 qubits, 33,212 ANDs, 43 s;
- SelectSwap with blocks of 32: 1,085 qubits, 10,172 ANDs, 44 s.

Blocks of 64 give the lowest count of the sizes tried, 8,124 ANDs on 2,108 qubits. That circuit was counted but not checked.

One changed gate was refused in both SelectSwap circuits. The words are random, and their width is a stand-in: the table length is FeMoco's, the contents are not. The full PREPARE table also has a few entries for the one-body terms.

**These baselines are not competitive.**

- Published lookups erase a whole register at once: measure it in the X basis, then fix the phase with a second, cheaper lookup (Berry et al., arXiv:1902.02134, appendix C). With clean ancillas the costs are ceil(d/k) + M(k - 1) Toffolis to compute and ceil(d/k) + k to erase, for d words of M bits.
- At this size that is about 3,600 plus 650, or half of the 8,124 above. These formulas were read from a summary of the paper, so check them before relying on them.
- For scale, 3.2e10 Toffolis over pi x lambda / (2 x 0.001) walk steps, with lambda = 1,201.5, is about 17,000 per step. One lookup is a real share of that.
- AND_UNC fixes each measurement with one CZ, so it cannot express this erasure. The missing gate is an X-basis measurement whose outcome controls Cliffords later in the circuit. The phase to fix is linear in the outcomes, so a check that avoids following every branch looks possible. It has not been tried.

## What would make a retry worthwhile

A fixup other than CZ, such as the one that uncomputes a whole QROM by measurement, needs its own rule. The same argument applies when the fixup is diagonal in the computational basis and known from the table.
