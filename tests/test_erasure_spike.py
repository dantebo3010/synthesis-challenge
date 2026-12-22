"""Register-wide measured erasure: the exact check agrees with every branch, and refuses broken fixups."""

import itertools
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "spikes"))
import erasure as e  # noqa: E402

DATA = [3, 0, 1, 2, 2, 3, 1, 0, 1, 1, 3, 2, 0]  # 13 words of 2 bits: not a power of two
K, W = 4, 2


def run_branch(n, ops, state, outcomes):
    """Follow one outcome string on a statevector, with no use of the check's reasoning."""
    idx, seen = np.arange(1 << n), 0
    for op in ops:
        if op[0] == "MX":
            flip = 1 << (n - 1 - op[1])
            low, out = idx[(idx & flip) == 0], np.zeros_like(state)
            out[low] = state[low] + (-1) ** outcomes[seen] * state[low | flip]
            state, seen = out, seen + 1
        elif op[0] in ("Z_IF", "CZ_IF"):
            if sum(m for i, m in enumerate(outcomes) if op[-1] >> i & 1) % 2:
                on = np.ones(1 << n, dtype=int)
                for q in op[1:-1]:
                    on &= idx >> (n - 1 - q) & 1
                state = state * (1 - 2 * on)
        else:
            state = _apply(n, op, state, idx)
    return state


def _apply(n, op, state, idx):
    bit = [idx >> (n - 1 - q) & 1 for q in op[1:]]
    if op[0] in ("Z", "CZ"):
        return state * (1 - 2 * np.prod(bit, axis=0))
    ctl = {"X": 1, "CNOT": bit[0]}.get(op[0], bit[0] & bit[1] if len(bit) == 3 else None)
    out = np.empty_like(state)
    out[idx ^ (ctl << (n - 1 - op[-1]))] = state
    return out


def ideal(n, amps, words=None):
    s = np.zeros(1 << n)
    for j, a in enumerate(amps):
        w = words[j] if words is not None and j < len(words) else 0
        s[(j << (n - K)) | (w << (n - K - W))] = a
    return s


def agrees(n, ops, start, want):
    """Whether every branch is the wanted state up to a sign and the outcome's 1/sqrt(2) factors."""
    m = sum(op[0] == "MX" for op in ops)
    return all(min(np.abs(got - want).max(), np.abs(got + want).max()) < 1e-9
               for got in (run_branch(n, ops, start, o) for o in itertools.product((0, 1), repeat=m)))


def test_every_branch_of_a_lookup_and_its_erasure_is_the_ideal_state():
    amps = np.random.default_rng(1).normal(size=1 << K)
    n, ops = e.lookup(DATA, K, W, 1, 2)
    assert e.check(n, ops, K, {}, e.register(DATA, K, W)) is None
    assert agrees(n, ops, ideal(n, amps), ideal(n, amps, DATA))
    n, ops = e.lookup_erasure(DATA, K, W, 2)
    assert e.check(n, ops, K, e.register(DATA, K, W), {}) is None
    assert agrees(n, ops, ideal(n, amps, DATA), ideal(n, amps))


def test_the_check_and_the_branches_refuse_the_same_single_gate_defects():
    amps = np.random.default_rng(2).normal(size=1 << K)
    n, ops = e.lookup_erasure(DATA, K, W, 2)
    start, want = ideal(n, amps, DATA), ideal(n, amps)
    refused = 0
    for i, op in enumerate(ops):
        if op[0] in ("AND", "AND_UNC", "MX"):
            continue  # without these the run is not a valid program, whatever the state
        bad = ops[:i] + ops[i + 1:]
        verdict = e.check(n, bad, K, e.register(DATA, K, W), {})
        if verdict is not None and " AND" in verdict:
            continue  # refused at an AND whose precondition fails; run_branch has no such rule
        assert (verdict is None) == agrees(n, bad, start, want), (i, op)
        refused += verdict is not None
    assert refused >= 10


@pytest.mark.parametrize("s, s_erase", [(1, 1), (1, 3), (2, 2), (3, 2)])
def test_block_sizes_and_costs(s, s_erase):
    k, w = 6, 5
    data = np.random.default_rng(s).integers(0, 1 << w, 57).tolist()
    n, ops = e.lookup(data, k, w, s, s_erase)
    assert e.check(n, ops, k, {}, e.register(data, k, w)) is None
    n2, undo = e.lookup_erasure(data, k, w, s_erase)
    assert e.check(n2, undo, k, e.register(data, k, w), {}) is None
    # The paper's formulas; unary iteration here can cost one or two more or fewer than ceil(d / k).
    erase = e.published(len(data), w, 1 << s_erase)[1]
    assert abs(e.ands(undo) - erase) <= k
    assert abs(e.ands(ops) - e.published(len(data), w, 1 << s)[0] - erase) <= 2 * k


def _fixups(ops):
    return [i for i, op in enumerate(ops) if op[0] == "CZ_IF"]


def test_defects_are_refused():
    n, ops = e.lookup_erasure(DATA, K, W, 2)
    start = e.register(DATA, K, W)
    i = _fixups(ops)[3]
    c, u, mask = ops[i][1:]

    def verdict(new):
        return e.check(n, new, K, start, {})

    some = "index-dependent phase on some outcomes"
    assert verdict([*ops[:i], ("CZ_IF", c, u, mask ^ 1), *ops[i + 1:]]) == some                   # wrong table
    assert verdict([*ops[:i], ("CZ_IF", c, u ^ 1, mask), *ops[i + 1:]]) == some                   # wrong register
    assert verdict([("CZ_IF", 0, 1, 1), *ops]).endswith("before it is measured")
    assert verdict([*ops, ("Z", 2)]) == "index-dependent phase"
    assert verdict([*ops, ("CNOT", 0, n - 1)]) == "work qubit not returned to 0"
    assert verdict([*ops, ("Z_IF", 0, 1)]) == some
    assert verdict([op for op in ops if op != ("MX", K)]).endswith("before it is measured")
    assert verdict([("MX", 0), *ops]).endswith("index qubit 0 is measured")
    assert verdict([*ops, ("CNOT_IF", 0, 1, 1)]).endswith("is not supported here")
    # A global phase, on all outcomes or on some, is not an error.
    assert verdict([*ops, ("X", n - 1), ("Z", n - 1), ("Z_IF", n - 1, 1), ("X", n - 1)]) is None


def test_a_wrong_word_is_refused():
    n, ops = e.lookup(DATA, K, W, 1, 2)
    wrong = [*DATA[:5], DATA[5] ^ 1, *DATA[6:]]
    assert e.check(n, ops, K, {}, e.register(wrong, K, W)) == "wrong table entry"
    assert e.check(n, [*ops, ("X", 0)], K, {}, e.register(DATA, K, W)) == "index changed"


def test_published_costs_at_the_application_size():
    best = [min(e.published(101_475, 32, 1 << s)[i] for s in range(1, 12)) for i in (0, 1)]
    assert best == [3602, 653]
    assert math.ceil(101_475 / 64) + 32 * 63 == best[0]
