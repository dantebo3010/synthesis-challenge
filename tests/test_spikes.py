"""The v0.2 spikes: the claims in the fieldnotes, and the circuits each check must refuse."""

import itertools
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "spikes"))
import extsim  # noqa: E402
import oracles as o  # noqa: E402
import rotation_track  # noqa: E402
import verify  # noqa: E402

TERMS = [("XZ", 0.5), ("YY", -0.3), ("ZI", 0.2), ("IX", -0.7), ("YZ", 0.1), ("II", 0.4)]


def branches(n, ops, col):
    """Brute force: the unnormalised state of every outcome string, with fixups applied."""
    states = [col]
    for op in ops:
        if op[0] != "AND_UNC":
            states = [extsim.simulate(n, [op]) @ s for s in states]
            continue
        a, b, t = op[1:]
        idx = np.arange(1 << n)
        ab = (idx >> (n - 1 - a)) & (idx >> (n - 1 - b)) & 1
        flip = 1 << (n - 1 - t)
        low = idx[(idx & flip) == 0]
        nxt = []
        for s in states:
            for m in (0, 1):
                out = np.zeros_like(s)
                out[low] = (s[low] + (-1) ** m * s[low | flip]) / math.sqrt(2)
                nxt.append(out * (-1.0) ** (m * ab))
        states = nxt
    return states


def test_every_measurement_branch_equals_the_collapsed_state():
    ops = [("H", 0), ("T", 0), ("H", 1), ("AND", 0, 1, 2), ("CZ", 2, 3), ("AND_UNC", 0, 1, 2), ("H", 0),
           ("AND", 0, 3, 2), ("T", 2), ("AND_UNC", 0, 3, 2), ("H", 3)]
    got = extsim.simulate(4, ops, inputs=[1])[:, 0]
    all_branches = branches(4, ops, np.eye(16)[:, 1].astype(complex))
    assert len(all_branches) == 4
    for s in all_branches:
        assert np.allclose(2 * s, got, atol=1e-12)


@pytest.mark.parametrize("ops", [
    [("H", 2), ("AND_UNC", 0, 1, 2)],                              # t is not a AND b
    [("AND", 0, 1, 2), ("X", 0), ("AND_UNC", 0, 1, 2)],            # a changed in between
    [("AND", 0, 1, 2), ("AND_UNC", 0, 3, 2)],                      # wrong control
    [("AND", 0, 1, 2), ("CNOT", 2, 3), ("CNOT", 2, 0), ("AND_UNC", 0, 1, 2)],
])
def test_measurements_that_are_not_branch_invariant_are_refused(ops):
    with pytest.raises(extsim.BranchError):
        extsim.simulate(4, ops)


def test_a_small_branch_error_is_refused():
    ops = [("AND", 0, 1, 2), ("H", 2), ("RZ", 2, 1e-6), ("H", 2), ("AND_UNC", 0, 1, 2)]
    with pytest.raises(extsim.BranchError):
        extsim.simulate(3, ops)


def test_extended_simulator_matches_the_verifier():
    rng = np.random.default_rng(1)
    names = sorted(verify.ALLOWED_1Q)
    gates = []
    for _ in range(200):
        a, b = rng.choice(4, 2, replace=False).tolist()
        gates.append((str(rng.choice(["CNOT", "CZ"])), a, b) if rng.random() < .3 else (names[rng.integers(8)], a))
    want, _, _ = verify.simulate_isometry(4, 4, [(g[0], g[1:]) for g in gates])
    assert np.allclose(extsim.simulate(4, gates), want, atol=1e-12)


@pytest.mark.parametrize("build", [o.qrom_unary, lambda *a: o.qrom_select_swap(*a, 1), lambda *a: o.qrom_select_swap(*a, 2)])
def test_qrom_tables_verify_and_defects_do_not(build):
    k, w = 5, 3
    data = np.random.default_rng(3).integers(0, 8, 1 << k).tolist()
    n, ops = build(data, k, w)
    assert o.check_qrom(n, ops, data, k, w) is None
    wrong = list(data)
    wrong[17] ^= 1
    assert o.check_qrom(n, ops, wrong, k, w) == "wrong table entry"
    assert o.check_qrom(n, [*ops, ("Z", 2)], data, k, w) == "index-dependent phase"
    assert o.check_qrom(n, [*ops, ("CNOT", 0, n - 1)], data, k, w) == "work qubit not returned to 0"
    cut = max(i for i, g in enumerate(ops) if g[0] == "AND_UNC")
    assert o.check_qrom(n, ops[:cut] + ops[cut + 1:], data, k, w) is not None


def test_the_bitset_check_gives_the_same_verdicts():
    k, w = 5, 3
    data = np.random.default_rng(4).integers(0, 8, 27).tolist()
    for n, ops in (o.qrom_unary(data, k, w), o.qrom_select_swap(data, k, w, 2)):
        assert o.check_qrom(n, ops, data, k, w) is None and o.check_qrom_bitsets(n, ops, data, k, w) is None
        cut = max(i for i, g in enumerate(ops) if g[0] == "AND_UNC")
        for bad in ([*ops, ("CNOT", 0, k)], [*ops, ("CNOT", 0, n - 1)], [*ops, ("X", 0)], ops[:cut] + ops[cut + 1:]):
            assert o.check_qrom(n, bad, data, k, w) is not None
            assert o.check_qrom_bitsets(n, bad, data, k, w) is not None


def test_classical_tracker_agrees_with_dense_simulation():
    data = [3, 0, 1, 2]
    n, ops = o.qrom_unary(data, 2, 2)
    V = extsim.simulate(n, ops, inputs=np.arange(4) << (n - 2))
    for j in range(4):
        assert np.isclose(V[(j << (n - 2)) | (data[j] << (n - 4)), j], 1)


def test_select_check_is_exact_and_refuses_defects():
    n, k, _, _, sel = o.lcu(TERMS, 2, o.exact_rz)
    index, system = list(range(k)), [k, k + 1]
    assert o.check_select(n, sel, TERMS, index, system) is None
    V = extsim.simulate(n, sel, inputs=[(j << (n - k)) | (s << (n - k - 2)) for j in range(6) for s in range(4)])
    for j, (p, c) in enumerate(TERMS):
        block = V[[(j << (n - k)) | (s << (n - k - 2)) for s in range(4)], 4 * j:4 * j + 4]
        assert np.allclose(block, math.copysign(1, c) * o.hamiltonian([(p, 1.0)], 2))
    flipped = [(p, -c if i == 3 else c) for i, (p, c) in enumerate(TERMS)]
    assert o.check_select(n, sel, flipped, index, system) == "term 3: wrong phase"
    assert o.check_select(n, [*sel, ("CZ", 0, k)], TERMS, index, system).endswith("wrong Pauli")
    assert "controlled Pauli" in o.check_select(n, [*sel, ("CNOT", k, 0)], TERMS, index, system)


def test_block_encoding_contract_and_composition_bound():
    A = o.hamiltonian(TERMS, 2)
    for rz, tol in ((o.exact_rz, 1e-12), (o.gridsynth_rz(1e-3), None)):
        n, k, alpha, prep, sel = o.lcu(TERMS, 2, rz)
        r = o.check_block_encoding(n, k, 2, prep + sel + o.inverse(prep), A, alpha, 1e-2)
        p = extsim.simulate(k, prep, inputs=[0])[:, 0]
        want = np.zeros(1 << k)
        want[:len(TERMS)] = [math.sqrt(abs(c) / alpha) for _, c in TERMS]
        ov = np.vdot(want, p)
        d = np.linalg.norm(p - ov / abs(ov) * want)
        assert r["passed"] and r["error"] <= 2 * alpha * d + 1e-12
        assert tol is None or r["error"] < tol


def test_a_large_declared_alpha_buys_nothing_under_the_absolute_contract():
    n, k, _, _, _ = o.lcu(TERMS, 2, o.exact_rz)
    r = o.check_block_encoding(n, k, 2, [("X", 0)], o.hamiltonian(TERMS, 2), 1e6, 1e-3)
    assert r["relative_error"] < 1e-3 and not r["passed"]


def test_dirty_work_qubits_are_refused_in_every_block_state():
    n, k, alpha, prep, sel = o.lcu(TERMS, 2, o.exact_rz)
    good = prep + sel + o.inverse(prep)
    r = o.check_block_encoding(n, k, 2, [*good, ("CNOT", 0, n - 1)], o.hamiltonian(TERMS, 2), alpha, 1e-3)
    assert r["error"] < 1e-12 and r["work_leakage"] > 0.1 and not r["passed"]


def test_rotation_circuits_reproduce_the_exact_trotter_error():
    task, _ = verify.load_task(verify.load_suite()["smoke_task"])
    f = rotation_track.Formula(task)
    for order, steps in itertools.product((2, 4), (1, 3)):
        ops = rotation_track.build(f, task["t"], steps, order)
        V = extsim.simulate(4, ops)
        e = verify.phase_invariant_isometry_error(V, np.arange(16), verify.target_unitary(task))["achieved_error"]
        assert e == pytest.approx(f.error(task["t"], steps, order), rel=1e-6)
        assert extsim.resources(4, ops)["rotations"] == f.rotations(steps, order)
