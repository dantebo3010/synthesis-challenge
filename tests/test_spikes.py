"""The v0.2 spikes: the claims in the fieldnotes, and the circuits each check must refuse."""

import itertools
import math
import pathlib
import sys

import numpy as np
import pytest
from scipy.linalg import expm

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "spikes"))
import extsim  # noqa: E402
import oracles as o  # noqa: E402
import rotation_track  # noqa: E402
import verify  # noqa: E402
from hamiltonian import hamiltonian_matrix  # noqa: E402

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


# --- error bounds, ancillas and public compilers ---

def small_chain(n=4, seed=0):
    import size_scaling
    groups = size_scaling.heisenberg(n, seed)[2]["even-odd"]
    return groups, [hamiltonian_matrix(n, g) for g in groups]


@pytest.mark.parametrize("order", (2, 4))
def test_the_commutator_bound_holds_and_is_not_vacuous(order):
    import error_bounds as eb
    _, parts = small_chain()
    H = sum(parts)
    factors = eb.symmetric(parts) if order == 2 else eb.suzuki4(parts)
    bound = eb.FormulaBound(factors, H, (order, order + 1))
    for t in (0.05, 0.2, 0.4):
        S = np.eye(16)
        for B in factors:
            S = expm(-1j * t * B) @ S
        exact = np.linalg.norm(S - expm(-1j * t * H), 2)
        spectral, pauli = bound(t)
        assert exact <= spectral <= pauli
        assert spectral <= 20 * exact


def test_the_bound_of_an_incomplete_formula_does_not_vanish():
    import error_bounds as eb
    _, parts = small_chain()
    # Dropping a factor leaves an error of first order in t, which the bound must show.
    assert eb.FormulaBound(parts[:-1], sum(parts), (2,))(0.1)[0] > 0.1 * np.linalg.norm(parts[-1], 2) * 0.99


def test_pauli_norm_and_terms():
    import error_bounds as eb
    terms = [("XYI", 0.7), ("IZZ", -0.3), ("YIY", 0.2)]
    H = hamiltonian_matrix(3, terms)
    assert abs(eb.pauli_norm(H) - 1.2) < 1e-12
    assert dict(eb.pauli_terms(H, 3)) == pytest.approx(dict(terms))


def test_full_adder_turns_three_equal_rotations_into_two():
    import hamming_weight as hw
    x, add = 0.3, hw.full_adder(0, 1, 2, 3)
    assert hw.t_count(add) == 4
    V = hw.isometry(4, 3, add)
    z = lambda q: 1 - 2 * (np.arange(16) >> (3 - q) & 1)  # noqa: E731
    middle = np.exp(-0.5j * x * (z(2) + 2 * z(3)))
    weight = np.array([bin(i).count("1") for i in range(8)])
    assert np.abs(V.conj().T @ (middle[:, None] * V) - np.diag(np.exp(-0.5j * x * (3 - 2 * weight)))).max() < 1e-12


def test_axis_words_give_controlled_rotations():
    import hamming_weight as hw
    x = 0.1
    t, word = min(hw.controlled_pool(x, hw.AxisWords(late=8), (15, 16)), key=lambda p: p[0])
    V = hw.isometry(2, 2, hw.relabel(word, {"q": 1}))
    assert t == hw.t_count(word) <= 32
    assert np.abs(V[:2, :2] - np.eye(2)).max() < 1e-12  # exactly the identity on |0>
    assert np.linalg.norm(V[2:, 2:] - np.diag(np.exp([-0.5j * x, 0.5j * x])), 2) < 1e-2


@pytest.mark.parametrize("ancilla", (None, 2))
def test_exchange_bond(ancilla):
    import exchange_ancilla as ex
    import hamming_weight as hw
    from baselines import GridSynth
    synth, x = GridSynth(), 0.3
    gates = ex.bond(0, 1, x, lambda a, q: [[g, q] for g in synth.synthesize_rz(a, 1e-6)], ancilla)
    n = 2 if ancilla is None else 3
    V = hw.isometry(n, 2, gates)[::1 if ancilla is None else 2]
    H = hamiltonian_matrix(2, [("XX", 1), ("YY", 1), ("ZZ", 1)])
    assert abs(abs(np.trace(expm(0.5j * x * H) @ V)) / 4 - 1) < 1e-9


def test_public_compiler_input_is_the_controlled_evolution():
    import public_compilers as pc
    task = {"controlled": True, "system_qubits": 2, "target_qubits": 3, "t": 0.3,
            "terms": [["II", 0.4], ["XY", 0.2], ["ZZ", -0.5], ["YI", 0.3]]}
    H = hamiltonian_matrix(3, pc.target_terms(task))
    assert pc.distance(expm(-0.3j * H), task) < 1e-12
    assert 1e-9 < pc.trotter_error(task, pc.target_terms(task), 40) < 1e-4


@pytest.mark.parametrize("angle", [1.0, 1e-3, 1e-7, 1e-9])
def test_distance_from_identity_keeps_its_digits(angle):
    import error_bounds as eb

    V = np.exp(0.7j) * np.diag(np.exp(np.array([-0.5j, 0.5j]) * angle))
    assert eb.distance_from_identity(V) == pytest.approx(2 * np.sin(angle / 4), rel=1e-6)


def test_hamming_weight_phases_every_rotation_of_the_2x2_circuit():
    import hamming_weight as hw
    sid, segments = hw.CIRCUITS["2x2"]
    text = (hw.ROOT / "submissions" / sid / verify.CIRCUIT_FILE).read_bytes()
    gates = [[g[0], *g[1:]] for g in verify.parse_circuit_text(text)["gates"]]
    layers = [layer for block in segments(gates) for layer in block]
    assert [len(layer) for layer in layers] == [4] * 10
    phased = sum(hw.t_count([gates[i] for i in run]) for layer in layers for run in layer.values())
    assert hw.t_count(gates) - phased == 64  # the exact Fourier transforms


def test_hamming_weight_search_predicts_the_error_with_shared_ancillas():
    import hamming_weight as hw
    r = hw.Rebuild(*hw.CIRCUITS["2x2"])
    r.search(0, 2, log=lambda *a, **k: None)
    seen = verify.verify_circuit({"task_id": r.task["id"], "n_qubits": r.n + 2, "gates": r.build()})
    assert r.whole_error() == pytest.approx(seen["error"]["achieved_error"], rel=1e-2)
