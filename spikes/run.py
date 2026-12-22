"""Run every v0.2 spike and print the figures the fieldnotes quote: python spikes/run.py"""

import math
import time

import numpy as np

import oracles as o
import extsim
import verify


def timed(f, *a, **k):
    t = time.perf_counter()
    r = f(*a, **k)
    return r, time.perf_counter() - t


def task_terms(model):
    tid = next(t["id"] for t in verify.load_suite()["tasks"] if model in t["id"])
    t, _ = verify.load_task(tid)
    return [(p, c) for p, c in t["terms"]], t["system_qubits"]


print("== 1. logical AND and its measured uncomputation")
n, ops = 3, [("AND", 0, 1, 2), ("AND_UNC", 0, 1, 2)]
V = extsim.simulate(n, ops, inputs=np.arange(4) << 1)
print("compute + measured uncompute = identity:", float(np.abs(V[np.arange(4) << 1] - np.eye(4)).max()))
print("resources measured:", extsim.resources(n, ops), "unitary:", extsim.resources(n, ops, unitary_only=True))

print("== 2. QROM, exact truth table")
rng = np.random.default_rng(7)
for k, w in ((6, 4), (8, 8), (10, 8)):
    data = rng.integers(0, 1 << w, 1 << k).tolist()
    for name, (n, ops) in [("unary", o.qrom_unary(data, k, w))] + [
            (f"select-swap B={1 << s}", o.qrom_select_swap(data, k, w, s)) for s in (1, 2, 3)]:
        why, sec = timed(o.check_qrom, n, ops, data, k, w)
        r, u = extsim.resources(n, ops), extsim.resources(n, ops, unitary_only=True)
        print(f"L=2^{k} w={w} {name:17s} qubits={n:3d} T={r['t_count']:6d} D={r['t_depth']:5d} "
              f"anc={n - k - w:3d} | unitary T={u['t_count']:6d} | {why or 'ok'} {sec:.2f}s")

print("== 3. coefficient state preparation (H4 Pauli coefficients)")
for model in ("h2-4q", "h4-chain", "hubbard-2x2"):
    terms, _ = task_terms(model)
    lam = sum(abs(c) for _, c in terms)
    k = math.ceil(math.log2(len(terms)))
    amps = np.zeros(1 << k)
    amps[:len(terms)] = [math.sqrt(abs(c) / lam) for _, c in terms]
    for d in (1e-4, 1e-6):
        ops = o.prepare(amps, k, o.gridsynth_rz(d))
        v, sec = timed(extsim.simulate, k, ops, inputs=[0])
        ov = np.vdot(amps, v[:, 0])
        err = float(np.linalg.norm(v[:, 0] - ov / abs(ov) * amps))
        print(f"{model}: L={len(terms)} k={k} delta={d:g} T={extsim.resources(k, ops)['t_count']} error={err:.2e} {sec:.2f}s")
for k in (16, 18, 20):
    ops = [g for i in range(2 * k) for g in (("H", i % k), ("T", i % k), ("CNOT", i % k, (i + 1) % k))]
    _, sec = timed(extsim.simulate, k, ops, inputs=[0])
    print(f"single statevector, {k} qubits: {1e3 * sec / (2 * k):.1f} ms per dense op")

print("== 4. dense block encoding of H2 (LCU) and the composition bound")
terms, ns = task_terms("h2-4q")
A = o.hamiltonian(terms, ns)
for label, rz in (("exact Rz", o.exact_rz), ("gridsynth 1e-4", o.gridsynth_rz(1e-4)), ("gridsynth 1e-5", o.gridsynth_rz(1e-5))):
    n, k, alpha, prep, sel = o.lcu(terms, ns, rz)
    ops = prep + sel + o.inverse(prep)
    r, sec = timed(o.check_block_encoding, n, k, ns, ops, A, alpha, 1e-3)
    p = extsim.simulate(k, prep, inputs=[0])[:, 0]
    want = np.zeros(1 << k)
    want[:len(terms)] = [math.sqrt(abs(c) / alpha) for _, c in terms]
    ov = np.vdot(want, p)
    dp = float(np.linalg.norm(p - ov / abs(ov) * want))
    print(f"{label}: qubits={n} alpha={alpha:.4f} |H|={np.linalg.norm(A, 2):.4f} error={r['error']:.2e} "
          f"bound 2*alpha*d_PREP={2 * alpha * dp:.2e} T={extsim.resources(n, ops)['t_count']} {r['passed']} {sec:.2f}s")
flip = [("X", 0)]
for a in (alpha, 1e4):
    r = o.check_block_encoding(n, k, ns, flip, A, a, 1e-3)
    print(f"empty circuit that flips a block qubit, declared alpha={a:g}: relative error {r['relative_error']:.2e}, "
          f"absolute error {r['error']:.2e}, passes the absolute test: {r['passed']}")

print("== 5. SELECT past the dense limit, exact")
for model in ("h2-4q", "h4-chain", "lih", "hubbard-2x2", "heisenberg"):
    terms, ns = task_terms(model)
    n, k, alpha, _, sel = o.lcu(terms, ns, o.exact_rz)
    why, sec = timed(o.check_select, n, sel, terms, list(range(k)), list(range(k, k + ns)))
    r = extsim.resources(n, sel)
    print(f"{model}: L={len(terms)} qubits={n} alpha={alpha:.3f} T={r['t_count']} D={r['t_depth']} {why or 'ok'} {sec:.3f}s")
