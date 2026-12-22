"""Time families and a Clifford+Rz track: do they fit the v0.1 caps, and at what evolution time do they stop?

    python spikes/rotation_track.py <task id>        steps, rotations and estimated cost at 1, 3, 10 and 100 t0
    python spikes/rotation_track.py --verify         build and check Hubbard 2x2 at 10 t0 over Clifford+Rz

Trotter errors are exact (dense matrices). Clifford+T costs are estimates:
T per rotation = 3 log2(1/delta) + 4, with delta = (epsilon / 2) / (1.7 sqrt(N)), fitted to
the merged fourth-order entries, and 2.7 gates per T gate, the ratio in the same entries.
"""

import math
import pathlib
import sys
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "verify"), str(ROOT / "baselines"), str(pathlib.Path(__file__).resolve().parent)]
import baselines  # noqa: E402
import extsim  # noqa: E402
import verify  # noqa: E402
from hamiltonian import hamiltonian_matrix  # noqa: E402

P4 = 1 / (4 - 4 ** (1 / 3))
TROTTER_BUDGET = 5e-4  # half of epsilon; synthesis gets the rest


class Formula:
    """Symmetric product formulas over greedy commuting groups, conserved Z terms applied once."""

    def __init__(self, task):
        self.task, n = task, task["system_qubits"]
        terms = [(p, c) for p, c in task["terms"] if set(p) != {"I"}]
        single = [x for x in terms if len(x[0]) - x[0].count("I") == 1]
        rest = [x for x in terms if x not in single]
        Hs, Hr = hamiltonian_matrix(n, single), hamiltonian_matrix(n, rest)
        self.once = single if single and np.abs(Hs @ Hr - Hr @ Hs).max() < 1e-9 else []
        self.groups = baselines.commuting_groups(rest if self.once else terms)
        self.eig = [np.linalg.eigh(hamiltonian_matrix(n, g)) for g in self.groups]
        self.w, self.V = np.linalg.eigh(sum((v * e) @ v.conj().T for e, v in self.eig))

    def schedule(self, t, steps, order):
        """[(group, time)], with neighbouring factors of the same group merged."""
        m, dt = len(self.groups), t / steps
        blocks = [dt] if order == 2 else [P4 * dt, P4 * dt, (1 - 4 * P4) * dt, P4 * dt, P4 * dt]
        out = []
        for s in blocks * steps:
            for k, a in [(k, s / 2) for k in range(m - 1)] + [(m - 1, s)] + [(k, s / 2) for k in reversed(range(m - 1))]:
                if out and out[-1][0] == k:
                    out[-1] = (k, out[-1][1] + a)
                else:
                    out.append((k, a))
        return out

    def rotations(self, steps, order):
        sizes = [len(g) for g in self.groups]
        s = steps * (1 if order == 2 else 5)
        count = s * (2 * sum(sizes[1:-1]) + sizes[-1]) + (s + 1) * sizes[0] + len(self.once)
        return count * (2 if self.task["controlled"] else 1)

    def _s2(self, t):
        ex = [(v * np.exp(-1j * e * (t if k == len(self.eig) - 1 else t / 2))) @ v.conj().T
              for k, (e, v) in enumerate(self.eig)]
        A = ex[0]
        for f in ex[1:] + ex[-2::-1]:
            A = f @ A
        return A

    def error(self, t, steps, order):
        dt = t / steps
        if order == 2:
            step = self._s2(dt)
        else:
            a, b = self._s2(P4 * dt), self._s2((1 - 4 * P4) * dt)
            step = a @ a @ b @ a @ a
        U = (self.V * np.exp(-1j * self.w * t)) @ self.V.conj().T
        th = np.sort(np.angle(np.linalg.eigvals(U.conj().T @ np.linalg.matrix_power(step, steps))))
        arc = 2 * math.pi - np.diff(np.r_[th, th[0] + 2 * math.pi]).max()
        return 2 * math.sin(arc / 4)

    def steps(self, t, order):
        """Smallest step count within the budget, to within 2%, by a log-log search on the exact error."""
        lo, r = 0, 1
        e = self.error(t, r, order)
        while True:
            if e <= TROTTER_BUDGET:
                r2 = max(lo + 1, math.floor(r * (e / TROTTER_BUDGET) ** (1 / order)))
                if r2 >= r or r - lo <= max(1, r // 50):
                    return r, e
            else:
                lo = r
                r2 = max(r + 1, math.ceil(r * (e / TROTTER_BUDGET) ** (1 / order) * 0.999) if e < 1 else 3 * r)
            r, prev = r2, (r, e)
            e = self.error(t, r, order)
            if e > TROTTER_BUDGET and prev[1] <= TROTTER_BUDGET:
                return prev if prev[0] - r <= max(1, prev[0] // 50) else self._settle(t, order, r, prev[0])

    def _settle(self, t, order, lo, hi):
        while hi - lo > max(1, hi // 50):
            mid = (lo + hi) // 2
            lo, hi = (lo, mid) if self.error(t, mid, order) <= TROTTER_BUDGET else (mid, hi)
        return hi, self.error(t, hi, order)


def survey(task, cap):
    f = Formula(task)
    print(f"{task['id']}: groups {[len(g) for g in f.groups]}, {len(f.once)} conserved terms, cap {cap:,} gates")
    for mult in (1, 3, 10, 100):
        for order in (2, 4):
            r, e = f.steps(task["t"] * mult, order)
            N = f.rotations(r, order)
            T = N * (3 * math.log2(1.7 * math.sqrt(N) / TROTTER_BUDGET) + 4)
            print(f"  {mult:3d} t0  order {order}: {r:5d} steps, Trotter error {e:.1e}, {N:7,d} rotations, "
                  f"T about {T:12,.0f}, gates about {2.7 * T / cap:7.2f} x cap", flush=True)


def cancel(ops):
    """Cancel adjacent inverse pairs of H, S/Sdg and CNOT, looking past gates on other qubits."""
    inv = {"S": "Sdg", "Sdg": "S"}
    out, last = [], {}
    for g in ops:
        qs = g[1:2] if g[0] == "RZ" else g[1:]
        i = last.get(qs[0], [None])[-1]
        if (i is not None and g[0] != "RZ" and out[i] is not None and out[i] == (inv.get(g[0], g[0]), *g[1:])
                and all(last[q][-1] == i for q in qs)):
            out[i] = None
            for q in qs:
                last[q].pop()
            continue
        out.append(g)
        for q in qs:
            last.setdefault(q, [None]).append(len(out) - 1)
    return [g for g in out if g is not None]


def gadget(pauli, theta):
    """e^{-i theta/2 P}."""
    qs = [q for q, ch in enumerate(pauli) if ch != "I"]
    pre = [g for q in qs for g in {"X": [("H", q)], "Y": [("Sdg", q), ("H", q)], "Z": []}[pauli[q]]]
    post = [g for q in qs for g in {"X": [("H", q)], "Y": [("H", q), ("S", q)], "Z": []}[pauli[q]]]
    ladder = [("CNOT", a, b) for a, b in zip(qs, qs[1:])]
    return pre + ladder + [("RZ", qs[-1], theta)] + ladder[::-1] + post


def build(f, t, steps, order):
    ops = [g for p, c in f.once for g in gadget(p, 2 * c * t)]
    for k, a in f.schedule(t, steps, order):
        ops += [g for p, c in f.groups[k] for g in gadget(p, 2 * c * a)]
    return cancel(ops)


def verify_family_member(task, mult=10, order=4):
    f = Formula(task)
    n, t = task["system_qubits"], task["t"] * mult
    steps, trotter = f.steps(t, order)
    ops = build(f, t, steps, order)
    t0 = time.perf_counter()
    V = extsim.simulate(n, ops)
    U = verify.target_unitary({**task, "t": t})
    err = verify.phase_invariant_isometry_error(V, np.arange(1 << n), U, accept_below=1e-3, reject_above=1e-3)
    r = extsim.resources(n, ops)
    print(f"{task['id']} at {mult} t0, order {order}, {steps} steps: rotations {r['rotations']:,}, H gates "
          f"{r['h_count']:,}, two-qubit {r['two_qubit']:,}; error {err['achieved_error']:.3e} (Trotter alone "
          f"{trotter:.3e}); checked in {time.perf_counter() - t0:.1f} s")
    return err["achieved_error"], trotter


if __name__ == "__main__":
    if sys.argv[1:] == ["--verify"]:
        verify_family_member(verify.load_task("lattice-evolution.hubbard-2x2-8q-uncontrolled-t0.26-eps1e-3")[0])
    else:
        task, _ = verify.load_task(sys.argv[1])
        survey(task, task["max_gates"])
