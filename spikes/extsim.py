"""Prototype simulator for the v0.2 spikes. Not trusted code: nothing on the board uses it.

It extends the pinned verifier's method (dense state plus a pending monomial
operator) with three operations that v0.1 does not have:

  ("RZ", q, theta)      diag(e^{-i theta/2}, e^{i theta/2}), tracked as a phase, never dense
  ("AND", a, b, t)      t: |0> -> |a AND b>, expanded to Gidney's 4-T circuit (arXiv:1709.06648)
  ("AND_UNC", a, b, t)  measure t in the X basis, apply CZ(a, b) on outcome 1, reset t

AND_UNC is accepted only when both outcomes leave the same state. On a basis
state with t = f, outcome m has amplitude (-1)^{m f} (-1)^{m a b} / sqrt(2), so
the outcomes agree exactly where f = a AND b. The amplitude with f != a AND b is
the only thing to test; if it vanishes, the measurement acts as the isometry
that removes t. One check per measurement replaces the 2^M branches.
"""

import math
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "verify"))
import verify  # noqa: E402

BRANCH_TOL = 1e-10
W = math.pi / 4
PHASE = {"Z": 4, "S": 2, "Sdg": 6, "T": 1, "Tdg": 7}


class BranchError(ValueError):
    """The two outcomes of a measurement do not leave the same state."""


def and_gates(a, b, t):
    """The 4-T logical AND on a clean target t."""
    return [("H", t), ("T", t), ("CNOT", a, t), ("CNOT", b, t), ("CNOT", t, a), ("CNOT", t, b),
            ("Tdg", a), ("Tdg", b), ("T", t), ("CNOT", t, a), ("CNOT", t, b), ("H", t), ("S", t)]


def expand(ops):
    for op in ops:
        if op[0] == "AND":
            yield from and_gates(*op[1:])
        else:
            yield op


def resources(n, ops, *, unitary_only=False):
    """T-count, T-depth (the pinned counter rule), rotations and measurements.

    A measurement synchronises its three qubits, since the fixup waits for the
    outcome. With unitary_only, each AND_UNC is the inverse 4-T circuit instead.
    """
    t = rot = meas = dense = twoq = 0
    d = [0] * n
    for op in expand(ops):
        name, qs = op[0], op[1:]
        if name == "AND_UNC":
            d_sync = max(d[q] for q in qs)
            if unitary_only:
                for g in and_gates(*qs):
                    if g[0] in ("T", "Tdg"):
                        t += 1
                        d[g[1]] += 1
                    elif len(g) == 3:
                        d[g[1]] = d[g[2]] = max(d[g[1]], d[g[2]])
            else:
                meas += 1
                for q in qs:
                    d[q] = d_sync
        elif name == "RZ":
            rot += 1
        elif len(qs) == 2:
            twoq += 1
            d[qs[0]] = d[qs[1]] = max(d[qs[0]], d[qs[1]])
        elif name in ("T", "Tdg"):
            t += 1
            d[qs[0]] += 1
        elif name == "H":
            dense += 1
    return {"t_count": t, "t_depth": max(d), "rotations": rot, "measurements": meas, "h_count": dense,
            "two_qubit": twoq}


def simulate(n, ops, *, inputs=None):
    """Evolve the columns |x> for each basis index in `inputs` (default: all). Returns the 2^n x len(inputs) array.

    Raises BranchError at the first measurement that is not branch-invariant.
    """
    dim = 1 << n
    inputs = np.arange(dim) if inputs is None else np.asarray(inputs)
    S = np.zeros((dim, len(inputs)), dtype=np.complex128)
    S[inputs, np.arange(len(inputs))] = 1.0
    rows = np.arange(dim)
    perm, ph = rows.copy(), np.zeros(dim)
    norms = None  # squared row norms of S, reused until the next dense op

    def bit(q):
        return (perm >> (n - 1 - q)) & 1

    for i, op in enumerate(expand(ops)):
        name, qs = op[0], op[1:]
        if name == "H":
            T = np.empty_like(S)
            T[perm] = S * np.exp(1j * ph)[:, None]
            v = T.reshape(1 << qs[0], 2, -1)
            S = np.stack([v[:, 0] + v[:, 1], v[:, 0] - v[:, 1]], axis=1).reshape(S.shape) * verify.INV_S2
            perm, ph, norms = rows.copy(), np.zeros(dim), None
        elif name in PHASE:
            ph += W * PHASE[name] * bit(qs[0])
        elif name == "RZ":
            ph += op[2] * (bit(qs[0]) - 0.5)
        elif name == "X":
            perm = perm ^ (1 << (n - 1 - qs[0]))
        elif name == "Y":
            ph += W * (2 + 4 * bit(qs[0]))
            perm = perm ^ (1 << (n - 1 - qs[0]))
        elif name == "CNOT":
            perm = perm ^ (bit(qs[0]) << (n - 1 - qs[1]))
        elif name == "CZ":
            ph += math.pi * (bit(qs[0]) & bit(qs[1]))
        elif name == "AND_UNC":
            a, b, t = qs
            perm = perm ^ ((bit(a) & bit(b)) << (n - 1 - t))
            if norms is None:
                norms = np.einsum("ij,ij->i", S.real, S.real) + np.einsum("ij,ij->i", S.imag, S.imag)
            bad = math.sqrt(norms[bit(t) == 1].sum())
            if bad > BRANCH_TOL:
                raise BranchError(f"op {i}: amplitude {bad:.3e} where qubit {t} is not {a} AND {b}")
        else:
            raise ValueError(f"op {i}: unknown gate {name!r}")
    T = np.empty_like(S)
    T[perm] = S * np.exp(1j * ph)[:, None]
    return T


def track_classical(n, bits, ops, system=()):
    """Exact integer tracker for lookup and SELECT circuits, at any width.

    `bits` is an (n, cases) array of 0/1 inputs. Gates are X, Z, S, Sdg, CNOT,
    CZ, AND and AND_UNC. Qubits in `system` hold an unknown state: only CNOT
    onto them and CZ with them are allowed, so each case leaves a Pauli there.
    AND_UNC is checked bit by bit. Returns (bits, x, z, phase): the Pauli is
    i^phase X^x Z^z, with x and z of shape (n, cases).
    """
    b = np.array(bits, dtype=np.int64)
    x, z = np.zeros_like(b), np.zeros_like(b)
    ph = np.zeros(b.shape[1], dtype=np.int64)
    system = frozenset(system)
    for i, op in enumerate(ops):
        name, qs = op[0], op[1:]
        on_sys = [q for q in qs if q in system]
        if on_sys:
            if name == "CNOT" and on_sys == [qs[1]]:
                x[qs[1]] ^= b[qs[0]]
            elif name == "CZ" and len(on_sys) == 1:
                s = on_sys[0]
                c = b[qs[0] if qs[1] == s else qs[1]]
                ph += 2 * (c & x[s])  # move Z to the right of X
                z[s] ^= c
            else:
                raise ValueError(f"op {i}: {name} on {qs} does not act as a controlled Pauli on the system")
        elif name == "X":
            b[qs[0]] ^= 1
        elif name in ("Z", "S", "Sdg"):
            ph += {"Z": 2, "S": 1, "Sdg": 3}[name] * b[qs[0]]
        elif name == "CNOT":
            b[qs[1]] ^= b[qs[0]]
        elif name == "CZ":
            ph += 2 * (b[qs[0]] & b[qs[1]])
        elif name == "AND":
            if b[qs[2]].any():
                raise ValueError(f"op {i}: AND target {qs[2]} is not clean")
            b[qs[2]] = b[qs[0]] & b[qs[1]]
        elif name == "AND_UNC":
            if (b[qs[2]] != (b[qs[0]] & b[qs[1]])).any():
                raise BranchError(f"op {i}: qubit {qs[2]} is not {qs[0]} AND {qs[1]}")
            b[qs[2]] = 0
        else:
            raise ValueError(f"op {i}: {name} is not classical")
    return b, x, z, ph & 3
