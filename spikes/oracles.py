"""Builders for the v0.2 spikes: unary iteration, QROM, coefficient state preparation, LCU block encodings."""

import math
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "verify"), str(ROOT / "baselines"), str(pathlib.Path(__file__).resolve().parent)]
import extsim  # noqa: E402
from hamiltonian import hamiltonian_matrix  # noqa: E402

INV = {"S": "Sdg", "Sdg": "S", "T": "Tdg", "Tdg": "T"}


def inverse(gates):
    """Adjoint of a circuit without measurements."""
    out = []
    for g in reversed(list(gates)):
        if g[0] in ("AND", "AND_UNC"):
            raise ValueError("inverse: AND and AND_UNC have no gate-by-gate adjoint here")
        out.append(("RZ", g[1], -g[2]) if g[0] == "RZ" else (INV.get(g[0], g[0]), *g[1:]))
    return out


def unary_iteration(index, work, n_items, leaf):
    """Babbush et al. (arXiv:1805.03662): leaf(c, j) with c = 1 exactly when the index register reads j.

    Needs len(index) >= 2 and len(index) - 1 clean work qubits; uses one AND
    per internal node below the first index bit. Subtrees with no item are skipped.
    """
    k = len(index)
    ops = []

    def node(c, level, first):
        if level == k:
            ops.extend(leaf(c, first))
            return
        half = 1 << (k - level - 1)
        b, t = index[level], work[level - 1]
        ops.extend([("X", b), ("AND", c, b, t), ("X", b)])
        node(t, level + 1, first)
        ops.append(("CNOT", c, t))  # c AND not b  ->  c AND b
        if first + half < n_items:
            node(t, level + 1, first + half)
        ops.append(("AND_UNC", c, b, t))

    ops.append(("X", index[0]))
    node(index[0], 1, 0)
    ops.append(("X", index[0]))
    if n_items > 1 << (k - 1):
        node(index[0], 1, 1 << (k - 1))
    return ops


def qrom_unary(data, k, w):
    """|j>|0>|0> -> |j>|data[j]>|0>. Layout: k index, w output, k - 1 work."""
    index, out = list(range(k)), list(range(k, k + w))
    work = list(range(k + w, 2 * k + w - 1))
    ops = unary_iteration(index, work, len(data), lambda c, j: [
        ("CNOT", c, out[i]) for i in range(w) if data[j] >> (w - 1 - i) & 1])
    return 2 * k + w - 1, ops


def qrom_select_swap(data, k, w, s):
    """SelectSwap (Low, Kliuchnikov, Schaeffer, arXiv:1812.00954) with blocks of 2^s words, clean ancillas.

    Loads a block with unary iteration over the high index bits, swaps the
    wanted word to the front, copies it out, and undoes the rest. The undo
    recomputes each AND, so every AND is paid twice.
    """
    B, hi, lo = 1 << s, list(range(k - s)), list(range(k - s, k))
    out = list(range(k, k + w))
    words = [list(range(k + w + i * w, k + w + (i + 1) * w)) for i in range(B)]
    base = k + w + B * w
    work = list(range(base, base + len(hi) - 1))
    tmp = base + len(hi) - 1
    load = unary_iteration(hi, work, 1 << (k - s), lambda c, j: [
        ("CNOT", c, words[r][i]) for r in range(B) for i in range(w)
        if (j * B + r) < len(data) and data[j * B + r] >> (w - 1 - i) & 1])

    def cswaps(order):
        ops = []
        for lev in order:
            half = B >> (lev + 1)
            for r in range(half):
                for p, q in zip(words[r], words[r + half]):
                    ops += [("CNOT", p, q), ("AND", lo[lev], q, tmp), ("CNOT", tmp, p), ("AND_UNC", lo[lev], q, tmp),
                            ("CNOT", p, q)]
        return ops

    # One conditional swap: q <- p^q, p <- p ^ c(p^q), q <- p^q gives (p, q) swapped when c = 1.
    fwd = cswaps(range(s))
    undo = []
    for lev in reversed(range(s)):
        undo += cswaps([lev])  # a conditional swap is its own inverse; pairs within a level are disjoint
    return tmp + 1, load + fwd + [("CNOT", a, b) for a, b in zip(words[0], out)] + undo + load


def check_qrom(n, ops, data, k, w):
    """Exact truth-table check over every index: output, clean ancillas, no phase. Returns None or a reason."""
    j = np.arange(1 << k)
    bits = np.zeros((n, 1 << k), dtype=np.int64)
    for i in range(k):
        bits[i] = j >> (k - 1 - i) & 1
    want = bits.copy()
    d = np.array(list(data) + [0] * ((1 << k) - len(data)))
    for i in range(w):
        want[k + i] = d >> (w - 1 - i) & 1
    try:
        got, _, _, ph = extsim.track_classical(n, bits, ops)
    except (extsim.BranchError, ValueError) as e:
        return str(e)
    if (got[:k + w] != want[:k + w]).any():
        return "wrong table entry"
    if got[k + w:].any():
        return "work qubit not returned to 0"
    return "index-dependent phase" if ph.any() else None


def check_qrom_bitsets(n, ops, data, k, w):
    """check_qrom for large tables: each qubit's value over all 2^k indices is one 2^k-bit integer.

    Same verdicts; needs no phase gates. Exact, at 2^k bits of work per gate.
    """
    size = 1 << k
    full = (1 << size) - 1
    b = [0] * n
    for i in range(k):
        # Index bit i reads 1 on the upper half of each block of 2^(k - i) indices.
        half = 1 << (k - 1 - i)
        pattern, width = ((1 << half) - 1) << half, 2 * half
        while width < size:
            pattern |= pattern << width
            width *= 2
        b[i] = pattern
    index = b[:k]
    for i, (name, *qs) in enumerate(ops):
        if name == "X":
            b[qs[0]] ^= full
        elif name == "CNOT":
            b[qs[1]] ^= b[qs[0]]
        elif name == "AND":
            if b[qs[2]]:
                return f"op {i}: AND target {qs[2]} is not clean"
            b[qs[2]] = b[qs[0]] & b[qs[1]]
        elif name == "AND_UNC":
            if b[qs[2]] != b[qs[0]] & b[qs[1]]:
                return f"op {i}: qubit {qs[2]} is not {qs[0]} AND {qs[1]}"
            b[qs[2]] = 0
        else:
            return f"op {i}: {name} is not supported here"
    if b[:k] != index or any(b[k + w:]):
        return "index changed or work qubit not returned to 0"
    for i in range(w):
        column = bytearray(size // 8 or 1)
        for j, d in enumerate(data):
            if d >> (w - 1 - i) & 1:
                column[j >> 3] |= 1 << (j & 7)
        if b[k + i] != int.from_bytes(column, "little"):
            return "wrong table entry"
    return None


def _ry(q, theta, rz):
    return [("Sdg", q), ("H", q), *rz(theta, q), ("H", q), ("S", q)]


def prepare(amps, k, rz):
    """sum_j amps[j] |j> from |0^k> for real non-negative amps: a tree of multiplexed Ry, Gray-code CNOTs."""
    p = np.zeros(1 << k)
    p[:len(amps)] = np.square(amps)
    ops = []
    for lev in range(k):
        m = p.reshape(1 << lev, 2, -1).sum(axis=2)
        ang = 2 * np.arctan2(np.sqrt(m[:, 1]), np.sqrt(m[:, 0]))
        size = 1 << lev
        gray = [i ^ (i >> 1) for i in range(size)]
        co = [sum((-1) ** bin(j & g).count("1") * ang[j] for j in range(size)) / size for g in gray]
        for i, th in enumerate(co):
            ops += _ry(lev, th, rz)
            if size > 1:
                changed = gray[i] ^ gray[(i + 1) % size]
                ops.append(("CNOT", lev - 1 - (changed.bit_length() - 1), lev))
    return ops


def exact_rz(theta, q):
    return [("RZ", q, theta)] if abs(theta) > 1e-15 else []


def gridsynth_rz(delta):
    import baselines
    synth = baselines.GridSynth()
    return lambda theta, q: [(g, q) for g in synth.synthesize_rz(theta, delta)]


def select_pauli(terms, index, work, system):
    """sum_j |j><j| tensor sign(c_j) P_j: exact, no rotations. Y = i X Z, so a leaf applies Z, X, then S on c."""
    def leaf(c, j):
        p, coeff = terms[j]
        ops = [("CZ", c, system[i]) for i, ch in enumerate(p) if ch in "ZY"]
        ops += [("CNOT", c, system[i]) for i, ch in enumerate(p) if ch in "XY"]
        quarter = (p.count("Y") + (2 if coeff < 0 else 0)) % 4
        return ops + {0: [], 1: [("S", c)], 2: [("Z", c)], 3: [("Sdg", c)]}[quarter]
    return unary_iteration(index, work, len(terms), leaf)


def check_select(n, ops, terms, index, system):
    """Exact check of SELECT at any width: for each index, the Pauli and phase left on the system."""
    k, L = len(index), len(terms)
    bits = np.zeros((n, L), dtype=np.int64)
    for i, q in enumerate(index):
        bits[q] = np.arange(L) >> (k - 1 - i) & 1
    try:
        got, x, z, ph = extsim.track_classical(n, bits, ops, system)
    except (extsim.BranchError, ValueError) as e:
        return str(e)
    if (got != bits).any():
        return "index or work register changed"
    for j, (p, coeff) in enumerate(terms):
        for q, ch in zip(system, p):
            if (x[q, j], z[q, j]) != (int(ch in "XY"), int(ch in "ZY")):
                return f"term {j}: wrong Pauli"
        if ph[j] != (p.count("Y") + (2 if coeff < 0 else 0)) % 4:
            return f"term {j}: wrong phase"
    return None


def lcu(terms, n_sys, rz):
    """PREPARE, SELECT, PREPARE^dagger. Layout: k block, n_sys system, k - 1 work. Returns (n, k, alpha, prep, sel)."""
    k = max(2, math.ceil(math.log2(len(terms))))
    alpha = sum(abs(c) for _, c in terms)
    prep = prepare([math.sqrt(abs(c) / alpha) for _, c in terms], k, rz)
    system, work = list(range(k, k + n_sys)), list(range(k + n_sys, 2 * k + n_sys - 1))
    return 2 * k + n_sys - 1, k, alpha, prep, select_pauli(terms, list(range(k)), work, system)


def check_block_encoding(n, a_block, n_sys, ops, A, alpha, eps):
    """The proposed dense contract: ||alpha B - A|| <= eps, with leakage into dirty work states counted as error.

    The error is absolute, in the units of A. Judging ||B - A / alpha|| <= eps
    instead would let a large declared alpha make any circuit pass.
    """
    a_work = n - a_block - n_sys
    cols = np.arange(1 << n_sys) << a_work
    V = extsim.simulate(n, ops, inputs=cols)
    B = V[cols]  # block |0>, work |0>
    head = V[:1 << (n_sys + a_work)]  # block |0>, any work state
    dirty = np.ones(len(head), dtype=bool)
    dirty[cols] = False
    leak = float(np.linalg.norm(head[dirty], 2)) if a_work else 0.0
    # Every work state must be clean, whatever the block register reads.
    all_dirty = (np.arange(1 << n) & ((1 << a_work) - 1)) != 0
    work_leak = float(np.linalg.norm(V[all_dirty], 2)) if a_work else 0.0
    err = float(np.linalg.norm(alpha * B - A, 2))
    return {"error": err, "relative_error": err / alpha, "block_leakage": leak, "work_leakage": work_leak,
            "passed": err <= eps and alpha * work_leak <= eps}


def hamiltonian(terms, n_sys):
    return hamiltonian_matrix(n_sys, terms)
