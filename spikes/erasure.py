"""Erase a whole register by measurement: the lookup of Berry et al. (arXiv:1902.02134, appendices B and C).

Two operations are added to the classical gates of `oracles.check_qrom_bitsets`:

  ("MX", q)                      measure q in the X basis and reset it; outcomes are numbered 0, 1, ...
  ("Z_IF", a, outcomes)          apply Z(a) if the parity of the named outcomes is 1
  ("CZ_IF", a, b, outcomes)      apply CZ(a, b) if the parity of the named outcomes is 1

`outcomes` is an integer whose bit i names outcome i.

The check. With the index j in a basis state every other qubit holds a function
of j. Measuring a qubit that holds f(j) gives either outcome with probability
1/2 and, on outcome m, leaves the factor (-1)^(m f(j)). A conditioned Z or CZ
adds (-1)^(parity(outcomes) g(j)). No value ever depends on an outcome, so the
phase of branch m is (-1)^(p0(j) + sum_i m_i p_i(j)). Every branch acts as the
lookup, up to a global sign, exactly when p0 and each p_i are constant in j.
Those are n_outcomes + 1 conditions on one bit matrix, not 2^n_outcomes branches.

A conditioned X or CNOT would make values depend on outcomes. It is refused.
"""

import math
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import oracles  # noqa: E402


def _index_bits(k):
    """The value of each index bit over all 2^k indices, as one 2^k-bit integer per bit."""
    size, out = 1 << k, []
    for i in range(k):
        half = 1 << (k - 1 - i)
        pattern, width = ((1 << half) - 1) << half, 2 * half
        while width < size:
            pattern |= pattern << width
            width *= 2
        out.append(pattern)
    return out


def _support(v, size):
    if v.bit_count() == 1:
        return np.array([v.bit_length() - 1])
    raw = np.frombuffer(v.to_bytes(max(1, size // 8), "little"), dtype=np.uint8)
    return np.flatnonzero(np.unpackbits(raw, bitorder="little", count=size))


def check(n, ops, k, inputs, outputs):
    """Exact check over every index. Returns None or a reason.

    `inputs` and `outputs` map a qubit to its value as a function of the index:
    a sequence of 2^k bits. The k index qubits come first; any qubit that is not
    named starts, and must end, at 0.
    """
    size = 1 << k
    full = (1 << size) - 1

    def pack(bits):
        return int.from_bytes(np.packbits(np.asarray(bits, dtype=np.uint8), bitorder="little").tobytes(), "little")

    b = _index_bits(k) + [0] * (n - k)
    index = b[:k]
    for q, bits in inputs.items():
        b[q] = pack(bits)
    n_out = sum(op[0] == "MX" for op in ops)
    width = max(1, (n_out + 7) // 8)
    phase = np.zeros((size, width), dtype=np.uint8)  # row j, bit i: p_i(j)
    p0, seen = 0, 0
    for i, op in enumerate(ops):
        name = op[0]
        if name == "X":
            b[op[1]] ^= full
        elif name == "CNOT":
            b[op[2]] ^= b[op[1]]
        elif name == "Z":
            p0 ^= b[op[1]]
        elif name == "CZ":
            p0 ^= b[op[1]] & b[op[2]]
        elif name == "AND":
            if b[op[3]]:
                return f"op {i}: AND target {op[3]} is not clean"
            b[op[3]] = b[op[1]] & b[op[2]]
        elif name == "AND_UNC":
            if b[op[3]] != b[op[1]] & b[op[2]]:
                return f"op {i}: qubit {op[3]} is not {op[1]} AND {op[2]}"
            b[op[3]] = 0
        elif name == "MX":
            if op[1] < k:
                return f"op {i}: index qubit {op[1]} is measured"
            if b[op[1]]:
                phase[_support(b[op[1]], size), seen >> 3] ^= 1 << (seen & 7)
            b[op[1]] = 0
            seen += 1
        elif name in ("Z_IF", "CZ_IF"):
            if op[-1] >> seen:
                return f"op {i}: uses an outcome before it is measured"
            v = b[op[1]] if name == "Z_IF" else b[op[1]] & b[op[2]]
            if v and op[-1]:
                phase[_support(v, size)] ^= np.frombuffer(op[-1].to_bytes(width, "little"), dtype=np.uint8)
        else:
            return f"op {i}: {name} is not supported here"
    if b[:k] != index:
        return "index changed"
    want = {q: pack(bits) for q, bits in outputs.items()}
    if any(b[q] != v for q, v in want.items()):
        return "wrong table entry"
    if any(b[q] for q in range(k, n) if q not in want):
        return "work qubit not returned to 0"
    if p0 not in (0, full):
        return "index-dependent phase"
    if (phase != phase[0]).any():
        return "index-dependent phase on some outcomes"
    return None


def unary(bits, reg):
    """One-hot encoding of `bits` (most significant first) in clean `reg`, 2^s - 2 ANDs. Returns (ops, inverse ops)."""
    b0 = bits[-1]
    ops = [("CNOT", b0, reg[1]), ("CNOT", b0, reg[0]), ("X", reg[0])]
    undo = [("X", reg[0]), ("CNOT", b0, reg[0]), ("CNOT", b0, reg[1])]
    size = 2
    for b in reversed(bits[:-1]):
        for r in range(size):
            step = [("AND", b, reg[r], reg[r + size]), ("CNOT", reg[r + size], reg[r])]
            ops += step
            undo = [("CNOT", reg[r + size], reg[r]), ("AND_UNC", b, reg[r], reg[r + size])] + undo
        size *= 2
    return ops, undo


def erase(qubits, values, k, s, free, first_outcome=0):
    """Clear `qubits`, which hold values[j] (bit i for qubits[i]), with a fixup table in blocks of 2^s.

    Costs about ceil(d / 2^s) + 2^s ANDs, whatever the number of qubits.
    """
    B, hi, lo = 1 << s, list(range(k - s)), list(range(k - s, k))
    reg, work = free[:B], free[B:B + len(hi) - 1]
    encode, decode = unary(lo, reg)

    def leaf(c, j):
        return [("CZ_IF", c, reg[r], values[j * B + r] << first_outcome)
                for r in range(B) if j * B + r < len(values) and values[j * B + r]]
    return ([("MX", q) for q in qubits] + encode
            + oracles.unary_iteration(hi, work, math.ceil(len(values) / B), leaf) + decode)


def lookup(data, k, w, s, s_erase):
    """|j>|0> -> |j>|data[j]> with every work qubit cleared. Layout: k index, w output, work. Returns (n, ops).

    Loads blocks of 2^s words, swaps the wanted one to the front, and erases the
    other 2^s - 1 words by measurement.
    """
    B, hi, lo = 1 << s, list(range(k - s)), list(range(k - s, k))
    words = [list(range(k + r * w, k + (r + 1) * w)) for r in range(B)]  # word 0 is the output
    base = k + B * w
    free = list(range(base, base + max(len(hi), (1 << s_erase) + k - s_erase - 1)))
    tmp = free[0]
    ops = oracles.unary_iteration(hi, free, math.ceil(len(data) / B), lambda c, j: [
        ("CNOT", c, words[r][i]) for r in range(B) if j * B + r < len(data)
        for i in range(w) if data[j * B + r] >> (w - 1 - i) & 1])
    for lev in range(s):
        half = B >> (lev + 1)
        for r in range(half):
            for p, q in zip(words[r], words[r + half]):
                ops += [("CNOT", p, q), ("AND", lo[lev], q, tmp), ("CNOT", tmp, p), ("AND_UNC", lo[lev], q, tmp),
                        ("CNOT", p, q)]
    # What the swaps leave in words 1, 2, ... for each index: known from the table, so its phase can be fixed.
    junk = []
    for j in range(math.ceil(len(data) / B) * B):
        block = [data[x] if x < len(data) else 0 for x in range(j - j % B, j - j % B + B)]
        for lev in range(s):
            half = B >> (lev + 1)
            if j >> (s - 1 - lev) & 1:
                block[:2 * half] = block[half:2 * half] + block[:half]
        junk.append(sum(int(format(v, f"0{w}b")[::-1], 2) << (r * w) for r, v in enumerate(block[1:])))
    ops += erase([q for word in words[1:] for q in word], junk, k, s_erase, free)
    return base + len(free), ops


def register(data, k, w):
    """{qubit: bits over the index} for data[j] in the output register of `lookup`."""
    d = np.zeros(1 << k, dtype=np.int64)
    d[:len(data)] = data
    return {k + i: d >> (w - 1 - i) & 1 for i in range(w)}


def lookup_erasure(data, k, w, s):
    """|j>|data[j]> -> |j>|0>. Returns (n, ops)."""
    values = [int(format(v, f"0{w}b")[::-1], 2) for v in data]
    free = list(range(k + w, k + w + (1 << s) + k - s - 1))
    return k + w + len(free), erase(list(range(k, k + w)), values, k, s, free)


def ands(ops):
    return sum(op[0] == "AND" for op in ops)


def published(d, w, k):
    """Toffolis from the paper with clean ancillas: (compute, theorem 2; erase, theorem 3)."""
    return math.ceil(d / k) + w * (k - 1), math.ceil(d / k) + k


if __name__ == "__main__":
    import resource
    import time

    d, k, w = 101_475, 17, 32
    rng = np.random.default_rng(55)
    data = [int(x) for x in rng.integers(0, 1 << w, d)]
    best = min(published(d, w, 1 << s)[0] for s in range(1, 12)), min(published(d, w, 1 << s)[1] for s in range(1, 12))
    print(f"published, best power of two: compute {best[0]}, erase {best[1]}")
    jobs = {"compute": (lambda: lookup(data, k, w, 6, 8), {}, register(data, k, w)),
            "erase": (lambda: lookup_erasure(data, k, w, 8), register(data, k, w), {})}
    for name, (build, start, end) in jobs.items():
        n, ops = build()
        t0 = time.perf_counter()
        verdict = check(n, ops, k, start, end)
        dt = time.perf_counter() - t0
        i = next(i for i, op in enumerate(ops) if op[0] == "CZ_IF" and i > len(ops) // 2)
        broken = check(n, [*ops[:i], (*ops[i][:-1], ops[i][-1] ^ 1), *ops[i + 1:]], k, start, end)
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1 << 20 if sys.platform == "darwin" else 1 << 10)
        print(f"{name}: {n} qubits, {ands(ops)} ANDs, {sum(o[0] == 'MX' for o in ops)} register measurements, "
              f"{len(ops)} ops, checked in {dt:.1f} s, peak {peak:.0f} MB: {verdict or 'pass'}; "
              f"one fixup bit flipped: {broken}", flush=True)
