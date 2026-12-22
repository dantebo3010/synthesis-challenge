"""What do the board's methods cost when they are tuned to a provable error bound instead of the exact error?

    uv run --frozen --group dev python spikes/error_bounds.py [<part of a task id> ...]

The bound is a sum: the product formula's commutator bound plus the error of
every synthesised rotation. For S(s) = e^{-isB_K} ... e^{-isB_1},

    S'(s) = -i F(s) S(s),   F <- e^{-isB_k} F e^{isB_k} + B_k   for k = 1..K,

so |S(t) - e^{-iHt}| <= integral of |F(s) - H|. Expanding each conjugation to
order P leaves F(s) = sum_{m<P} s^m X_m plus a Taylor remainder of at most
s^P sum_m |ad_{B_k}^{P-m} X_m| / (P-m)!, which needs nested commutators of the
terms and nothing else (the approach of Childs et al., arXiv:1912.08854).

Each norm is taken in two ways. "spectral" is the operator norm, which needs
the 2^n matrix. "pauli" is the sum of the absolute Pauli coefficients, which a
compiler can compute for a local Hamiltonian of any size.
"""

import json
import math
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "verify"), str(ROOT / "baselines"), str(ROOT / "spikes")]
import baselines  # noqa: E402
import hamming_weight  # noqa: E402
import verify  # noqa: E402
from hamiltonian import hamiltonian_matrix  # noqa: E402

P4 = 1 / (4 - 4 ** (1 / 3))
NORMS = ("spectral", "pauli")
SAMPLE = 60
GENERIC = [math.pi / 2 * (i * (math.sqrt(5) - 1) / 2 % 1) for i in range(1, SAMPLE + 1)]


def pauli_norm(M):
    """Sum of |Pauli coefficients| of M, by a Walsh-Hadamard transform of each X-type diagonal."""
    d = len(M)
    i = np.arange(d)
    A = M[i[None, :], i[None, :] ^ i[:, None]]
    h = 1
    while h < d:
        A = A.reshape(d, -1, 2, h)
        A = np.stack([A[:, :, 0] + A[:, :, 1], A[:, :, 0] - A[:, :, 1]], axis=2)
        h *= 2
    return float(np.abs(A).sum()) / d


def norms(M):
    """(spectral, pauli) norm of a Hermitian or anti-Hermitian matrix."""
    skew = np.abs(M + M.conj().T).max() < np.abs(M - M.conj().T).max()
    return np.array([np.abs(np.linalg.eigvalsh(1j * M if skew else M)[[0, -1]]).max(), pauli_norm(M)])


def distance_from_identity(V):
    """Spectral-norm distance of a 2x2 unitary from the identity, up to a phase.

    It equals sqrt(2 - |tr V|), which loses all its digits below about 1e-7. The traceless part does not.
    """
    s = min(1.0, np.linalg.norm(V - np.trace(V) / 2 * np.eye(2)) / math.sqrt(2))
    return float(s * math.sqrt(2 / (1 + math.sqrt(1 - s * s))))


class FormulaBound:
    """Bound on |S(t) - e^{-iHt}| for one step of a product formula, as polynomials in t."""

    def __init__(self, factors, H, orders):
        self.poly = {}  # P -> (norms of X_0 - H, X_1, ..., X_{P-1}; remainder), a row per power of s
        P = max(orders)
        X = [np.zeros_like(H)] + [None] * (P - 1)
        rem = {p: np.zeros(2) for p in orders}
        for B in factors:
            new = [None if x is None else x.copy() for x in X]
            for m, x in enumerate(X):
                if x is None or not x.any():
                    continue
                ad = x
                for q in range(1, P - m + 1):
                    ad = -1j * (B @ ad - ad @ B)
                    if m + q in rem:
                        rem[m + q] += norms(ad) / math.factorial(q)
                    if m + q < P:
                        term = ad / math.factorial(q)
                        new[m + q] = term if new[m + q] is None else new[m + q] + term
            new[0] = new[0] + B
            X = new
        X[0] = X[0] - H
        sizes = [np.zeros(2) if x is None else norms(x) for x in X]
        for p in orders:
            self.poly[p] = np.array([*sizes[:p], rem[p]])

    def __call__(self, t, steps=1):
        dt = t / steps
        return steps * np.min([sum(c * dt ** (m + 1) / (m + 1) for m, c in enumerate(rows))
                               for rows in self.poly.values()], axis=0)


def symmetric(parts, weight=1.0):
    """Second-order step: every part at half weight, there and back, with the last part whole."""
    head = [weight / 2 * p for p in parts[:-1]]
    return head + [weight * parts[-1]] + head[::-1]


def merged(factors, tags):
    out, last = [], None
    for f, tag in zip(factors, tags):
        if tag == last:
            out[-1] = out[-1] + f
        else:
            out.append(f)
        last = tag
    return out


def suzuki4(parts):
    tags = list(range(len(parts))) + list(range(len(parts) - 1))[::-1]
    w = [P4, P4, 1 - 4 * P4, P4, P4]
    return merged([f for x in w for f in symmetric(parts, x)], tags * 5)


# --- synthesis: T gates against realised error ---

class Rotations:
    """T gates and summed error for a list of rotation angles, synthesised one by one."""

    def __init__(self, angles, controlled=None, exact_t=0, extra=(), generic=False):
        """controlled: None, "two-words" (two gridsynth rotations) or "axis" (one word and its inverse).

        generic: SAMPLE fixed angles stand for all plain rotations, so that every step count shares their words.
        """
        self.generic = generic
        self.plain = [abs(a) for a in extra]
        self.exact_t, self.kind = exact_t, controlled
        if controlled == "two-words":
            self.plain += [abs(a) / 2 for a in angles for _ in range(2)]
            self.axis = []
        elif controlled == "axis":
            self.axis = [abs(a) for a in angles]
        else:
            self.plain += [abs(a) for a in angles]
            self.axis = []

    synth = baselines.GridSynth()
    search = None
    cache = {}

    @classmethod
    def word(cls, angle, precision):
        """(T gates, error) of one gridsynth rotation."""
        key = (round(angle, 10), precision)
        if key not in cls.cache:
            w = cls.synth.synthesize_rz(angle, precision)
            V = hamming_weight.matrix(w) @ np.diag(np.exp(np.array([0.5j, -0.5j]) * angle))
            cls.cache[key] = (sum(g in ("T", "Tdg") for g in w), distance_from_identity(V))
        return cls.cache[key]

    @classmethod
    def axis_word(cls, angle, precision):
        """(T gates, error) of the cheapest controlled rotation X V^dag Z V within the precision.

        Words are searched up to 26 T gates in V. Beyond that the count is an estimate, 2 log2(1/precision) - 1:
        over 36 searched words of random angle the mean was that, with a standard deviation of two gates.
        """
        cls.search = cls.search or hamming_weight.AxisWords(late=12)
        found = cls.cache.setdefault(("axis", round(angle, 10)), [])
        v = np.array([math.cos(angle / 2), -math.sin(angle / 2), 0.0])
        for t in range(8, 27):
            if t - 8 == len(found):
                found.append((2 * t, cls.search.search(v, t, 1)[0][0]))
            if found[t - 8][1] <= precision:
                return found[t - 8]
        return 2 * max(27, math.ceil(2 * math.log2(1 / precision) - 1)), precision

    def cost(self, precision):
        """(T gates, summed error) with every rotation within the precision.

        Of more than SAMPLE plain rotations, SAMPLE evenly spaced ones by angle (or the GENERIC ones) stand for all.
        """
        plain, scale = sorted(self.plain), 1.0
        if len(plain) > SAMPLE:
            scale = len(plain) / SAMPLE
            plain = [plain[int((i + 0.5) * scale)] for i in range(SAMPLE)] if not self.generic else GENERIC
        words, axis = [self.word(a, precision) for a in plain], [self.axis_word(a, precision) for a in self.axis]
        return (self.exact_t + round(scale * sum(t for t, _ in words)) + sum(t for t, _ in axis),
                scale * sum(e for _, e in words) + sum(e for _, e in axis))

    def within(self, budget):
        """Fewest T gates with summed error within the budget, on a grid of ten precisions a decade."""
        def at(k):
            return self.cost(10 ** (-k / 10))
        n = len(self.plain) + len(self.axis)
        k = round(-10 * math.log10(budget / (0.45 * n)))  # realised errors are about 0.4 of the precision
        if at(k)[1] <= budget:
            while at(k - 1)[1] <= budget:
                k -= 1
        else:
            while at(k)[1] > budget:
                k += 1
        return at(k)[0]


def tune_to_bound(trotter, rotations, eps, which, max_steps=400):
    """Cheapest (T, steps, trotter bound) with trotter(steps)[which] + summed rotation error <= eps."""
    best = (math.inf, None, None)
    first = next((r for r in range(1, max_steps) if trotter(r)[which] < 0.95 * eps), None)
    if first is None:
        return best
    r, worse = first, 0
    while worse < 3:  # past the optimum, more steps only add rotations
        b = trotter(r)[which]
        t = rotations(r).within(eps - b)
        worse = 0 if t < best[0] else worse + 1
        if t < best[0]:
            best = (t, r, b)
        r += max(1, first // 8)
    return best


# --- the methods ---

def terms_of(task):
    terms = [(p, float(c)) for p, c in task["terms"] if set(p) != {"I"}]
    once = baselines.conserved_single_qubit_terms(task)
    names = {p for p, _ in once}
    return [x for x in terms if x[0] not in names], once


def angles(group, t):
    return [2 * c * t for _, c in group]


def grouped(task, order, groups, once, controlled):
    """Suzuki formula of order 2 or 4 over commuting groups: (bound, rotations) as functions of the steps."""
    n, t = task["system_qubits"], task["t"]
    parts = [hamiltonian_matrix(n, g) for g in groups]
    H = sum(parts)
    bound = FormulaBound(symmetric(parts) if order == 2 else suzuki4(parts), H, (2, 3) if order == 2 else (4, 5))
    ident = [c for p, c in task["terms"] if set(p) == {"I"}] if task["controlled"] else []

    def rotations(r):
        w = [1.0] if order == 2 else [P4, P4, 1 - 4 * P4, P4, P4]
        seq = []
        m = len(groups)
        for x in w * r:
            for k in [*range(m), *reversed(range(m - 1))]:
                f = x / r * (1 if k == m - 1 else 0.5)
                if seq and seq[-1][0] == k:
                    seq[-1][1] += f
                else:
                    seq.append([k, f])
        rot = [a for k, f in seq for a in angles(groups[k], t * f)] + angles(once, t)
        return Rotations(rot, controlled if task["controlled"] else None, extra=[c * t for c in ident])
    return lambda r: bound(t, r), rotations


def splitting(task, A, B, a, b, first, rot_a, rot_b, exact_t, once, basis=()):
    """A two-part splitting with weights a and b, repeated r times. rot_a and rot_b are angles at weight 1."""
    t = task["t"]
    seq = [x for pair in zip(b, a) for x in ((B, pair[0], "B"), (A, pair[1], "A"))]
    if len(b) > len(a):
        seq.append((B, b[-1], "B"))
    bound = FormulaBound([w * M for M, w, _ in seq], A + B, (2, 3, 4, 5))
    ident = [c * t for p, c in task["terms"] if set(p) == {"I"}] if task["controlled"] else []
    kind = "axis" if task["controlled"] else None

    def rotations(r):
        out = []
        for _ in range(r):
            for _, w, tag in seq:
                out += [x * w / r for x in (rot_a if tag == "A" else rot_b)]
            out += list(basis)
        return Rotations([x for x in out if abs(x) > 1e-12] + once, kind, exact_t=exact_t * r, extra=ident)
    return lambda r: bound(t, r), rotations


def multirate_h4(task, thresholds, repeats=range(1, 9)):
    """Second-order steps for most terms, with the small ones once at the centre.

    One (bound, rotations) pair for each number of times the whole formula is repeated.
    """
    n = task["system_qubits"]
    terms, _ = terms_of(task)
    top = max(abs(c) for _, c in terms)
    lo, hi = thresholds
    big = baselines.commuting_groups([x for x in terms if abs(x[1]) > hi * top])
    if hi > lo:
        big += baselines.commuting_groups([x for x in terms if lo * top < abs(x[1]) <= hi * top])
    small = baselines.commuting_groups([x for x in terms if abs(x[1]) <= lo * top])
    B, S = ([hamiltonian_matrix(n, g) for g in gs] for gs in (big, small))
    outer = FormulaBound(symmetric([sum(B), sum(S)]), sum(B) + sum(S), (2, 3))
    inner = FormulaBound(symmetric(B), sum(B), (2, 3))
    centre = FormulaBound(symmetric(S), sum(S), (2, 3))

    def repeated(q):
        t = task["t"] / q

        def rotations(r):
            """r steps of the large terms in each repeat."""
            once = [x for g in small[:-1] for x in angles(g, t / 2) * 2] + angles(small[-1], t)
            for _ in range(r):
                once += [x for g in big[1:-1] for x in angles(g, t / r / 2) * 2] + angles(big[-1], t / r)
            seams = q * r - 1  # neighbouring halves of the first group merge
            return Rotations(once * q + angles(big[0], t / r) * seams + angles(big[0], t / r / 2) * 2, generic=True)
        return lambda r: q * (outer(t) + inner(t, r) + centre(t)), rotations
    return [repeated(q) for q in repeats]


def two_part(task):
    """(hopping matrix, on-site matrix, on-site terms) of a Hubbard task."""
    terms, once = terms_of(task)
    n = task["system_qubits"]
    site = [x for x in terms if set(x[0]) <= {"I", "Z"}]
    hop = [x for x in terms if x not in site]
    return hamiltonian_matrix(n, hop), hamiltonian_matrix(n, site), hop, site, once


def split_hopping(hop):
    """Hopping terms in two commuting parts."""
    return baselines.commuting_groups(hop)


# --- the methods on the board ---

PHI = (1 + math.sqrt(5)) / 2


def rotated_lih(task, degrees=3.2782):
    """LiH after the (0, 2) and (1, 3) orbital rotation: (diagonal terms, off-diagonal terms)."""
    n = task["system_qubits"]
    H = hamiltonian_matrix(n, [(p, c) for p, c in task["terms"] if set(p) != {"I"}])
    best = None
    for s in (1, -1):
        g = hamiltonian_matrix(n, [("XZYIIIII", 0.5), ("YZXIIIII", -0.5), ("IXZYIIII", 0.5), ("IYZXIIII", -0.5)])
        w, V = np.linalg.eigh(g)
        U = (V * np.exp(-1j * s * math.radians(degrees) * w)) @ V.conj().T
        terms = pauli_terms(U @ H @ U.conj().T, n)
        if best is None or len(terms) < len(best):
            best = terms
    return [x for x in best if set(x[0]) <= {"I", "Z"}], [x for x in best if not set(x[0]) <= {"I", "Z"}]


def pauli_terms(M, n, cut=1e-4):
    """[(Pauli string, coefficient)] of a Hermitian matrix, without the identity and terms below the cut."""
    d, out = 1 << n, []
    i = np.arange(d)
    for x in range(d):
        v = M[i ^ x, i]
        h = 1
        while h < d:
            v = v.reshape(-1, 2, h)
            v = np.stack([v[:, 0] + v[:, 1], v[:, 0] - v[:, 1]], axis=1).reshape(-1)
            h *= 2
        for z in np.flatnonzero(np.abs(v) > cut * d):
            if x or z:
                p = "".join("IZXY"[(z >> (n - 1 - q) & 1) + 2 * (x >> (n - 1 - q) & 1)] for q in range(n))
                out.append((p, float((v[z] * (-1j) ** p.count("Y")).real) / d))
    return out


def lih_orbital(task):
    """Orbital rotation, then half the diagonal, the off-diagonal groups once, and the other half."""
    n, t = task["system_qubits"], task["t"]
    diag, off = rotated_lih(task)
    groups = baselines.commuting_groups(off)
    parts = [hamiltonian_matrix(n, g) for g in groups]
    D = hamiltonian_matrix(n, diag)
    bound = FormulaBound([D / 2, *parts, D / 2], D + sum(parts), (1, 2, 3))
    sym = FormulaBound(symmetric([*parts, D]), D + sum(parts), (2, 3))
    ident = [c * t for p, c in task["terms"] if set(p) == {"I"}]

    def one_sweep(r):
        rot = angles(diag, t / r / 2) * 2 + angles(diag, t / r) * (r - 1) + angles(off, t / r) * r
        return Rotations(rot, "axis", exact_t=168, extra=ident)

    def two_sweeps(r):
        rot = angles(diag, t / r) * r + [x for g in groups[1:] for x in angles(g, t / r / 2)] * 2 * r
        rot += angles(groups[0], t / r) * (r - 1) + angles(groups[0], t / r / 2) * 2
        return Rotations(rot, "axis", exact_t=168, extra=ident)
    return [(lambda r: bound(t, r), one_sweep), (lambda r: sym(t, r), two_sweeps)]


def methods(task):
    """[(entry, its steps, its precision or None, [(bound, rotations), ...])]: the first pair is the entry's own formula."""
    def recipe(sid):
        r = json.loads((ROOT / "submissions" / sid / "submission.json").read_text())["recipe"]
        return sid, r["steps"], r["rotation_precision"]
    terms, once = terms_of(task)
    tid, groups, two = task["id"], baselines.commuting_groups(terms), "two-words"
    if "h4-chain" in tid:
        return [(*recipe("baseline-h4-chain-8q-multirate"), multirate_h4(task, (0.03, 0.03))),
                # h4-chain-8q-multirate-error-budget uses the same formula as this entry.
                ("h4-chain-8q-diagonalised-groups", 4, 1.0285064775906258e-5,
                 multirate_h4(task, (0.025, 0.07)))]
    if "lih" in tid:
        return [(*recipe("baseline-lih-8q-commuting-groups"), [grouped(task, 2, groups, once, two)]),
                ("lih-8q-diagonalised-groups", 1, 1.8125950149515968e-5, [grouped(task, 2, groups[::-1], once, two)]),
                ("lih-8q-orbrot-duhamel-mitm", 1, None, lih_orbital(task))]
    if "heisenberg" in tid:
        s4 = grouped(task, 4, [groups[1], groups[2], groups[0]], once, None)
        return [(*recipe("baseline-heisenberg-10q-commuting-groups"), [grouped(task, 2, groups, once, None)]),
                ("heisenberg-10q-suzuki4-diagonalised", 1, 2.7450878403820747e-5, [s4])]
    A, B, hop, site, _ = two_part(task)
    g, t, conserved = split_hopping(hop), task["t"], angles(once, task["t"])
    ring = "2x2" in tid
    out = [(*recipe("baseline-hubbard-" + ("2x2" if ring else "1x4") + "-8q-commuting-groups"),
            [grouped(task, 2, groups, once, two)]),
           ("hubbard-" + ("2x2" if ring else "1x4") + "-8q-suzuki4-diagonalised", 1,
            3.722209226034569e-5 if ring else 3.619043056252011e-5,
            [grouped(task, 4, [g[0], site, g[1]], once, two)])]
    s4_a = [P4, P4, 1 - 4 * P4, P4, P4]
    s4_b = [P4 / 2, P4, (1 - 3 * P4) / 2, (1 - 3 * P4) / 2, P4, P4 / 2]
    if ring:
        a, b = [0.429157, -0.064725, 0.464995, 0.170573], [0.103074, -0.285527, 0.771413, 0.411041]
        rot = dict(first="B", rot_a=[2 * t] * 4, rot_b=[t] * 4, once=conserved)
        pairs = [splitting(task, A, B, a, b, exact_t=64, **rot), splitting(task, A, B, s4_a, s4_b, exact_t=80, **rot)]
        return out + [("hubbard-2x2-8q-ffft-splitting-word-choice", 1, None, pairs)]
    a, b = [0.6180340, -0.0797359, 0.4617019], [0.1769787, -0.3153185, 0.9626182, 0.1757216]
    modes = [t * (e - z) for e, z in ((PHI, PHI), (1 / PHI, PHI), (-1 / PHI, PHI), (-PHI, PHI))] * 2
    rot = dict(first="B", rot_a=modes, rot_b=[t] * 4, once=[])
    givens = [2 * math.atan(2) / 2] * 4
    pairs = [splitting(task, A, B, a, b, exact_t=48, basis=givens * 6, **rot),
             splitting(task, A, B, s4_a, s4_b, exact_t=80, basis=givens * 10, **rot)]
    return out + [("hubbard-1x4-8q-dst-splitting-mitm", 1, None, pairs)]


def main(argv):
    suite = verify.load_suite()
    for tid in [t["id"] for t in suite["tasks"] if t["role"] == "scored"]:
        if argv and not any(a in tid for a in argv):
            continue
        task, _ = verify.load_task(tid)
        eps = task["epsilon"]
        for sid, steps, precision, pairs in methods(task):
            c = verify.parse_circuit_text((ROOT / "submissions" / sid / verify.CIRCUIT_FILE).read_bytes())
            now = sum(g[0] in ("T", "Tdg") for g in c["gates"])
            b = pairs[0][0](steps)
            line = (f"{sid}: T-count {now:,}; formula bound / epsilon {b[0] / eps:.2f} spectral, "
                    f"{b[1] / eps:.2f} pauli")
            if precision:
                line += f"; sum of rotation errors / epsilon {pairs[0][1](steps).cost(precision)[1] / eps:.2f}"
            print(line, flush=True)
            for which, name in enumerate(NORMS):
                tuned = [tune_to_bound(bound, rot, eps, which) for bound, rot in pairs]
                k = min(range(len(tuned)), key=lambda i: tuned[i][0])
                t, r, tb = tuned[k]
                print(f"    tuned to the {name} bound: T-count {t:,} ({t / now:.2f}x), {r} steps, formula {k + 1}, "
                      f"formula's share {tb / eps:.2f}" if r else f"    {name}: no step count fits", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
