"""Hamming-weight phasing on the frontier Hubbard circuits: three equal rotations become two, for one ancilla.

    uv run --frozen --group dev python spikes/hamming_weight.py 1x4 [--ancillas 2] [--seconds 60] [--seed 0] [--out gates.json]
    uv run --frozen --group dev python spikes/hamming_weight.py 2x2 [--ancillas 2] [--seconds 60] [--seed 0] [--out gates.json]

For bits a, b, c with a + b + c = s + 2k, Rz(x) on each of a, b and c equals
Rz(x) on s and Rz(2x) on k (Kivlichan et al., arXiv:1902.10673). One full
adder computes s in place and k into a clean ancilla. It has one logical AND
(Gidney, arXiv:1709.06648): 4 T, and 4 T again to undo it, because v0.1 has no
measurement. The rotation it saves costs 30 to 50 T.

The script reads a merged circuit, replaces three of the four equal rotations in
each layer, reuses the merged words for x, and chooses new words for 2x
by the exact error of the whole circuit. The layers take the ancillas in turn, and the error includes
what each layer leaves in them.
"""

import argparse
import json
import math
import pathlib
import sys
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "verify"), str(ROOT / "baselines")]
import baselines  # noqa: E402
import verify  # noqa: E402

T_GATES = ("T", "Tdg")
INV = baselines.INV_1Q


def inverse(gates):
    return [[INV.get(g[0], g[0]), *g[1:]] for g in reversed(gates)]


def logical_and(a, b, k):
    """|a, b, 0> -> |a, b, a AND b>, with 4 T gates."""
    return [["H", k], ["T", k], ["CNOT", a, k], ["CNOT", b, k], ["CNOT", k, a], ["CNOT", k, b],
            ["Tdg", a], ["Tdg", b], ["T", k], ["CNOT", k, a], ["CNOT", k, b], ["H", k], ["S", k]]


def full_adder(a, b, c, k):
    """|a, b, c, 0> -> |a^c, b^c, a^b^c, majority>, with 4 T gates."""
    return [["CNOT", c, a], ["CNOT", c, b], *logical_and(a, b, k), ["CNOT", c, k], ["CNOT", a, c], ["CNOT", b, c]]


def matrix(names):
    U = np.eye(2, dtype=complex)
    for g in names:
        U = verify.G1Q[g] @ U
    return U


def t_count(gates):
    return sum(g[0] in T_GATES for g in gates)


# --- words V with V^dag Z V close to a given equatorial axis, for controlled rotations ---

AXIS = {"x": (("H",), ("H",)), "y": (("Sdg", "H"), ("H", "S")), "z": ((), ())}
PAULIS = [np.array(m, dtype=complex) for m in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])]


def adjoint(names):
    """The matrix of v -> v', where U^dag (v.sigma) U = v'.sigma."""
    U = matrix(names)
    return np.array([[np.trace(P @ U.conj().T @ Q @ U).real / 2 for Q in PAULIS] for P in PAULIS])


STEP = {a: (*pre, "T", *post) for a, (pre, post) in AXIS.items()}
STEP_R = {a: adjoint(w) for a, w in STEP.items()}


def cliffords():
    seen, queue = {}, [()]
    while queue:
        w = queue.pop(0)
        key = tuple(np.rint(adjoint(w)).astype(int).ravel())
        if key not in seen:
            seen[key] = w
            queue += [w + (g,) for g in ("H", "S")]
    return list(seen.values())


def tree(depth, start):
    """[(vectors, axis strings)] per number of T gates: `start` moved by quarter-turn roots about changing axes."""
    levels = [(start[None, :], [""])]
    for _ in range(depth):
        V, names = levels[-1]
        vs, ns = [], []
        for a, R in STEP_R.items():
            keep = [i for i, s in enumerate(names) if not s or s[-1] != a]
            vs.append(V[keep] @ R.T)
            ns += [names[i] + a for i in keep]
        levels.append((np.concatenate(vs), ns))
    return levels


class AxisWords:
    """Meet-in-the-middle search for V = (early gates), Clifford, (late gates) with a given T-count."""

    def __init__(self, late=11):
        from scipy.spatial import cKDTree
        self.cliff = cliffords()
        self.CR = [adjoint(w) for w in self.cliff]
        self.late = tree(late, np.array([0.0, 0, 1]))
        self.trees = {}
        self.early = [(np.eye(3)[None], [""])]
        self.KD = cKDTree

    def _tree(self, m):
        if m not in self.trees:
            V = self.late[m][0]
            self.trees[m] = self.KD(np.concatenate([V @ R.T for R in self.CR]))
        return self.trees[m]

    def _early(self, m):
        """(rotations, axis strings) of every early sequence with m T gates.

        They act last on Z, so each is undone on the wanted axis, the last in time first.
        """
        while len(self.early) <= m:
            turns, names = self.early[-1]
            rs, ns = [], []
            for a, R in STEP_R.items():
                keep = [i for i, s in enumerate(names) if not s or s[-1] != a]
                rs.append(turns[keep] @ R)
                ns += [names[i] + a for i in keep]
            self.early.append((np.concatenate(rs), ns))
        return self.early[m]

    def search(self, axis, t, count):
        """The `count` best words with t T gates: [(distance of the axes, gate names)]."""
        m = min(t, len(self.late) - 1)
        turns, names = self._early(t - m)
        pulled = np.einsum("i,kij->kj", axis, turns)
        d, j = self._tree(m).query(pulled, k=2)
        size, out, seen = len(self.late[m][0]), [], set()
        for flat in np.argsort(d, axis=None)[:40 * count]:
            i, r = np.unravel_index(flat, d.shape)
            c, l = divmod(int(j[i, r]), size)
            # late string: its first axis acted first on Z, so it is last in time
            word = [g for a in names[i] for g in STEP[a]] + list(self.cliff[c])
            word += [g for a in reversed(self.late[m][1][l]) for g in STEP[a]]
            U = matrix(word)
            key = tuple(np.round((U.conj().T @ PAULIS[2] @ U).ravel(), 9))
            if key not in seen:
                seen.add(key)
                out.append((float(d[i, r]), baselines.simplify_1q(word)))
            if len(out) == count:
                break
        return out


def controlled_pool(angle, search, t_range):
    """Controlled Rz(angle) on "q" as [(T-count, gates)]: X V^dag Z V on |1>, exactly the identity on |0>."""
    out = []
    axis = np.array([math.cos(-angle / 2), math.sin(-angle / 2), 0.0])
    for t in t_range:
        for d, V in search.search(axis, t, 3):
            word = [[g, "q"] for g in V]
            if t_count(word) != t or d > 4e-3:
                continue
            word += [["CZ", 0, "q"]] + inverse(word) + [["CNOT", 0, "q"]]
            for c in ([], [["S", "q"]], [["Z", "q"]], [["Sdg", "q"]]):
                out.append((2 * t, c + word + inverse(c)))
    return out


def plain_pool(angle, synth):
    """Rz(angle) on "q" as [(T-count, gates)], from gridsynth at many precisions and slightly shifted angles."""
    seen = {}
    for x in np.linspace(-4.4, -2.2, 17):
        for shift in (0, 3e-4):
            for sign in (1, -1):
                w = synth.synthesize_rz(sign * (angle + shift), 10.0 ** x)
                w = w if sign == 1 else ("X", *w, "X")
                for c in ((), ("S",), ("Z",), ("Sdg",)):
                    g = baselines.simplify_1q((*c, *w, *(INV[y] for y in reversed(c))))
                    seen.setdefault(g, (sum(y in T_GATES for y in g), [[y, "q"] for y in g]))
    return list(seen.values())


# --- the merged circuits and their layers of four equal rotations ---

def relabel(gates, names):
    return [[g[0], *(names.get(q, q) for q in g[1:])] for g in gates]


def side_by_side(words):
    """Interleave words that share only a control, so that they run in parallel: the T-depth counter reads gate order."""
    stages = []
    for w in words:
        s = 0
        for g in w:
            if len(stages) <= s:
                stages.append([])
            stages[s].append(g)
            s += len(g) == 3
    return [g for s in stages for g in s]


def isometry(n, m, gates):
    return verify.simulate_isometry(n, m, [(g[0], tuple(g[1:])) for g in gates])[0]


def segments_1x4(gates):
    """On-site layers: a controlled rotation on qubits 2, 4, 6 and 8, each between the two CNOTs of its pair."""
    found = {q: [] for q in (2, 4, 6, 8)}
    for q in found:
        ends = [i for i, g in enumerate(gates) if g == ["CNOT", q - 1, q]]
        for i, j in zip(ends, ends[1:]):
            where = [m for m in range(i + 1, j) if q in gates[m][1:]]
            if t_count([gates[m] for m in where]) > 5 and all(set(gates[m][1:]) <= {0, q} for m in where):
                found[q].append(where)
    return [[dict(zip(found, group))] for group in zip(*found.values())]


def segments_2x2(gates):
    """Every rotation: 8 + 4 + 4 + 4 + 4 + 4 + 8 + 4 single-qubit runs, in groups of four with one angle up to sign."""
    where, last = [], {}
    for i, g in enumerate(gates):
        if len(g) == 2:
            last.setdefault(g[1], []).append(i)
        if len(g) == 3 or i == len(gates) - 1:
            for q in (g[1:] if len(g) == 3 else list(last)):
                run = last.pop(q, [])
                if t_count([gates[m] for m in run]) > 5:
                    where.append((q, run))
    where.sort(key=lambda r: r[1][0])
    blocks = []
    for size in (8, 4, 4, 4, 4, 4, 8, 4):
        block, where = dict(where[:size]), where[size:]
        blocks.append([block] if size == 4 else [{q: block[q] for q in side} for side in ((0, 2, 4, 6), (1, 3, 5, 7))])
    assert not where, "a rotation was left out"
    return blocks


class Layer:
    """Four rotations of one angle x up to sign, next to each other at gates[start:stop]."""

    def __init__(self, words, start, stop, control):
        self.words, self.start, self.stop = words, start, stop
        self.angles = {}
        for q, w in words.items():
            V = isometry(2, 2, relabel(w, {q: 1}))
            V = V[2:, 2:] if control else V[:2, :2]
            self.angles[q] = np.angle(V[1, 1] / V[0, 0])
        self.sign = {q: 1 if a > 0 else -1 for q, a in self.angles.items()}
        self.angle = float(np.mean(np.abs(list(self.angles.values()))))


class Rebuild:
    """The merged circuit with three of every four equal rotations phased together.

    With a control, only the |1> block is tracked: every controlled rotation is
    exactly the identity on |0>.
    """

    def __init__(self, sid, segments):
        c = verify.parse_circuit_text((ROOT / "submissions" / sid / verify.CIRCUIT_FILE).read_bytes())
        self.task, _ = verify.load_task(c["task_id"])
        self.n, self.sys = self.task["target_qubits"], self.task["system_qubits"]
        self.ctrl = self.n - self.sys
        self.synth = baselines.GridSynth()
        self._line_up([[g[0], *g[1:]] for g in c["gates"]], segments)
        self.zero, self.between, cut = 1, [], 0
        for L in self.layers:
            self.between.append(self._block(self.gates[cut:L.start]))
            cut = L.stop
        self.between.append(self._block(self.gates[cut:]))
        self.U = verify.target_unitary(self.task)[-(1 << self.sys):, -(1 << self.sys):]
        self.choice = [None] * len(self.layers)  # (order a, b, c, rest; words for x on c, x on rest, 2x on k)
        self.eff = [None] * len(self.layers)

    def _line_up(self, gates, segments):
        """Reorder commuting gates so that each layer's rotations sit next to each other."""
        self.gates, self.layers, cut = [], [], 0
        for block in segments(gates):
            inside = {i: q for group in block for q, where in group.items() for i in where}
            first = {q: where[0] for group in block for q, where in group.items()}
            after, tainted = [], set()
            self.gates += gates[cut:min(inside)]
            for i in range(min(inside), max(inside) + 1):
                g = gates[i]
                if i in inside:
                    continue
                if any(q in tainted or first.get(q, i) < i for q in g[1:]):
                    after.append(g)
                    tainted |= set(g[1:])
                else:
                    self.gates.append(g)
            for group in block:
                start, words = len(self.gates), {q: [gates[i] for i in where] for q, where in group.items()}
                self.gates += side_by_side(words.values())
                self.layers.append(Layer(words, start, len(self.gates), self.ctrl))
            self.gates += after
            cut = max(inside) + 1
        self.gates += gates[cut:]

    def _block(self, gates):
        V = isometry(self.n, self.n, gates)
        if self.ctrl:
            self.zero = self.zero * V[0, 0]
        return V[-(1 << self.sys):, -(1 << self.sys):]

    def merged_effect(self, i, order):
        """Action of layer i of the merged circuit on the four qubits in this order."""
        E = np.eye(1)
        for q in order:
            V = isometry(2, 2, relabel(self.layers[i].words[q], {q: 1}))
            E = np.kron(E, V[2:, 2:] if self.ctrl else V[:2, :2])
        return E

    def layer_gates(self, i, choice, k):
        """Flip the negative angles, add, rotate, undo."""
        sign = self.layers[i].sign
        (a, b, c, rest), on_c, on_rest, on_k = choice
        flip = [["X", q] for q in (a, b, c, rest) if sign[q] < 0]
        add = full_adder(a, b, c, k)
        return flip + add + side_by_side([relabel(on_rest, {"q": rest}), relabel(on_c, {"q": c}),
                                          relabel(on_k, {"q": k})]) + inverse(add) + flip

    def effect(self, i, choice):
        """(action on the four qubits and the ancilla, choice), with the |1> block's sign corrected."""
        order = choice[0]
        names = {q: j + 1 for j, q in enumerate(order)}
        local = isometry(6, 6, relabel(self.layer_gates(i, choice, "k"), {**names, "k": 5}))
        E = local[32:, 32:] if self.ctrl else local[:32, :32]
        if self.ctrl and np.vdot(self.merged_effect(i, order), E[::2, ::2]).real < 0:
            return -E, (*choice[:3], choice[3] + [["Z", 0]])
        return E, choice

    def apply(self, i, E, M):
        """Layer i's action E on the rows of M, indexed by the system and then the ancillas."""
        n = self.sys + self.anc
        axes = [q - self.ctrl for q in self.choice[i][0]] + [self.sys + i % self.anc]
        T = np.tensordot(E.reshape([2] * 10), M.reshape([2] * n + [-1]), axes=(range(5, 10), axes))
        return np.moveaxis(T, range(5), axes).reshape(M.shape)

    def on_system(self, B, M):
        return (B @ M.reshape(len(B), -1)).reshape(M.shape)

    def context(self, i):
        """(L, R) such that U^dag (whole circuit), from and to clean ancillas, is L @ (layer i on R).

        The ancillas are the ones build() uses, so what one layer leaves behind reaches the next.
        """
        d = 1 << self.sys
        R = np.zeros((d << self.anc, d), complex)
        R[::1 << self.anc] = self.between[0]
        for j in range(i):
            R = self.on_system(self.between[j + 1], self.apply(j, self.eff[j], R))
        L = np.zeros((d << self.anc, d), complex)  # transposed: rows are the circuit's outputs
        L[::1 << self.anc] = self.U.conj()
        for j in range(len(self.eff) - 1, i, -1):
            L = self.apply(j, self.eff[j].T, self.on_system(self.between[j + 1].T, L))
        return self.on_system(self.between[i + 1].T, L).T, R

    def whole_error(self):
        L, R = self.context(0)
        return self.error(L @ self.apply(0, self.eff[0], R))

    def error(self, D):
        """Upper bound on the phase-invariant error, leakage included, tight for D near a phase times the identity.

        The error at phase f is the root of the largest eigenvalue of 2 - 2 Re(e^{-if} D), since the
        columns of the whole isometry have norm 1.
        """
        D = D / (self.zero if self.ctrl else np.exp(1j * np.angle(np.trace(D))))
        s = np.linalg.eigvalsh((D - D.conj().T) / 2j)[[0, -1]]
        lo, hi = (min(s[0], 0), max(s[1], 0)) if self.ctrl else s
        f = (lo + hi) / 2
        D = np.exp(-1j * f) * D
        top = 2 - np.linalg.eigvalsh(D + D.conj().T)[0]
        return math.sqrt(max(top, 2 - 2 * math.cos(f) if self.ctrl else 0.0))

    def cost(self, i, choice):
        return 8 + sum(t_count(w) for w in choice[1:])

    def depth(self, choice):
        """T-depth of a layer: the adder and its inverse cost up to 4 on the qubits they touch."""
        rest, on_c, on_k = (t_count(w) for w in (choice[2], choice[1], choice[3]))
        return max(rest, 4 + max(on_c, on_k))

    def search(self, seconds, ancillas, limit=0.975, weight=3e3, seed=0, tries=30, depth_weight=0.5, log=print):
        """Coordinate descent over the words: T-count, plus a penalty on error above limit * epsilon."""
        self.anc = ancillas
        rng, end = np.random.default_rng(seed), time.time() + seconds
        words = AxisWords() if self.ctrl else None
        pools = []
        for L in self.layers:
            make = ((lambda x: controlled_pool(x, words, range(13, 28))) if self.ctrl
                    else (lambda x: plain_pool(x, self.synth)))
            pools.append((make(L.angle), make(2 * L.angle)))
        far = [[self._distances(p, x) for p, x in zip(pool, (L.angle, 2 * L.angle))] for pool, L in zip(pools, self.layers)]
        for i, L in enumerate(self.layers):
            best = [p[int(np.argmin(d))][1] for p, d in zip(pools[i], far[i])]
            order = sorted(L.words)
            self.eff[i], self.choice[i] = self.effect(i, (tuple(order), best[0], best[0], best[1]))
        eps = self.task["epsilon"]
        fixed = t_count(self.gates) - sum(t_count(w) for L in self.layers for w in L.words.values())

        def total():
            return fixed + sum(self.cost(i, c) for i, c in enumerate(self.choice))

        def score(t, d, e):
            return t + depth_weight * d + max(0.0, e / eps - limit) * weight + e / eps

        def state():
            return list(self.choice), list(self.eff)
        err = self.whole_error()
        now = score(total(), sum(map(self.depth, self.choice)), err)
        best, saved = (now, total(), err), state()
        log(f"start: T-count {total()}, error {err:.3e}", flush=True)
        while time.time() < end:
            before = now
            for i in rng.permutation(len(self.layers)):
                L, R = self.context(i)
                for slot in rng.permutation(3) + 1:
                    if time.time() > end:
                        break
                    cur, pool, d = self.choice[i], pools[i][int(slot == 3)], far[i][int(slot == 3)]
                    others = total() - t_count(cur[slot])
                    deep = sum(map(self.depth, self.choice)) - self.depth(cur)
                    rank = np.array([t for t, _ in pool]) + d / eps * 25 + rng.uniform(0, 8, len(pool))
                    for j in np.argsort(rank)[:tries]:
                        t, w = pool[j]
                        trial = tuple(w if s == slot else x for s, x in enumerate(cur))
                        if score(others + t, deep + self.depth(trial), 0.0) >= now:
                            continue
                        E, new = self.effect(i, trial)
                        e = self.error(L @ self.apply(i, E, R))
                        x = score(others + t, deep + self.depth(new), e)
                        if x < now:
                            now, err, self.choice[i], self.eff[i] = x, e, new, E
            if now < best[0]:
                best, saved = (now, total(), err), state()
                log(f"T-count {total()}, error {err:.3e}", flush=True)
            if now >= before - 1e-9:  # stuck: go back to the best and move two words at random
                self.choice, self.eff = map(list, saved)
                for _ in range(2):
                    i, slot = int(rng.integers(len(self.layers))), int(rng.integers(1, 4))
                    pool, d = pools[i][int(slot == 3)], far[i][int(slot == 3)]
                    j = int(rng.choice(np.argsort(np.array([t for t, _ in pool]) + d / eps * 25)[:40]))
                    self.eff[i], self.choice[i] = self.effect(
                        i, tuple(pool[j][1] if s == slot else x for s, x in enumerate(self.choice[i])))
                err = self.whole_error()
                now = score(total(), sum(map(self.depth, self.choice)), err)
        self.choice, self.eff = map(list, saved)
        return best[1:]

    def _distances(self, pool, x):
        out = []
        for _, w in pool:
            V = np.eye(2)
            for g in w:  # on the |1> block, CZ is Z and CNOT is X
                V = verify.G1Q[g[0] if len(g) == 2 else {"CZ": "Z", "CNOT": "X"}[g[0]]] @ V
            D = V @ np.diag(np.exp(np.array([0.5j, -0.5j]) * x))
            out.append(math.sqrt(max(0.0, 2 - abs(np.trace(D)))))
        return np.array(out)

    def build(self):
        """The whole circuit, with the layers taking the ancillas in turn."""
        ancillas, out, cut = self.anc, [], 0
        for i, L in enumerate(self.layers):
            out += self.gates[cut:L.start] + self.layer_gates(i, self.choice[i], self.n + i % ancillas)
            cut = L.stop
        return baselines.peephole_circuit(self.n + ancillas, out + self.gates[cut:])


CIRCUITS = {"1x4": ("hubbard-1x4-8q-dst-splitting-mitm", segments_1x4),
            "2x2": ("hubbard-2x2-8q-ffft-splitting-word-choice", segments_2x2)}


def report(name, task, n, gates):
    r = verify.verify_circuit({"task_id": task["id"], "n_qubits": n, "gates": gates})
    res, err = r["resources"], r["error"]["achieved_error"]
    print(f"{name}: passed={r['passed']}, T-count {res['t_count']}, T-depth {res['t_depth']}, "
          f"ancillas {res['ancillas']}, error {err:.3e}", flush=True)
    return r


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("circuit", choices=CIRCUITS)
    ap.add_argument("--ancillas", type=int, default=2, choices=range(1, 5), help="at most the task's cap")
    ap.add_argument("--seconds", type=float, default=60)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", help="write the gate list as JSON")
    args = ap.parse_args(argv)
    r = Rebuild(*CIRCUITS[args.circuit])
    report("merged", r.task, r.n, r.gates)
    r.search(args.seconds, args.ancillas, seed=args.seed)
    gates = r.build()
    report(f"phased, {args.ancillas} ancillas", r.task, r.n + args.ancillas, gates)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(gates))


if __name__ == "__main__":
    main()
