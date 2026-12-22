"""Public compilers on the scored tasks, each run with its default settings.

    uv venv --python 3.12 build/compilers
    uv pip install --python build/compilers/bin/python -r spikes/public_compilers.txt
    build/compilers/bin/python spikes/public_compilers.py qiskit <task id> --out gates.json

Every compiler gets the same input: one second-order Suzuki step over the terms
in task-file order, repeated. Only the number of steps and one rotation
precision are chosen by looking at the task's error, so the results are
`general` entries. The same code runs unchanged for every task.

  qiskit  PauliEvolutionGate with SuzukiTrotter, then transpile() to
          Clifford+Rz, then Qiskit's own gridsynth_rz.
  tket    PauliExpBox gadgets, then PauliSimp. TKET stops at Rz rotations.
  pyzx    Pauli gadgets, then teleport_reduce and basic_optimization. PyZX
          stops at Rz rotations too.

The rotations that TKET and PyZX leave go through gridsynth, with the wrapper
the baselines use. A controlled task is the evolution under |1><1| (x) H, whose
Pauli terms are c/2 P and -c/2 ZP for each term c P of H.
"""

import argparse
import json
import math
import pathlib
import sys
from fractions import Fraction

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "verify"), str(ROOT / "baselines")]
import baselines  # noqa: E402
import verify  # noqa: E402

LIMIT = 0.98  # of epsilon, the headroom the baselines keep


def target_terms(task):
    """The Pauli terms of the generator on the target qubits, control first."""
    if not task["controlled"]:
        return [(p, float(c)) for p, c in task["terms"] if set(p) != {"I"}]
    out = [("I" + p, c / 2) for p, c in task["terms"]] + [("Z" + p, -c / 2) for p, c in task["terms"]]
    return [(p, c) for p, c in out if set(p) != {"I"}]


def suzuki2(terms, t, steps):
    """[(Pauli, angle)] of e^{-i angle/2 P} factors, for the compilers that take a list of gadgets."""
    half = [(p, c * t / steps) for p, c in terms]
    return (half + half[::-1]) * steps


def compile_qiskit(n, terms, t, steps, _):
    """Returns a function from the precision to Clifford+T gates."""
    from qiskit import QuantumCircuit, transpile
    from qiskit.circuit.library import PauliEvolutionGate, PermutationGate
    from qiskit.quantum_info import SparsePauliOp
    from qiskit.synthesis import SuzukiTrotter, gridsynth_rz

    # Qiskit writes qubit 0 last in a label.
    op = SparsePauliOp([p[::-1] for p, _ in terms], [c for _, c in terms])
    qc = QuantumCircuit(n)
    qc.append(PauliEvolutionGate(op, time=t, synthesis=SuzukiTrotter(order=2, reps=steps)), range(n))
    names = {"h": "H", "s": "S", "sdg": "Sdg", "x": "X", "y": "Y", "z": "Z", "t": "T", "tdg": "Tdg",
             "cx": "CNOT", "cz": "CZ"}
    # Qiskit's approximation_degree is a fidelity: every pass may then drop a gate of angle up to about its
    # square root. So the circuit is compiled exactly, and only the rotations are approximated.
    # The transpiler may also drop swaps and hand back relabelled qubits; `where` undoes that.
    options = dict(basis_gates=[*names, "rz"], seed_transpiler=0, qubits_initially_zero=False)
    out = transpile(qc, **options)
    where = out.layout.routing_permutation() if out.layout else list(range(n))
    if where != list(range(n)):
        out.append(PermutationGate(where), range(n))
        out = transpile(out, optimization_level=0, **options)
    ops = [(i.operation, [out.find_bit(q).index for q in i.qubits]) for i in out.data]

    def at(precision):
        words, gates = {}, []
        for op, qs in ops:
            if op.name != "rz":
                gates.append([names[op.name], *qs])
                continue
            x = float(op.params[0])
            if x not in words:
                words[x] = [names[i.operation.name] for i in gridsynth_rz(x, precision).data]
            gates += [[g, *qs] for g in words[x]]
        return gates
    return at


def with_gridsynth(ops, synth):
    def at(precision):
        gates = []
        for g in ops:
            if g[0] == "RZ":
                gates += [[w, g[1]] for w in synth.synthesize_rz(g[2], precision)]
            else:
                gates.append(list(g))
        return gates
    return at


def compile_tket(n, terms, t, steps, synth):
    from pytket.circuit import Circuit, OpType, PauliExpBox
    from pytket.passes import AutoRebase, DecomposeBoxes, PauliSimp, RemoveRedundancies
    from pytket.pauli import Pauli

    c = Circuit(n)
    letter = {"I": Pauli.I, "X": Pauli.X, "Y": Pauli.Y, "Z": Pauli.Z}
    for p, angle in suzuki2(terms, t, steps):
        c.add_pauliexpbox(PauliExpBox([letter[ch] for ch in p], angle / math.pi), range(n))
    for step in (DecomposeBoxes(), PauliSimp(), AutoRebase({OpType.CX, OpType.Rz, OpType.H}), RemoveRedundancies()):
        step.apply(c)
    if c.implicit_qubit_permutation() != {q: q for q in c.qubits}:
        c.replace_implicit_wire_swaps()
        AutoRebase({OpType.CX, OpType.Rz, OpType.H}).apply(c)
    ops = []
    for cmd in c.get_commands():
        qs = [q.index[0] for q in cmd.qubits]
        kind = cmd.op.type
        ops.append(("RZ", qs[0], float(cmd.op.params[0]) * math.pi) if kind == OpType.Rz
                   else ({OpType.CX: "CNOT", OpType.H: "H"}[kind], *qs))
    return with_gridsynth(ops, synth)


def compile_pyzx(n, terms, t, steps, synth):
    import pyzx

    c = pyzx.Circuit(n)
    for p, angle in suzuki2(terms, t, steps):
        qs = [q for q, ch in enumerate(p) if ch != "I"]
        for q in qs:
            if p[q] == "Y":
                c.add_gate("ZPhase", q, phase=Fraction(-1, 2))
            if p[q] != "Z":
                c.add_gate("HAD", q)
        for a, b in zip(qs, qs[1:]):
            c.add_gate("CNOT", a, b)
        c.add_gate("ZPhase", qs[-1], phase=Fraction(angle / math.pi))
        for a, b in reversed(list(zip(qs, qs[1:]))):
            c.add_gate("CNOT", a, b)
        for q in qs:
            if p[q] != "Z":
                c.add_gate("HAD", q)
            if p[q] == "Y":
                c.add_gate("ZPhase", q, phase=Fraction(1, 2))
    g = c.to_graph()
    pyzx.teleport_reduce(g)
    out = pyzx.basic_optimization(pyzx.Circuit.from_graph(g).to_basic_gates()).to_basic_gates()
    ops = []
    for x in out.gates:
        if x.name in ("CNOT", "CZ"):
            ops.append((x.name, x.control, x.target))
        elif x.name == "HAD":
            ops.append(("H", x.target))
        elif x.name == "NOT":
            ops.append(("X", x.target))
        else:  # ZPhase, S, T, Z
            ops.append(("RZ", x.target, float(x.phase) * math.pi))
    return with_gridsynth(ops, synth)


COMPILERS = {"qiskit": compile_qiskit, "tket": compile_tket, "pyzx": compile_pyzx}


def distance(V, task):
    """The verifier's error for a unitary V without ancillas, from the arc that holds the eigenphases of U^dag V."""
    th = np.sort(np.angle(np.linalg.eigvals(verify.target_unitary(task).conj().T @ V)))
    arc = 2 * math.pi - np.diff(np.r_[th, th[0] + 2 * math.pi]).max()
    return 2 * math.sin(arc / 4)


def parsed(gates):
    return [(g[0], tuple(g[1:])) for g in gates]


def exact_error(task, n, gates):
    return distance(verify.simulate_isometry(n, n, parsed(gates))[0], task)


def sweep(terms, n, dt):
    """The product of e^{-i c dt/2 P} over the terms, the first one applied first."""
    x = np.arange(1 << n)
    A = np.eye(1 << n, dtype=complex)
    for p, c in terms:
        flip = sum(1 << (n - 1 - q) for q, ch in enumerate(p) if ch in "XY")
        phase = np.ones(1 << n, dtype=complex)
        for q, ch in enumerate(p):
            if ch in "ZY":
                phase *= 1 - 2 * (x >> (n - 1 - q) & 1)
            if ch == "Y":
                phase *= -1j
        A = math.cos(c * dt / 2) * A - 1j * math.sin(c * dt / 2) * phase[:, None] * A[x ^ flip]
    return A


def trotter_error(task, terms, steps):
    """Exact error of the product formula alone."""
    n, dt = task["target_qubits"], task["t"] / steps
    step = sweep(terms[::-1], n, dt) @ sweep(terms, n, dt)
    return distance(np.linalg.matrix_power(step, steps), task)


def tune(name, task, log=print, evaluations=7, max_steps=30):
    """The cheapest passing (steps, precision): from the first step count that can pass, until T-count rises."""
    n, terms, eps = task["target_qubits"], target_terms(task), task["epsilon"]
    synth, best = baselines.GridSynth(), None
    steps = 1
    while trotter_error(task, terms, steps) > LIMIT * eps:
        steps += 1
        if steps > max_steps:
            return None
    for steps in range(steps, max_steps + 1):
        at = COMPILERS[name](n, terms, task["t"], steps, synth)
        found, ok, bad = None, None, None
        x = -4.7
        for _ in range(evaluations):
            gates = baselines.peephole_circuit(n, at(10 ** x))
            err = exact_error(task, n, gates)
            t = sum(g[0] in ("T", "Tdg") for g in gates)
            log(f"{name} {task['id']} steps={steps} precision={10 ** x:.3e} T={t} error={err:.3e}", flush=True)
            if err <= LIMIT * eps:
                ok = x
                if found is None or t < found[0]:
                    found = (t, steps, 10 ** x, err, gates)
            else:
                bad = x
            x = (ok + bad) / 2 if ok is not None and bad is not None else x + 0.4 if bad is None else x - 0.4
        if found and (best is None or found[0] < best[0]):
            best = found
        elif found:
            break
    return best


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("compiler", choices=COMPILERS)
    ap.add_argument("task")
    ap.add_argument("--steps", type=int, help="with --precision, rebuild one circuit instead of tuning")
    ap.add_argument("--precision", type=float)
    ap.add_argument("--out", help="write the gate list as JSON")
    args = ap.parse_args(argv)
    task, _ = verify.load_task(args.task)
    if args.steps:
        n = task["target_qubits"]
        at = COMPILERS[args.compiler](n, target_terms(task), task["t"], args.steps, baselines.GridSynth())
        gates = baselines.peephole_circuit(n, at(args.precision))
        steps, precision, err = args.steps, args.precision, exact_error(task, n, gates)
    else:
        best = tune(args.compiler, task)
        if best is None:
            raise SystemExit("no step count passes")
        _, steps, precision, err, gates = best
    r = verify.count_resources(task["target_qubits"], 0, parsed(gates))
    dense = verify.count_dense_ops(task["target_qubits"], parsed(gates))
    print(f"RESULT {args.compiler} {args.task} steps={steps} precision={precision!r} T={r['t_count']} "
          f"depth={r['t_depth']} gates={r['total_gates']}/{task['max_gates']} dense={dense}/{task['max_dense_ops']} "
          f"error={err:.4e}")
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(gates))


if __name__ == "__main__":
    main()
