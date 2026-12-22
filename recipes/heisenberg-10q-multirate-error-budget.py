"""Six grouped second-order steps over the 36 large terms, with half the weak field term at each edge."""

TASK = "lattice-evolution.heisenberg-10q-uncontrolled-t0.11-eps1e-3"
PRECISION = 1.1382823452540493e-5


def build(task, b, synth):
    cut = 0.2 * max(abs(c) for _, c in task["terms"])
    large = [term for term in task["terms"] if abs(term[1]) >= cut]
    [(field, c)] = [term for term in task["terms"] if abs(term[1]) < cut]
    core = b.build_trotter_circuit({**task, "terms": large}, synth, steps=6, precision=PRECISION,
                                   variant="trotter2-gridsynth-grouped")
    # A gadget of angle a is exp(-i a P / 2), so angle c t is half of the field term's evolution.
    edge = b.pauli_gadget(field, c * task["t"], synth, PRECISION, balanced_tree=True)
    return core["n_qubits"], b.peephole_circuit(core["n_qubits"], edge + core["gates"] + edge)
