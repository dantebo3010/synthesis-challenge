"""Three size classes: large terms at the edges of 4 steps, medium at each centre, the 20 smallest once."""

TASK = "molecular-evolution.h4-chain-8q-uncontrolled-t0.62-eps1e-3"
PRECISION = 9.406704469359579e-6
STEPS = 4


def build(task, b, synth):
    terms = [(p, c) for p, c in task["terms"] if set(p) != {"I"}]
    top = max(abs(c) for _, c in terms)
    large = b.commuting_groups([x for x in terms if abs(x[1]) > 0.07 * top])
    medium = b.commuting_groups([x for x in terms if 0.025 * top < abs(x[1]) <= 0.07 * top])
    small = b.commuting_groups([x for x in terms if abs(x[1]) <= 0.025 * top])
    half = task["t"] / STEPS / 2
    step = [(g, half) for g in large + medium] + [(g, half) for g in reversed(large + medium)]
    seq = step * (STEPS // 2) + [(g, task["t"] / 2) for g in small + small[::-1]] + step * (STEPS // 2)
    merged = []
    for g, mult in seq:  # adjacent halves of one group are that group at the sum of the angles
        if merged and merged[-1][0] is g:
            merged[-1][1] += mult
        else:
            merged.append([g, mult])
    gates = []
    for g, mult in merged:
        for layer in b.disjoint_layers(g):
            for p, c in layer:
                gates += b.pauli_gadget(p, 2 * c * mult, synth, PRECISION, balanced_tree=True)
    return task["target_qubits"], b.peephole_circuit(task["target_qubits"], gates)
