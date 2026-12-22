"""Does a v0.2 Heisenberg family member show a trade-off between ancillas, T-count and T-depth?

    uv run --frozen --group dev python spikes/exchange_ancilla.py [--sites 8] [--seed 0] [--time 0.40]

On one bond, XX + YY + ZZ is 1 - 4 |singlet><singlet|, so its evolution is one
phase on the singlet. After CNOT and H the singlet is |11>. Without an ancilla
the phase takes three rotations, on a, on b and on their parity. With a clean
ancilla it takes a logical AND (4 T), one rotation, and the AND undone (4 T). Bonds
of one layer that share an ancilla have to take turns, which costs T-depth.

Both versions use the same fourth-order Suzuki formula over even bonds, odd
bonds and fields, one gridsynth precision for every rotation, and the exact
error. The step count is the smallest that leaves at least a quarter of epsilon
to synthesis.
"""

import argparse
import math

import numpy as np

import hamming_weight as hw
import size_scaling
from hamming_weight import baselines, inverse, side_by_side, t_count, verify

EPS = 1e-3


def bond(a, b, angle, rz, k=None):
    """e^{-i angle/2 (XX + YY + ZZ)} on qubits a and b, with the ancilla k if there is one."""
    frame = [["CNOT", a, b], ["H", a]]
    if k is None:
        # XX, ZZ and YY become Z_a, Z_b and -Z_a Z_b.
        core = side_by_side([rz(angle, a), rz(angle, b)])
        core += [["CNOT", a, b]] + rz(-angle, b) + [["CNOT", a, b]]
    else:
        # The three together are 1 - 4 |11><11|: Rz(-4 angle / 2) on the AND, up to a global phase.
        both = hw.logical_and(a, b, k)
        core = both + rz(2 * angle, k) + inverse(both)
    return frame + core + inverse(frame)


def circuit(n, seed, t, steps, precision, ancillas, synth):
    _, _, splits = size_scaling.heisenberg(n, seed)
    field = [c for _, c in splits["even-odd"][2]]
    parts = [("bonds", 1), ("field", None), ("bonds", 0)]

    def rz(angle, q):
        return [[g, q] for g in synth.synthesize_rz(angle, precision)]
    seq = []
    p = size_scaling.rotation_track.P4
    for w in [p, p, 1 - 4 * p, p, p] * steps:
        for j, f in ((0, 0.5), (1, 0.5), (2, 1), (1, 0.5), (0, 0.5)):
            if seq and seq[-1][0] == j:
                seq[-1][1] += w * f * t / steps
            else:
                seq.append([j, w * f * t / steps])
    gates = []
    for j, s in seq:
        kind, start = parts[j]
        if kind == "field":
            gates += [g for q in range(n) for g in rz(2 * field[q] * s, q)]
        else:
            for i, a in enumerate(range(start, n - 1, 2)):
                gates += bond(a, a + 1, 2 * s, rz, n + i % ancillas if ancillas else None)
    return baselines.peephole_circuit(n + ancillas, gates)


def measure(n, gates, ancillas, U):
    parsed = [(g[0], tuple(g[1:])) for g in gates]
    V, idx, _ = verify.simulate_isometry(n + ancillas, n, parsed)
    err = verify.phase_invariant_isometry_error(V, idx, U, accept_below=0.999 * EPS, reject_above=EPS)
    return err["achieved_error"], verify.count_resources(n + ancillas, ancillas, parsed)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sites", type=int, default=8)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--time", type=float, default=0.40)
    ap.add_argument("--evaluations", type=int, default=6)
    args = ap.parse_args(argv)
    n, t = args.sites, args.time
    groups = size_scaling.heisenberg(n, args.seed)[2]["even-odd"]
    f = size_scaling.Split(n, [groups[1], groups[2], groups[0]])
    U = (f.V * np.exp(-1j * f.w * t)) @ f.V.conj().T
    steps = next(r for r in range(1, 50) if f.error(t, r, 4) <= 0.75 * EPS)
    print(f"{n} sites, seed {args.seed}, t = {t}: {steps} fourth-order steps, Trotter error {f.error(t, steps, 4):.2e}",
          flush=True)
    synth = baselines.GridSynth()
    for kind, budgets in (("three rotations", (0,)), ("one rotation and an AND", range(1, min(12 - n, n // 2) + 1))):
        first, ok, bad, x = budgets[0], None, None, -4.4
        for _ in range(args.evaluations):
            err, _ = measure(n, circuit(n, args.seed, t, steps, 10 ** x, first, synth), first, U)
            ok, bad = (x, bad) if err <= 0.98 * EPS else (ok, x)
            x = (ok + bad) / 2 if ok is not None and bad is not None else x + 0.3 if bad is None else x - 0.3
        for k in budgets:
            err, r = measure(n, circuit(n, args.seed, t, steps, 10 ** ok, k, synth), k, U)
            print(f"  {kind}, {k} ancillas: T-count {r['t_count']:,}, T-depth {r['t_depth']:,}, error {err:.2e}, "
                  f"precision {10 ** ok:.2e}", flush=True)


if __name__ == "__main__":
    main()
