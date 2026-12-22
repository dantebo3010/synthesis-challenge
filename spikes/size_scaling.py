"""Do results on small members of a Hamiltonian family predict larger ones? Exact Trotter errors throughout.

    python spikes/size_scaling.py heisenberg 8 --seed 1 --times 10 --unit spectral
    python spikes/size_scaling.py hubbard-chain 5 --times 3.22 --unit fixed --orders 4

The size is sites. `spectral` times are multiples of t0 = pi / (spectral
spread) of that member; `fixed` times are absolute. Single-qubit terms that
commute with everything are left out of Hubbard, since they cost the same in
every method. "matrix" is the dimension of the group of unitaries that respect
the family's conserved particle or spin numbers: the parameters a direct
synthesis of the whole matrix has to fit, whatever the time.
"""

import argparse
import math

import numpy as np

import rotation_track
from hamiltonian import hamiltonian_matrix


def string(n, ops):
    return "".join(ops.get(i, "I") for i in range(n))


def heisenberg(n, seed):
    """Open chain, unit Pauli couplings, Z fields uniform in [-1, 1]. Two groupings of the same terms."""
    h = np.random.default_rng(seed).uniform(-1, 1, n)
    bonds = {(j, a): (string(n, {j: a, j + 1: a}), 1.0) for j in range(n - 1) for a in "XYZ"}
    field = [(string(n, {j: "Z"}), h[j]) for j in range(n)]
    return n, math.comb(2 * n, n), {
        "pauli-type": [[t for (_, a), t in bonds.items() if a == c] + (field if c == "Z" else []) for c in "XYZ"],
        "even-odd": [[t for (j, _), t in bonds.items() if j % 2 == p] for p in (0, 1)] + [field]}


def hubbard(sites, ring):
    """t_hop = 1, U = 2, Jordan-Wigner, spin-up sites first. The ring adds a wrap-around bond (even sizes only)."""
    n, L = 2 * sites, sites
    if ring and L % 2:
        raise SystemExit("a ring needs an even number of sites to split into even and odd bonds")
    groups = ([], [], [(string(n, {j: "Z", L + j: "Z"}), 0.5) for j in range(L)])
    for s in (0, L):
        for j in range(L - 1):
            groups[j % 2].extend((string(n, {s + j: a, s + j + 1: a}), -0.5) for a in "XY")
        if ring and L > 2:
            groups[1].extend((string(n, {s: a, s + L - 1: a, **{s + k: "Z" for k in range(1, L - 1)}}), -0.5)
                             for a in "XY")
    return n, math.comb(2 * L, L) ** 2, {"even-odd": [g for g in groups if g]}


class Split(rotation_track.Formula):
    """A product formula over given groups, each of which must commute internally."""

    def __init__(self, n, groups):
        self.task, self.once, self.groups = {"system_qubits": n, "controlled": False}, [], groups
        self.eig = [np.linalg.eigh(hamiltonian_matrix(n, g)) for g in groups]
        self.w, self.V = np.linalg.eigh(sum((v * e) @ v.conj().T for e, v in self.eig))

    @property
    def t0(self):
        return math.pi / (self.w[-1] - self.w[0])


def family(name, sites, seed=0):
    return heisenberg(sites, seed) if name == "heisenberg" else hubbard(sites, name == "hubbard-ring")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("family", choices=("heisenberg", "hubbard-chain", "hubbard-ring"))
    ap.add_argument("sites", type=int)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--times", default="1,3,10")
    ap.add_argument("--unit", choices=("spectral", "fixed"), default="spectral")
    ap.add_argument("--orders", default="2,4")
    args = ap.parse_args(argv)
    n, dim, splits = family(args.family, args.sites, args.seed)
    for name, groups in splits.items():
        f = Split(n, groups)
        for x in map(float, args.times.split(",")):
            t = x * (f.t0 if args.unit == "spectral" else 1.0)
            for order in map(int, args.orders.split(",")):
                steps, _ = f.steps(t, order)
                N = f.rotations(steps, order)
                T = N * (3 * math.log2(1.7 * math.sqrt(N) / rotation_track.TROTTER_BUDGET) + 4)
                print(f"{args.family} {n:2d} qubits seed {args.seed} t={t:.3f} ({t / f.t0:4.1f} t0) {name:10s} "
                      f"order {order}: {steps:4d} steps {N:6,d} rotations, Clifford+T about {2.7 * T / 4e5:.2f} x cap, "
                      f"matrix {dim:,}", flush=True)


if __name__ == "__main__":
    main()
