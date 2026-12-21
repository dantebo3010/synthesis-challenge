# Rotation words chosen so that their synthesis errors cancel

## Approach

The product formula is the one of `submissions/hubbard-2x2-8q-term-order-search/`: second-order Trotter, 6 steps, with the term order found there by simulated annealing against the exact Trotter error. Each step applies 8 hopping terms, the 4 on-site ZZ interactions, then the other 8 hopping terms, mirrored back. The 8 conserved Z terms are applied once. That gives 160 Pauli rotations, each a gadget built with `pauli_gadget` from `baselines/baselines.py`. The rotation angles are unchanged. What changes is the Clifford+T word chosen for each rotation.

- **Candidates:** for each rotation Rz(θ), gridsynth (Ross-Selinger, via pygridsynth) words at 31 precisions from 1e-3 to 1e-6, for θ and, conjugated by X, for -θ. Each word is also conjugated by S, Z and S†. That rotates its error about the z axis at no T cost. Between 124 and 128 distinct words per rotation.
- **Error model:** write each word as Rz(θ) exp(-i ε·σ), with ε a 3-vector. Moving each word's error to the start of the circuit gives, to first order, U_target† V = exp(-i H0) exp(-i Σ_k ε_k·B_k). Here H0 is the Trotter error, and B_k is the Pauli σ on rotation k's qubit, conjugated by the ideal circuit before it. The phase-invariant error is then 2 sin(w/4), with w the range of the eigenvalues of H0 + Σ ε_k·B_k. On the circuit of `submissions/hubbard-2x2-8q-term-order-search/`, the model gives 0.8857 ε, which matches the verifier to four digits.
- **Search:** a greedy search over the word choices, starting from that circuit's words. Each pass projects every B_k onto the eigenvectors at both ends of the spectrum and ranks swaps by their predicted effect. A swap that saves T gates must keep the predicted error under 0.95 ε. A swap at the same T-count counts only if it lowers the error, which opens margin for the next saving. An exact eigensolve of the model accepts or rejects each swap, and swaps that save more than 8 T gates at once are not tried. The search stops when no swap saves T gates within the target.

## Key parameters and reproducibility

- **Task:** `lattice-evolution.hubbard-2x2-8q-uncontrolled-t0.26-eps1e-3`
- **Order:** the first hopping part is `IIIIIXZX`, `IIIIIYZY`, `IIIIYZYI`, `IIYZYIII`, `IXZXIIII`, `IYZYIIII`, `XZZZZZXI`, `YZYIIIII`. The second is `IIIIXZXI`, `IIIXZXII`, `IIIYZYII`, `IIXZXIII`, `IXZZZZZX`, `IYZZZZZY`, `XZXIIIII`, `YZZZZZYI`.
- **Steps:** 6, with 152 Trotter rotations plus the 8 conserved ones.
- **Words:** 160 rotations with 6,012 T gates, 37.6 per rotation on average, against 50.9 in the circuit the search started from.
- **Search:** about 480 accepted swaps, run until no saving fit under the 0.95 ε target.
- **Source code:** the search script is not published. The gadgets, the gridsynth words and the final peephole pass come from `baselines/baselines.py`.

## Results and tradeoffs

T-count 6,012, T-depth 3,424, no ancillas, verified error 9.20e-4. Against `submissions/hubbard-2x2-8q-term-order-search/` (8,144 and 4,546), the same product formula with one precision for every rotation, that is 26% fewer T gates and 25% less T-depth. Against `submissions/hubbard-2x2-8q-term-order-search-parity/` (7,984 and 3,896 with 4 ancillas), it is 25% fewer T gates and 12% less T-depth, without ancillas. Against `submissions/baseline-hubbard-2x2-8q-term-ordered/` (12,718 and 12,382), it is 53% fewer T gates and 72% less T-depth.

Errors of independent words add roughly like a random walk. That is why a uniform precision must shrink as the number of rotations grows. Chosen jointly, the words cancel much of each other's error, and part of the Trotter error too, so most rotations can use cheaper words. The model is first order in the word errors, but it predicted the verified error of the final circuit to four digits as well. The same search applies to any circuit built from Pauli rotations, so it could be combined with the parity ancillas or with other product formulas.
