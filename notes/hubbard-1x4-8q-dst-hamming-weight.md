# Hamming-weight phasing on the sine-transform circuit

## Approach

This entry builds on `submissions/hubbard-1x4-8q-dst-splitting-mitm/` by @FarLab. It keeps that circuit's exact basis change, its splitting and its angles, and changes only how the 16 controlled on-site rotations are applied.

- **Hamming-weight phasing:** the on-site rotations come in four groups of four with one angle up to sign. For three bits with sum s + 2k, a rotation by x on each equals a rotation by x on s and one by 2x on k (Kivlichan et al., https://arxiv.org/abs/1902.10673). A full adder writes k into a clean ancilla. It has one logical AND (Gidney, https://arxiv.org/abs/1709.06648), so it costs 4 T gates, and 4 more to undo, because there is no measurement. The adder needs no control: when the control is 0 the rotations are the identity, and it undoes itself.
- **New words:** each group then has three controlled rotations, 12 in all. Their words come from the same kind of meet-in-the-middle search as in the original entry, and were chosen by coordinate descent on T-count and T-depth, with the exact error of the whole circuit as the constraint. That error includes what each group leaves in the ancilla. The other rotations are unchanged.

## Key parameters and reproducibility

- **Task:** `lattice-evolution.hubbard-1x4-8q-controlled-t0.28-eps1e-3`
- **Source code:** `spikes/hamming_weight.py` in this repository at commit 7b500ea21824dca91fcd4f877e01c7587522af0e, run as `1x4 --ancillas 1 --seconds 900 --seed 0`. The search stops on time, so a rerun gives a similar circuit and not the same one.

## Results and tradeoffs

Verified: T-count 2,324, T-depth 550, 1 ancilla, error 8.782e-04.

- Against the entry it builds on (T-count 2,520, T-depth 566, no ancillas), T-count falls by 7.8% and T-depth by 2.8%, for one ancilla.
- The angles and the words are tuned on this task's exact error, so the entry is `instance_specific`.
