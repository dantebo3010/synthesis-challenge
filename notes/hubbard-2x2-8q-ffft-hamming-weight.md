# Hamming-weight phasing on the 8-T Fourier transform circuit

## Approach

This entry builds on `submissions/hubbard-2x2-8q-ffft-splitting-word-choice/` by @FarLab. It keeps that circuit's exact Fourier transform, its four-stage splitting and its angles, and changes only how the 40 rotations are applied.

- **Hamming-weight phasing:** the 40 rotations come in ten groups of four with one angle up to sign. For three bits with sum s + 2k, a rotation by x on each equals a rotation by x on s and one by 2x on k (Kivlichan et al., https://arxiv.org/abs/1902.10673). A full adder writes k into a clean ancilla. It has one logical AND (Gidney, https://arxiv.org/abs/1709.06648), so it costs 4 T gates, and 4 more to undo, because there is no measurement. In each group this replaces one rotation of 30 to 44 T gates.
- **New words:** each group then has three rotations, 30 in all. Their gridsynth words were chosen again by coordinate descent on T-count and T-depth, with the exact error of the whole circuit as the constraint. The groups take the two ancillas in turn, and the error includes what each group leaves in them.

## Key parameters and reproducibility

- **Task:** `lattice-evolution.hubbard-2x2-8q-uncontrolled-t0.26-eps1e-3`
- **Source code:** `spikes/hamming_weight.py` in this repository at commit 7b500ea21824dca91fcd4f877e01c7587522af0e, run as `2x2 --ancillas 2 --seconds 900 --seed 0`. The version of the script at the time of merging #144 skips one group and gives a worse circuit. The search stops on time, so a rerun gives a similar circuit and not the same one.

## Results and tradeoffs

Verified: T-count 1,144, T-depth 313, 2 ancillas, error 9.729e-04.

- Against the entry it builds on (T-count 1,568, T-depth 314, no ancillas), T-count falls by 27% and T-depth by one, for two ancillas.
- Two other seeds ended at 1,144 and 315, and at 1,168 and 309.
- The angles and the words are tuned on this task's exact error, so the entry is `instance_specific`.
