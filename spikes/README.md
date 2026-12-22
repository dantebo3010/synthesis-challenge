# Spikes for v0.2

Prototypes behind the dated v0.2 fieldnotes. They are not trusted code: the verifier, the board and the checks never import them, and nothing here changes what v0.1 accepts.

- `extsim.py`: a simulator with RZ, the 4-T logical AND and its measured uncomputation, and an exact integer tracker for lookup and SELECT circuits.
- `oracles.py`: unary iteration, QROM, state preparation and block encodings, with their checks.
- `erasure.py`: the published lookup that erases a whole register by measurement, with an exact check. Run it to build and check both circuits at 101,475 words, in one to two minutes.
- `run.py`: prints the figures quoted in the measured-uncomputation and block-encoding notes, in under a minute.
- `size_scaling.py`: whether rankings on small members of a family hold on larger ones.
- `rotation_track.py`: step and rotation counts at longer evolution times. Heisenberg takes a few minutes, the other tasks seconds.

```sh
uv run --frozen --group dev python spikes/run.py
uv run --frozen --group dev python spikes/rotation_track.py lattice-evolution.hubbard-2x2-8q-uncontrolled-t0.26-eps1e-3
uv run --frozen --group dev python spikes/rotation_track.py --verify
```

The claims and the refused circuits are tested in `tests/test_spikes.py` and `tests/test_erasure_spike.py`.
