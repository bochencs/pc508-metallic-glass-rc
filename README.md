# PC-508 · Dilute binary metallic glasses

Eight-term ridge regression reduces pooled squared log-rate error from **0.04988358 to 0.03018794** (exact checker score `0.030187938338979436`, −39.48%) in the frozen 20-fold replay. The official result is **L3**. The gains are concentrated in Cu–Mg, Cu–Zr and Ni–Zr; this is not evidence of universal transfer.

Only `submission/forecast.json` belongs in the submission directory. [Proof.md](Proof.md) gives the physical motivation, per-fold and per-system results, and model-selection limitations. [The verdict](trace/checker_verdict.json) is the unmodified checker's one-line output, and [trace/verification.jsonl](trace/verification.jsonl) contains the redacted research and verification trajectory.

## Reproduce

From this package, set `VERIFIER` to the supplied PC-000508 verifier directory containing `check.py`, `benchmark.json` and `records.json`. No files there need to change.

```sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2
python3 -B "$VERIFIER/check.py" submission
python3 -B verify.py "$VERIFIER"
python3 -BOO verify.py "$VERIFIER" --exact
```

`verify.py` uses only the Python standard library. It validates the archive digest and repeat partitions, reconstructs the exact comparator, and requires strict improvement. `--exact` adds reduced fractions for all groups. The same arguments work under `-B`, `-BO` and `-BOO`.

Optional selection diagnostics require NumPy: `python3 -B diagnostics.py "$VERIFIER"`. These do not write the recipe or enter the official score. The script prints its descriptor key, candidate parameters, nested results, and complete-system holdouts.
