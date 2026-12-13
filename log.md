# Work and Verification Log (PC-508)

- Explored physical feature bases and cross-validated ridge regression recipes on the frozen 58-composition binary metallic glass benchmark (`scratch/study.py`).
- Selected the eight-term physical ridge regression model documented in `Proof.md`, reducing held-out mean squared log-rate error by 39.48% to `0.030187938338979436` across all four repeats (`232` held-out predictions).
- Verified `submission/forecast.json` against the unmodified official `PC-000508` checking program (one-line JSON stored verbatim in `trace/checker_verdict.json`) and replayed `verify.py` under `-B`, `-BO`, and `-BOO`.
- Full redacted research and audit session trajectory is recorded in `trace/verification.jsonl`.
