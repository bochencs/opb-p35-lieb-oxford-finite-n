# Finite-N Lieb–Oxford certificates

Five explicit radial probability laws passed the unmodified official checker
together: **L3, raw score 43.8544**. All five exceed their strict benchmark
lines. In particular, the 60-particle lower bound is **1.422636101908404**,
above the checker's internal SGS comparison of 1.416136.

## Verify the delivered files

Only Python's standard library is needed. From this directory, set `TASK`
to the external `lieb-oxford-finite-n` task root. The checker prints timed
diagnostics followed by one verdict line. Use the same worker count to
reproduce its partitioning of interval sums.

```sh
RSI_CHECK_PROCS=7 python3 -I "$TASK/tests/check.py" submission | tail -n 1
```

`check_output.txt` contains that final JSON line verbatim. `Proof.md` derives
the measure, the marginal identity and the energy bounds. `log.md` gives the
comparison runs, scoring, work counts and SHA-256 digests.

## Regenerate from scratch

The search used Python 3.13.13, NumPy 2.5.5, SciPy 1.18.1 and Numba 0.68.1 on
arm64. No input datasets or saved optimizer states are required. To preserve
the supplied certificates, use a different output directory:

```sh
python3 generate_certificate.py --output regenerated --threads 4
RSI_CHECK_PROCS=7 python3 -I "$TASK/tests/check.py" regenerated
```

By default the script searches all five cells with 384 assignment rows and
refines them to 1536 pieces. `--numbers 3 4 10` selects a subset. `--quick`
uses the shorter comparison schedule; `--pieces 256` uses 1024 final pieces.
Without `--output` it writes to `submission/`. Search estimates are **not**
certified. Floating-point libraries and hardware can change local optima or
ties, so recheck any regenerated measures, even with the fixed random seed.
