# Search and verification log — 2026-12-13

## Construction

1. Start with the radial gamma quantile of shape 3.5. Initial orientations
   are `+-`, `+--`, `+--+` and alternating signs for 10 and 60. Use seed
   463 for angular starts and a separate repeatable stream for assignments.
2. Use antipodal directions at 2, three starts per row at 3 and 4, and 96
   at 10. At 60, relax 4096 starts at each of 16 anchor quantiles and seed
   neighbouring rows from their best minima. No external trial is used.
3. Fit log-width cosine coefficients and reoptimize angles between assignment
   sweeps. Stage zero offers one fixed rank; subsequent stages alternate
   fixed and mixed adjacent-rank offers. The full schedules use 1, 28, 24,
   16 and 42 stages respectively. At 60, expand 64 to 128 rows at stage 17
   and to 384 at stage 40. Finish with fourfold subdivision and three rounds
   of angular and radial fitting. The output grid is `Q = 3 × 2^38`.
4. An early draft used a grid divisible by the coarse count but not by its
   fourfold refinement. The official parser rejected it. The generator now
   checks exact divisibility, the global bin permutation and strict radial
   monotonicity before writing any cell. All submitted data were regenerated.

## Comparison runs

All entries in this table are **search estimates**, rounded to nine decimal
places. The initial column precedes profile fitting and reassignment. The
two shorter runs use `--quick` with the indicated grid. The final column
uses the full default schedule. The fourfold subdivisions are included in
the last three columns, not in the initial one.

| N | Initial (384 schedule) | Quick 256 | Quick 384 | Full 384 |
|---:|---:|---:|---:|---:|
| 3 | 1.284331770 | 1.286313580 | 1.286316773 | 1.286329082 |
| 4 | 1.311257995 | 1.312925994 | 1.312932950 | 1.312948874 |
| 10 | 1.370105322 | 1.373871578 | 1.373875831 | 1.373876430 |
| 60 | 1.415607163 | 1.422534065 | 1.422536402 | 1.422636116 |

The short 384 run also passed all five cells together, with raw score
43.7725. The full 384 run improved all four targeted certificates. The
two-particle control was regenerated unchanged. To repeat the full run as
two jobs, use `--numbers 3 4 10 2 --threads 2` and `--numbers 60 --threads 5`
with the same output directory; the jobs write disjoint files.

## Official run

From this package, with `TASK` pointing to the unmodified official task:

```sh
RSI_CHECK_PROCS=7 python3 -I "$TASK/tests/check.py" submission | tail -n 1 | tee check_output.txt
```

Built-in records `5a39e0d829d5`. All five exact marginal checks passed.
The run took about 20.5 s. Each row used 1536 pieces.

| N | Pair-intervals | Integration cells | Certified ratio as printed |
|---:|---:|---:|---:|
| 2 | 4606 | 4648 | 1.25655549983324 |
| 3 | 22980 | 23074 | 1.2863290444587918 |
| 4 | 46056 | 46200 | 1.312948848073779 |
| 10 | 345150 | 345958 | 1.37387642146442 |
| 60 | 8826990 | 8835698 | 1.422636101908404 |
| Total | 9245782 | 9255578 | |

## Why include the two- and sixty-particle files?

Any one strict beat suffices for L3; missing cells score zero and weights
are not renormalized. Evaluating `score_of` on subsets of the displayed
lower values and applying `judge.py`'s `anchor_points` rule gives:

| Included N | Raw | Converted points |
|---|---:|---:|
| 3, 4, 10 | 24.4689 | 16.3126 |
| 2, 3, 4, 10 | 27.9026 | 18.6017 |
| 3, 4, 10, 60 | 40.4207 | 31.9094 |
| 2, 3, 4, 10, 60 | 43.8544 | 35.8336 |

The full set ranks first among all 31 nonempty subsets of these witnesses.
This is not the theoretical L3 cap of 50 or a global optimization claim.
Converted points are calculated, not an online judge verdict. The two-body
control is not put forward as an improvement on the campaign's separate
two-body result.

## SHA-256 digests

```text
121336fd3990f5f616b3a3c008cb7113a02d909d6450da6196469a2f04310ff2  tests/check.py (external)
de199452b5da2ffdf8ba4d042400d37ded923a9d3bef0b4ec196d320183f550e  submission/N2.json
ac2ac5477243c659de20ab5175299719e46ed0c287c812d57a32a153be3b2f4c  submission/N3.json
7bb20e194394fee93a907e2f81b942c5ea11d765e64b8d930e17172abd50c51f  submission/N4.json
6a4e663cf95b5aa2d7bfac09836ba02aa645b2192dac6bf6eaab5b4b7131e6ea  submission/N10.json
69c863b29063034367c95d11cbcb7862ac3006420c12bb421175748d3173e1b2  submission/N60.json
```
