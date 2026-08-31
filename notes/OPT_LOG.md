# OPT_LOG — ROMS_opt_v469

Parent: ROMS_opt_v468 (BEST 34:30.88 / half 5:56.06)

## Knife (V469_KNIFE): GLS K-kl EXACT x**1/x**0 folds, surface/bottom loops
- v468 folded the main (i,k) loop sites; the per-(i,j) surface/bottom
  boundary loops still called pow() with gls_p=0 / gls_m=1 / gls_n=1:
    * gls(i,j,N,nnew) = cmu0**0 * tke**1 * (L_sft*Zos)**1
    * cff = gls_fac4 * (vonKar*Zob)**1
    * gls(i,j,0,nnew) = cff * tke**1
    * gls_fluxt: cff**1 * L_sft**1 * (...)**0
    * gls_fluxb: cff**1 * (...)**0
- IEEE pow(x,1)=x and pow(x,0)=1 are EXACT -> bit-identical; same Lkkl
  runtime guard as v468, original expression kept in ELSE branch.
- Gate: BIT_EXACT 20-step; promote iff vali RMSE=0 + full < 34:30.88.

## STATUS
- (pending build/debug)

## BIT-EXACT ✅ 2026-08-13 (~12:52, Job 119096091)
- 20-step debug (i17r1n[12-15]): ref v468 vs test v469 outputs
  BIT_EXACT=1 (all variables identical in both grids' avg files).
- build make_exit=0; gls_corstep.o differs from v468 (knife effective).
- half A/B Job 119096457 submitted (i17r1n[00-03], back-to-back).

## half A/B #1 (2026-08-13, Job 119096707, i17r2n[12-15])
- v468 ref 355.97s (5:55.97) vs v469 356.53s (5:56.53) -> +0.56s (noise)
- retime submitted (Job 119097213)

## half A/B #2 (2026-08-13, Job 119097213, j01r2n[04-07])
- v468 ref 361.72s vs v469 355.52s -> -6.20s (ref first-run warmup bias)
- two-round avg: ref 358.85 vs test 356.02 -> -2.82s (noise band)
- BIT_EXACT proven; proceed to full 3-day (ran on i17r1n[08-11], record nodes busy).

## PROMOTE ✅ 2026-08-13 (~14:03)
- full 3-day Job 119097954 (i17r1n[08-11]): TIME_REAL=**34:28.79** (2068.79s)
  vs v468 34:30.88 (record on i17r1n[00-03]) -> **-2.09s (-0.10%)**
- NOTE: cross node-group margin is small (half A/B was noise-level); the
  knife is provably bit-exact (20-step + vali) and removes 10 libm pow
  calls per (i,j) per step on both grids.
- vali SCS/Dongsha60: **all variables RMSE=0 PASS**
- **NEW BEST: ROMS_opt_v469 / 34:28.79**; parent v468
- Chain: ... -> v460 -> v461 -> v463 -> v468 -> v469
  (v469: GLS surface/bottom boundary-loop exact x**1/x**0 pow folding)
