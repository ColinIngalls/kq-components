# Reproducing the computations

## Software

| software | versions used | for |
|---|---|---|
| Magma | V2.25-7 | `*.m`: exact HH², obstructions, Grimley comparison, membership tests |
| Macaulay2 | 1.25.06 (original runs, pc211), 1.26.06 (reruns, `verify_quick.sh`) | `*.m2`: Kuranishi charts, certificates, families, Hilbert functions |
| Python | 3.10–3.13, standard library only (`code_for_repo/`: SymPy 1.14.0) | `*.py`: stratification, tables, bracket formulas, Grimley analysis |

Different Macaulay2 versions print rationals differently (for example `((-14*s)/5)` and `(-14*s/5)`). Scripts
that write Magma files therefore produce byte-different but equal output.

## Quick check (no Magma)

```sh
./verify_quick.sh        # 24 checks, about 2 minutes; runs in a temporary copy, leaves the checkout unchanged
```

## Full reruns

Run all scripts from their own directory; all paths are relative. Run Magma as `magma foo.m < /dev/null`. M2 jobs
write to stderr or flush stdout, so `M2 --script foo.m2 > foo.log 2>&1` gives the log.

| what | command (from the directory named) | time |
|---|---|---|
| strata, Table 2 | `strata/`: `python3 strata.py && python3 strata_table.py` | seconds |
| HH² on all strata | `strata/`: `./run_magma.sh hh2_check hh2` | minutes (8 parallel chunks) |
| order-2 ranks, joint spans | `strata/`: `./run_magma.sh task1 t1 ; ./run_magma.sh task1w t1w` | minutes to an hour |
| bracket formula vs exact | `strata/`: `python3 bracket_b.py` | 1 minute |
| Grimley as printed / corrected | `strata/`: `./run_magma.sh grim gr ; ./run_magma.sh grim_corrected gc` (need `logs/t1_*`, `t1w_*`) | minutes |
| Grimley analysis (mod p) | `strata/grimfix/`: `python3 harness.py` (printed), `fix12.py`, `c0.py`, `corrected.py`, `closedform.py`, `gauge_branch.py`; `LO=1 HI=264 python3 nw.py` (per chunk) | 20 s to 10 min each |
| Lemma 3.7, exact | `strata/grimfix/`: `python3 homotopy_exact.py 4 3 corrected`, `python3 homotopy_exact.py 2 4 printed` (or `literal`) | seconds to minutes |
| single-weight flatness | `strata/`: `./run_magma.sh flat fl 615` | minutes |
| certificates | `certificates/`: `M2 --script ks_all.m2`, `ks_D78.m2`, `ks_D7z.m2`, `ore_forms*.m2`, `poleC_D6.m2` | seconds each |
| Jordan stratum | `dim2/`: `magma jordan_obstruction.m < /dev/null` | seconds |
| D₁–D₇ flatness | `dim2/`: `magma d2.m`, `magma t6corr.m` (see the headers for the per-class variables) | minutes |
| relative Kuranishi (exact; not used in the paper) | `kuranishi/`: `python3 make_kur.py`, then `M2 --script jobs/bNNNN.m2` | seconds to hours; the large classes do not finish |
| Kuranishi at points (not used in the paper) | `kuranishi/exact/*.m2`, `kuranishi/jobs_pt/*.m2`, `kuranishi/jobs_gen/*.m2` | seconds to minutes |
| D₈ | `families/`: `M2 --script d8_family.m2`, `M2 --script d8_free.m2` | seconds |
| T6 naive family, all 76 strata | `strata/`: `magma t6_flat.m` | seconds |
| signs, with E_ij fixed | `strata/grimfix/`: `LO=1 HI=264 python3 signs.py` (per chunk) | 2 min |
| review checks | `code_for_repo/`: `python3 ingalls_nookala_checks.py` (SymPy 1.14.0) | minutes |
| Table 8 | `strata/`: `python3 table8.py` | seconds |
| hand computations (Prop. 7.5.1, Lemmas 7.3.3–7.4.5) | `code_for_repo/`: `python3 hand_checks.py` (SymPy 1.14.0) | seconds |
| Table 8, Lemma 7.4.5 | `code_for_repo/`: `python3 Codim4_checks.py` (SymPy 1.14.0; do not use `-O`) | seconds |
| tangent cone, third order | `code_for_repo/`: `python3 cone.py`, `python3 order3.py` | seconds |
| D₄ cosets | `strata/d4cosets/`: `python3 d4_perm.py` | seconds |
| comparison with the classification | `crosscheck/` (see its README rows; needs the classification code for regeneration) | minutes |
