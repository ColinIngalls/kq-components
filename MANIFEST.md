# MANIFEST: statements of the paper → scripts → logs

Paper: C. Ingalls, R. Nookala, *Components of the moduli of four-dimensional AS-regular algebras through quantum
polynomial rings*. **Statement numbers are those of the 37-page draft of 30 December 2026.** What the paper calls a stratum and its
support are a `branch` and its `live` set in file names and code. Appendix B of the paper is "Computations"; Appendix A
is the table of weights.

**Field** says what the computation proves:
- *exact*: over ℚ, ℚ(ζ_N), or a function field over them;
- *exact at points*: at explicit rational or number-field points;
- *mod p*: at random points modulo a large prime. Such results are used only as evidence.

The **Check** column gives the line to look for in the log. Run scripts from their own directory; `REPRODUCE.md` gives
the commands. ✓ marks the rows rerun by `verify_quick.sh`.

| Statement (v13) | Content | Script(s) | Log / output | Field | Check |
|---|---|---|---|---|---|
| App. A, Thm 3.2.1 (Grimley Thm 3.3), Prop. 3.2.5 | the 31 weights and their characters; generic Q: HH²₀ = 6 | `strata/strata.py` | `strata/logs/strata.out`, `strata/branches.json` | exact (integer) | ✓ |
| Prop. 4.1, Table 1, Table 2, §4 | 2105 strata, 674 supports, 203 subtori and 1902 nonidentity translates; by codimension 0, 2, 3, 4, 5, 6: 1, 18, 21, 162, 360, 1543; classes up to S₄: 1, 2, 4, 10, 21, 29 | `strata/strata.py`, `strata/strata_table.py` | `branches per codim [...]`, `nonidentity translates: 1902`, `total [...]` | exact | ✓ |
| Rem. 4.2 | the first draft's lattice counts reproduced; differences in codim 5, 6 | `strata/draft_counts.py` | `strata/logs/draft_counts.out` | exact | |
| Rem. 3.2.2 | HH²(A)_{0,γ} for all 31 weights at the generic point of all 2105 strata; support = predicted set of weights; HH²₀ = formula | `strata/hh2_check.m` (`run_magma.sh hh2_check hh2`) | `strata/logs/hh2_*.log`: 2105 `HH2B` lines, all `support_eq_live=true`, `HH2_0 = formula` | exact | |
| Prop. 5.1.2 | single-weight families flat (every unit term, and all together) | `strata/flat.m`, `flat_tests.m` (`run_magma.sh flat fl 615`) | `strata/logs/fl_*.log` (`FLAT` lines, `flat=[ true ... ]`) | exact | |
| Cor. 5.3.3, §5.5, Table 3 | order-2 obstruction ranks for all 19,674 (stratum, pair) cases; joint spans for 18,602 (stratum, weight) cases | `strata/task1.m`, `strata/task1w.m` | `strata/logs/t1_*.log` (`PB`), `t1w_*.log` (`PW`) | exact | |
| Thm 5.3.2 | the logarithmic bracket π_Q{ , } agrees with all ranks and joint spans | `strata/bracket_b.py` | `strata/logs/bracket_b.out` | combinatorial, compared with the exact data | |
| Prop. 5.4.1, Table 3 | opposite pair ±(−1,−1,1,1): obstructed (rank 1, weight 0) | `strata/task1.m` | `t1_*.log` | exact | |
| Prop. 5.4.2 | (0,−1,−1,2), (−1,0,2,−1): obstructed on exactly 11 of 76 strata | `strata/analyse1.py` | `strata/logs/analyse1.out` | exact | |
| Prop. 5.4.2 | naive family on all 76: not flat on the 11 obstructed strata; on the other 65 it is flat on 11 (θ = 0; all of dimension 0) and not on 54 (θ ≠ 0); flat at q_ij = −1 (i < j) | `strata/t6_flat.m` | `strata/logs/t6_flat.log` (`T6STRATA`, `T6POINT`) | exact | ✓ (log) |
| Rem. 5.2.3 | Grimley Thm 3.9 **as printed**: 132 disagreements in ranks (117 in joint spans), 0 at Q = 1 | `strata/grim.m`; `strata/grimfix/harness.py` | `strata/logs/gr_*.log` (`GRIMDONE`); `grimfix/logs/printed_modp.log` | exact; mod p | |
| Lemma 5.2.1, Rem. 5.2.3 | the printed Lemma 3.7 is not a homotopy for n ≥ 2; the corrected one is (n = 2, deg ≤ 6; n = 3, deg ≤ 4; n = 4, deg ≤ 3) | `strata/grimfix/homotopy_exact.py` | `grimfix/logs/lemma37_exact.log` | exact over ℤ[q^{±1}] | ✓ |
| Thm 5.2.2 | **corrected** Thm 3.9 (closed form Q′): 0 disagreements in all ranks, joint spans and Q = 1 cases | `strata/grim_corrected.m` (`run_magma.sh grim_corrected gc`); `grimfix/corrected.py`, `closedform.py` | `strata/logs/gc_*.log` (`GRIMCORRDONE`, `JOINTSPANS`); `grimfix/logs/corrected_modp.log`, `closedform_identity.log` | exact (Magma); mod p (Python) | ✓ |
| Thm 5.2.2 | Negron–Witherspoon with a numerically solved homotopy: 0 disagreements (independent of the closed form) | `strata/grimfix/nw.py` | `grimfix/logs/nw_*.log` | mod p | |
| Prop. 5.3.1, Thm 5.3.2 | in the basis −(⟨β⟩/⟨α⟩)^{1/2} x^α ε*_β the corrected bracket is π_Q{ , } up to signs ±1 on every locus (incl. weight 0; = −Schouten at Q = 1; weight 0 × 0 vanishes) | `strata/grimfix/universal_check.py` (`residual.py`, `universal.py`, `ansatz.py` found μ) | `grimfix/logs/universal_check.log` | exact over ℤ[q^{±1}] | ✓ |
| Thm 5.3.2 | a diagonal rescaling exists on all 2105 strata (weight 0 included); signs ±1 suffice, also with the signs of the six classes E_ij held fixed (all 2105); the stratification refined by target weights is the same 2105 strata (so: every Q) | `strata/grimfix/exact_gauge0.py`, `signs.py`, `refined.py` (`cyc.py`) | `grimfix/logs/gauge0_exact_*.log`, `signs_*.log` (`SIGNS`: `solvable with E_ij fixed`), `refined.log` | exact over ℚ(ζ_N)(t) | ✓ (sample) |
| eq. (1), Cor. 5.3.4 | [u, e_γ] = 0 for u tangent to the stratum, from the formula (8232 cases) | `strata/grimfix/cross.py` | `grimfix/logs/cross_*.log` | exact | |
| Thm 5.2.2, Lemma 5.2.1 | closed form Q′ = mechanical composition, weight 0 included (3600 pairs); Lemma 3.7′ also for n = 5, 6 | `strata/grimfix/closedform_all.py`, `homotopy_exact.py` | `grimfix/logs/closedform_all.log`, `lemma37_more.log`, `lemma37_n5.log` | exact | |
| Rem. 5.2.3 | the printed Lemma 3.7, with either reading of its second index range (1 < k ≤ l as stated, 1 ≤ k < l as in its proof), is not a homotopy | `strata/grimfix/homotopy_exact.py` (`printed`, `literal`) | `grimfix/logs/lemma37_variants.log` | exact over ℤ[q^{±1}] | ✓ |
| (superseded) | mod-p greedy rescaling search (reported 32 failures: an artifact) | `strata/grimfix/gauge_branch.py` | `grimfix/logs/gauge_branch.log` | mod p | |
| Prop. 6.1, Lemma 2.2.4 | F₁, F₂, F₃⁻, G, D₁–D₆: HH²₀ = family rank ⇒ component, at two rational points each | `certificates/ks_all.m2` (`ks_lib.m2`) | `certificates/ks_all.log`: 24 × `COMPONENT` | exact at points | ✓ |
| Prop. 6.2, Rem. 6.3 | Ore forms: 24 orderings, diamond lemma; conditions on Q (and C) cut out the stratum (D₄: both cosets) | `certificates/ore_forms*.m2` (`ore_lib.m2`) | `certificates/ore_forms*.log` | exact over ℚ(Q, t, s) | |
| Rem. 6.4, Table 6, Rem. 6.5 | F₃^±, G, J: supports, flatness | `strata/flat.m`, `kuranishi/` (classes b0047, b0048) | `strata/logs/fl_*.log`, `kuranishi/logs/b0047.log`, `b0048.log` | exact | |
| Lemma 7.3.3, Prop. 7.3.4 | Jordan stratum B_J: obstruction rank 3, dim HH²₀ = 12 (6 + 3 + 3), quadratic obstruction = 2 × 2 minors | `dim2/jordan_obstruction.m` | `dim2/jordan_obstruction.log` | exact over ℚ(q₁₂, q₁₃, q₂₃) | |
| Table 9, Prop. 7.7.1(1), App. B | flatness of D₁–D₇: naive families flat; D₆: corrected family flat, C solved exactly | `dim2/d2.m`, `dim2/t6corr.m` | `dim2/logs/d2_*.log`, `dim2/t6corr.log` | exact | |
| Prop. 6.1, 7.7.1(2) | D₇ (all three cosets) and D₈ are components: tangent-space certificate at two rational points | `certificates/ks_D78.m2`, `certificates/ks_D7z.m2` (ℚ(ζ₃)) | `certificates/ks_D78.log`, `ks_D7z.log` | exact at points | ✓ |
| Rem. 7.7.3 | Ore conditions of the corrected D₆ = its flatness; the pole of C | `certificates/poleC_D6.m2` | `certificates/poleC_D6.log` | exact | |
| Rem. 6.3(6), App. B | Hilbert functions of A₃ (through degree 6) and D₇ (through degree 5) at two rational points of the stratum; point scheme of A₃ (Hesse cubic) smooth at three rational points | `certificates/ore_forms_D7.m2` | `certificates/ore_forms_D7.log` | exact at points | |
| Rem. 7.7.4, App. B | Hilbert function of D₈ through degree 5 at three points | `families/d8_family.m2` | `families/d8_family.log` | exact | ✓ |
| Rem. 7.7.4 | D₈ with t₁, t₂, t₃ free: degree-three rank 44 over ℚ(u, v, t₁, t₂, t₃); t₂ = t₃ = −1, t₁ = 2vs/u gives the printed relations | `families/d8_free.m2` | `families/d8_free.log` | exact | ✓ |
| Table 5, Lemma 2.2.4 | dim T_R M, orbit dimension and parameter derivatives at one member of each family (all cosets); they span T_R M | `code_for_repo/ingalls_nookala_checks.py --families` | printed: `tangent`, `orbit`, `orbit+params`, `D7 twisted` | exact | ✓ (needs SymPy) |
| Prop. 4.1, Table 2, §5.3–5.5, Rem. 7.7.3 | independent recomputation: strata, 13 strata of dimension 2 up to S₄ and Galois, Lemma 5.2.1 (2640), 6120 coefficients, sign systems (all 2105, E_ij fixed), 1476 obstructed cases, D₆ cosets (θ ≠ 0 on 54, θ = 0 on 11) | `code_for_repo/ingalls_nookala_checks.py --bracket` | printed | exact | |
| §5.5 | 585 cases (pair, component): 165 obstructed, 372 flat, 48 unobstructed with a naive family that is not flat (24 on D₆, 12 on D₈, 12 on B′); on strata of dimension ≥ 2: 45, 168, 48 | `strata/analyse1.py` | `strata/logs/analyse1.out` (615 tests including the 30 cases γ = δ; `SPLIT48`) | exact | ✓ |
| Table 8, §7.2, Prop. 7.2.1 | the 162 strata of dimension two form 13 S₄-orbits (sizes, supports) and are the strata of `branches.json`; the column of components recomputed from the rule of Thm 7.1.2 | `strata/table8.py` | `strata/logs/table8.log` (`TABLE8 ... ALL OK`) | exact | ✓ |
| Table 8, App. B; Lemma 7.4.5 | independent check of Table 8 (13 orbits, 162 cosets, the 244 rank-four pairs and triples); the cubic overlap identities of Lemma 7.4.5 | `code_for_repo/Codim4_checks.py` | `code_for_repo/logs/Codim4_checks.log` | exact | ✓ (needs SymPy) |
| Thm 7.1.2, App. B | the quadratic equations of the tangent cone, computed from the rank condition alone, agree with the ideal K, at one random point of each stratum of dimension ≥ 2 except B″ and the Jordan stratum | `code_for_repo/cone.py` | `code_for_repo/logs/cone.log` | mod p | ✓ |
| Prop. 7.4.1, App. B | on B′ the pair (−1,−1,1,1), (0,2,−1,−1) lifts to second but not to third order (and does lift if α + β = 0) | `code_for_repo/order3.py` (imports `cone.py`) | `code_for_repo/logs/order3.log` | mod p | ✓ |
| Prop. 7.5.1; display after Lemma 7.3.3; Lemmas 7.4.4, 7.4.5 | the computations done by hand: the subgroups h and eigenspaces, R ∩ (U⊗U), the cosets of D₇; the bracket of the Jordan classes; the identities for yx = xy + x²; the last step of 7.4.5 | `code_for_repo/hand_checks.py` | `code_for_repo/logs/hand_checks.log` (`HANDCHECKS`) | exact | ✓ (needs SymPy) |
| App. C | membership of our families in the maximal families of the classification; Nakayama strata | `crosscheck/membership/` | `memb_*.log` (`KRESULT`), `eta_*.log` (`KETA`) | exact | |
| App. C | D₈ is dense in st114_222_6 (at two rational points the tangent space has dimension 8, spanned by the derivatives of the family and of GL₂×G_m²) | `crosscheck/d8_dense.m2` | `crosscheck/d8_dense.log` | exact at points | |

## Not used in the paper; kept as independent checks

The paper (v13) no longer cites the relative Kuranishi computations, the second-order cones (b0027, b0028, b0031, b0032,
b0036, b1193) or the screens in `crosscheck/screen` and `crosscheck/degen`. Completeness is proved by Thm 7.1.2 and
Prop. 7.2.1, 7.3.4, 7.4.1 (Thm 7.6.1 and 7.7.2), and the components are shown to be distinct in Prop. 7.5.1.

| Statement (v13) | Content | Script(s) | Log / output | Field | Check |
|---|---|---|---|---|---|
| (dimension ≥ 3, Kuranishi) | relative Kuranishi charts of the strata of dimension ≥ 3 | `kuranishi/make_kur.py` → `kuranishi/jobs/`, `kur_lib.m2` | `kuranishi/logs/b000*.log`, `b0047.log`, `b0048.log` (`KURVERDICT DONE`) | exact over the stratum function field | |
| (b1193) | stratum of ±(−1,−1,1,1) (b1193): 3 components through K_Q, fibre dims 6, 5, 5 | `kuranishi/exact/b1193_qq.m2`; `kuranishi/jobs_gen/b1193_s*.m2` | `kuranishi/exact/b1193_qq.log` (`COMP fibre dim`); `kuranishi/logs_gen/` | exact at a rational point; mod p | ✓ |
| (D₈) | D₈ = the generic component of the fixed-coordinate Kuranishi fibre of b0028 over ℚ(u, v); flat in degree 3 over ℚ(u, v, s); Hilbert function through degree 5 at three points | `kuranishi/jobs_pt/b0028_fam.m2`, `families/d8_family.m2`, `certificates/ks_D78.m2` | `kuranishi/logs_pt/fam/b0028_fam.log`, `families/d8_family.log` | exact | ✓ |
| (dimension 2) | b0031 (class of D₇): 6 components, 5 through K_Q | `kuranishi/exact/b0031_qq.m2` | `kuranishi/exact/b0031_qq.log` | exact at a rational point | |
| (dimension 2) | b0027: outside q₁₂ = −1 the fibre has dimension 1, so no further component | `kuranishi/jobs_pt/b0027_sat4_*.m2` | `kuranishi/logs_pt/sat/` (`PTVERDICT dim 1`; `p 0` = exact) | exact at 4 rational points; mod p at 3 | |
| (dimension 2) | relative Kuranishi of b1193, b0031, b0032 at a random point | `kuranishi/jobs_gen/` (`kur_gen_lib.m2`) | `kuranishi/logs_gen/` | mod p | |
| (dimension 2) | second-order cones of b0027, b0028, b0036; corrected families per subset | `dim2/cone.m`, `cone_sum.py`, `dim2/corr.m2` | `dim2/logs/cone_*.log`, `corr_*.log` | cones exact over the stratum, decomposed at a point; `corr` mod p | |
| (dimension 2) | dimension of the fixed-coordinate fibre for D₈ | `kuranishi/jobs_pt/b0028_*.m2`, `b0027_t1_*.m2` | `kuranishi/logs_pt/t1/`, `b0028_p.log` | mod p (and exact at points) | |
| (D₄ cosets) | independent check of part of the count of eleven: the two cosets of D₄ (b1198, b1199) are not related by a permutation or Galois conjugation | `strata/d4cosets/d4_perm.py` | `strata/d4cosets/d4_perm.log` | exact over ℚ | ✓ |
| (comparison) | screens: in_w of the 91 families (only F₁ has interior K_Q points); degenerations of F₂, F₃₀, F₈₅ (control F₁₅) | `crosscheck/screen/`, `crosscheck/degen/` | `inw_screen_5.log`, `screen/logs/`, `degen/run_*_s*.log` | random points | |

The classification compared with in Appendix C is C. Ingalls, *A classification of four-dimensional Koszul
Artin–Schelter regular algebras whose Nakayama automorphism has distinct eigenvalues*, with companion repository
https://github.com/ColinIngalls/ArtinSchelterRegular (release v1.0-dim4, doi:10.5281/zenodo.24792643).
