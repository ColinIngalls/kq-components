# Components of the moduli of 4-dimensional AS-regular algebras through quantum polynomial rings — code

Code and data for the paper

> C. Ingalls, R. Nookala, *Components of the moduli of four-dimensional AS-regular algebras through quantum
> polynomial rings* (in preparation).

Let K_Q = k⟨x1..x4⟩/(x_j x_i − q_ij x_i x_j) be the quantum polynomial ring with parameters Q = (q_ij) ∈ T = G_m^6. Near a
Koszul AS-regular algebra, the moduli space of quadratic AS-regular algebras is the locus
rank[R⊗V ; V⊗R] ≤ 44 in Gr(6, V⊗V), modulo GL(V). This repository computes the irreducible components of that moduli
space which pass through the family f(T) of quantum polynomial rings:

- the stratification of T by the weights of HH²(K_Q)₀ ("live sets"), and HH² on every stratum;
- second-order obstructions, and a closed formula for them (the logarithmic bracket);
- relative Kuranishi charts over each stratum branch;
- explicit families, their flatness, and certificates that they are dense in components (Kodaira–Spencer / tangent-space
  certificate, Ore extensions).

The tools in `certificates/` (`ks_lib.m2`, `ore_lib.m2`) and `kuranishi/` (`kur_*_lib.m2`) are not specific to quantum
polynomial rings. They work for any quadratic algebra on four generators, given as a 6 × 16 relation matrix.

## Requirements

| software | version used | used for |
|---|---|---|
| [Macaulay2](https://macaulay2.com) | 1.25.06 | `*.m2`: Kuranishi charts, certificates, families, Hilbert functions |
| [Magma](http://magma.maths.usyd.edu.au) | V2.25-7 | `*.m`: exact HH² and obstructions over cyclotomic function fields |
| Python 3 | 3.13 (standard library only) | `*.py`: stratification (integer Smith forms), tables, bracket formula |

Run every script from its own directory: all paths are relative. Each script comes with the log it produced, either
next to it or in a `logs/` directory beside it. M2 scripts print to stderr or flush stdout, so `M2 --script foo.m2 >
foo.log 2>&1` gives the log. Run Magma scripts as `magma foo.m < /dev/null`.

## Quick start (each a few seconds, from the top directory)

```sh
(cd strata && python3 strata.py > /dev/null && python3 strata_table.py)   # 2105 branches; Table "strata": 1 2 4 10 21 29
(cd certificates && M2 --script ks_all.m2)   # every family of the paper's tables: "COMPONENT" twice each
(cd certificates && M2 --script ks_D78.m2)   # D7 and D8: exact flatness + component certificates
(cd families && M2 --script d8_family.m2)   # D8 explicitly over Q(s); Hilbert series 1,4,10,20,35,56
(cd kuranishi/exact && M2 --script b1193_qq.m2)   # exact Kuranishi fibre of the stratum of ±(−1,−1,1,1): 3 components
(cd strata && magma LO:=1 HI:=40 hh2_check.m < /dev/null)   # exact HH² at the generic point of branches 1..40
```

## Map from the paper to the code

"Exact" means the computation is over Q, Q(ζ_N), or a function field over them, so its output is a proof. "Mod p" means
the computation is done at a random point modulo a large prime, which is correct with high probability. The paper states
those results as conjectures or evidence.

| paper | content | script(s) | output | exact? |
|---|---|---|---|---|
| §4, Prop. *branches*, Table *strata*, App. A | 31 weights, their characters; 2105 branches, 674 live sets; classes up to S4 by codim and dim HH²₀ | `strata/strata.py`, `strata/strata_table.py`, `strata/draft_counts.py` (the first draft's lattice count) | `strata/branches.json`, `branches_data.m`, `logs/strata.out` | exact (integer) |
| Rem. *hh2check*, Prop. *generic* | HH²(K_Q)_{0,γ} for all 31 weights at the generic point of all 2105 branches; support = live set; unit terms span | `strata/hh2_check.m` (`run_magma.sh hh2_check hh2`) | `strata/logs/hh2_*.log` (HH2B lines) | exact |
| Prop. *single*, Table *pairs* | single-weight families flat; naive pair families flat or not | `strata/flat.m` + `flat_tests.m` (615 tests), `strata/pairs.py`, `strata/tables.py` | `strata/logs/fl_*.log`, `pairs_generic.csv`, `logs/tables.out` | exact |
| §5.4 (direct test), Thm. *logbracket* | order-2 obstruction ranks for all 19 674 (branch, pair) tests; joint spans per target weight; the bracket formula agrees with all of them | `strata/task1.m`, `strata/task1w.m` (exact); `strata/bracket_b.py` (formula vs exact) | `strata/logs/t1_*.log`, `t1w_*.log`, `logs/bracket_b.out` | exact |
| Prop. *T6* | (0,−1,−1,2), (−1,0,2,−1): obstructed on exactly the 11 of 76 branches where the sum is live | `strata/analyse1.py` (reads the `t1` logs) | `strata/logs/analyse1.out` | exact |
| Rem. *grimley* | Grimley's Thm 3.9 as printed disagrees with the exact ranks in 132 cases; no one-factor variant fixes it | `strata/grim.m`, `strata/grim_var.m`, `run_var.sh` | `strata/logs/gr_*.log`, `grim_variants.log` | exact |
| Prop. *families*, Table *families* | F1, F2, F3⁻, G and D1–D6 are dense in components (HH²₀ = family rank at two rational points) | `certificates/ks_all.m2` (uses `ks_lib.m2`) | `certificates/ks_all.log` | exact |
| Prop. *ore*, Rem. *oreD* | Ore-extension forms (diamond lemma) of the families; conditions on Q | `certificates/ore_forms*.m2` (uses `ore_lib.m2`) | `certificates/ore_forms*.log` | exact |
| Prop. *T1stratum* | the stratum of ±(−1,−1,1,1) (class b1193) has exactly 3 components through K_Q | `kuranishi/exact/b1193_qq.m2` (rational point); `kuranishi/jobs_gen/b1193_s*.m2` (mod p) | `kuranishi/exact/b1193_qq.log`, `kuranishi/logs_gen/` | exact at a rational point |
| Lemma *obJ* | Jordan stratum: the quadratic obstruction on the 12 classes is the 2×2 minors | `dim2/jordan_obstruction.m` | `dim2/jordan_obstruction.log` | exact |
| §7.2, Table *dim2*, Prop. *dim2*(1) | D1–D5: naive families flat; D6: corrected family flat (C solved exactly) | `dim2/d2.m`, `dim2/t6corr.m` | `dim2/logs/d2_*.log`, `t6corr.log` | exact |
| Prop. *dim2*(2) | D7 (all three cosets) and D8 are components: tangent-space certificate at two rational points; D8 flat over Q(u,v,s) | `certificates/ks_D78.m2`, `certificates/ks_D7z.m2` (over Q(ζ₃)) | `certificates/ks_D78.log`, `ks_D7z.log` | exact |
| Rem. *poleC* | Ore conditions of the corrected D6 = its flatness; the pole of C | `certificates/poleC_D6.m2` | `.log` | exact |
| Rem. *D8* | D8 over its whole branch: the generic component of the fixed-coordinate Kuranishi fibre of b0028 over Q(u,v) | `kuranishi/jobs_pt/b0028_fam.m2`; `families/d8_family.m2` (Q(s), Hilbert function); `certificates/ks_D78.m2` | `kuranishi/logs_pt/fam/`, `families/d8_family.log`, `families/magma/NookD8full.m` | exact |
| §7.3, Conj. *combinatorial* (evidence) | relative Kuranishi schemes of the codim ≤ 4 classes: exact over the branch function field where that finished (`KURVERDICT` in `kuranishi/logs/`), otherwise mod p at a generic point | `kuranishi/make_kur.py` → `kuranishi/jobs/`; `kuranishi/jobs_gen/` (mod p, `kur_gen_lib.m2`); `kuranishi/exact/b0031_qq.m2` (D7 class, 5 components) | `kuranishi/logs/`, `logs_gen/`, `exact/*.log` | exact / mod p (as marked in the paper) |
| §7.3, the b0027 / b0028 triple | b0028: fibre with the 3 coefficients fixed has dimension 2 (D8); b0027: outside q12 = −1 it has dimension 1 at 5 points, so no further component | `kuranishi/jobs_pt/b0028_*.m2`, `b0027_sat4_*.m2` (saturation by c4 − 2), `b0027_t1_*.m2` (uses `kur_pt_lib.m2`) | `kuranishi/logs_pt/` | exact at 3 rational points + mod p at 2 |
| §7.3 (second-order cones, corrected families) | order-2 obstruction cone of each class; corrected-family flatness per subset S′ | `dim2/cone.m` (+ `cone_sum.py`), `dim2/corr.m2` | `dim2/logs/cone_*.log`, `corr_*.log` | cone exact over the branch, decomposed at a rational point; `corr` mod p |

### Comparison with the classification of 4-dimensional quadratic AS-regular algebras (`crosscheck/`)

These scripts compare our families with the 91 maximal families of a separate classification project. They need data
from that project; the parts needed here are in `crosscheck/data/` (relations and metadata of the 91 families). They do
not enter any proof.

| content | script(s) | output |
|---|---|---|
| Magma files of all our families (input to the membership test) | `families/magma/Nook*.m` | |
| exact membership of each family in a classification component (superpotential, η, stratum) | `crosscheck/membership/` (`mk_memb.py`; needs the classification code, `CLASSIFY_DIR`) | `crosscheck/membership/memb_*.log`, `eta_*.log` |
| D8 is dense in the classification component st114_222_6 | `crosscheck/d8_dense.m2` (+ `st114_222_6_ideal.m2`) | `crosscheck/d8_dense.log` |
| boundary screen: initial subspaces in_w of the 91 families; only F1 has interior K_Q points | `crosscheck/screen/` (`inw_screen.py`, `kqscreen.m2`) | `inw_screen_5.log`, `screen/logs/` |
| block-aware degeneration screen of F2, F30, F86 (control F15) | `crosscheck/degen/` (`mk_degen.py`, `degen_lib.m2`, `run_*.m2`) | `run_*_s*.log` |

## Conventions

- Relations x_j x_i − q_ij x_i x_j for i < j, in the order of the pairs 12, 13, 14, 23, 24, 34. A relation matrix is
  6 × 16, with column 4(i−1)+(j−1) holding the coefficient of x_i x_j.
- A weight γ ∈ Z⁴ with |γ| = 0 labels a term x_k x_l added to the relation of (i, j), with γ = e_k + e_l − e_i − e_j.
  The torus G_m⁴ rescales its coefficient by t^γ.
- Branch: an irreducible component (a coset of a subtorus, often torsion) of the locus where a given set S of weights is
  live. The generic point is Q = ζ^ρ u^E, over Q(ζ_N)(u_1..u_d). `strata/branches.json` lists for each branch its index,
  N, dimension, ρ, E and live set. `branches_data.m` and `dim2/d2_data.m(2)` hold the same data for Magma and M2.
- Class names `bNNNN` are branch indices (one representative per S4-orbit), as in the paper's comments.

## Libraries (for reuse)

- `certificates/ks_lib.m2` — at a point P of a family of quadratic algebras on 4 generators:
  - `tangentDim`: the tangent space of {rank[RV;VR] ≤ 44} (it checks rank 44);
  - `orbitRank`: the GL4-orbit tangent;
  - `hh2`: HH²(P)₀;
  - `familyRank`: the rank of the parameter derivatives modulo the orbit;
  - `ksCert(name, R, pt)`: prints "COMPONENT" when HH²₀ equals the family rank.

  `ksCertF` does the same over a number field (trailing variables are constants such as a root of unity). See
  `ks_test.m2` for a minimal example.
- `certificates/ore_lib.m2` — searches the orders of the variables for an iterated Ore extension presentation of a
  quadratic algebra, and checks the overlaps (diamond lemma) symbolically, over a field of rational functions.
- `kuranishi/kur_lib.m2` (exact, over the branch function field) and `kur_gen_lib.m2` (mod p, random point, gauge slice)
  — the relative Kuranishi scheme of K_Q over a branch. Unknowns: relation coefficients c of the weights in the N-span
  of S, and syzygy corrections Y. Its components are found by `minimalPrimes`.
  - `kur_pt_lib.m2`: the fibre over fixed values of some coefficients (`FIX`, `ZERO`, optional field `FIELD`, extra
    equations `EXTRA`). This is the fast way to obtain explicit families, such as D8.
  - Jobs are generated by `make_kur.py` from `strata/branches.json`.
- `strata/kq_lib.m` (Magma) — K_Q at a branch point, the degree-3 tangent space by weight, HH²_γ with unit-term
  representatives, the second-order map β mod B³.

## Running times

Everything in the quick start takes seconds. The full Magma runs (`run_magma.sh`, 8 chunks in parallel) take minutes
to a few hours on one machine. The relative Kuranishi jobs over the function field of the larger classes (b0005, b0027,
b0028, b0031, b0032, b0036, b1193) did not finish in > 90 GB; those classes were done by the mod-p (`jobs_gen`),
rational-point (`exact`) and fixed-coordinate (`jobs_pt`) routes instead.

## License and citation

(to be decided)
