# Components of the moduli of 4-dimensional AS-regular algebras through quantum polynomial rings — code

Repository: https://github.com/ColinIngalls/kq-components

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
| SymPy | 1.14.0 | `code_for_repo/ingalls_nookala_checks.py`, `Codim4_checks.py`, `hand_checks.py` |

Run every script from its own directory: all paths are relative. Each script comes with the log it produced, either
next to it or in a `logs/` directory beside it. M2 scripts print to stderr or flush stdout, so `M2 --script foo.m2 >
foo.log 2>&1` gives the log. Run Magma scripts as `magma foo.m < /dev/null`.

## Quick check

```sh
./verify_quick.sh    # 26 checks (Python + Macaulay2, no Magma; three need SymPy), a few minutes; leaves the checkout unchanged
```

## Map from the paper to the code

**`MANIFEST.md`** maps every computational statement of the paper (numbering of the 37-page draft of 30 December 2026) to its script, its log and
the line to look for, and says whether it is exact, exact at points, or mod p. **`REPRODUCE.md`** lists software
versions and rerun commands.

"Exact" means the computation is over Q, Q(ζ_N), or a function field over them, so its output is a proof. "Mod p" means
the computation is done at a random point modulo a large prime, which is correct with high probability. The paper states
those results as conjectures, evidence or checks of proofs done by hand. The mod-p computations are:

- the tangent cone quadrics and the third-order obstruction on B' (`code_for_repo/cone.py`, `order3.py`; App. B);

- relative Kuranishi schemes of b1193, b0031, b0032 at a random point (`kuranishi/jobs_gen/`, `logs_gen/`);
- the fixed-coordinate fibres of b0027 / b0028 at the random points (`kuranishi/logs_pt/*_p.log`, `sat/b0027_sat4_v4,v5`, `t1/`);
- corrected-family flatness per subset (`dim2/corr.m2`, `dim2/logs/corr_*`);
- the Python reruns of the Grimley comparison and the comparison with the logarithmic bracket (`strata/grimfix/`;
  the corrected formula is also checked exactly in Magma, `strata/grim_corrected.m`, `strata/logs/gc_*.log`).

### Grimley's bracket formula (`strata/grimfix/`)

Grimley's Thm 3.9 (arXiv:1606.01727) as printed disagrees with the exact obstruction ranks in 132 of 19,674 cases.
`strata/grimfix/` locates the cause: three exponents in the homotopy of her Lemma 3.7 (`homotopy_exact.py`: the printed
map is not a homotopy for n ≥ 2, the corrected one is, exactly over Z[q^±1]) and two boundary terms dropped in the proof
of Thm 3.9. With both corrections (`corrected.py`, closed form `closedform.py`, Magma `../grim_corrected.m`) the formula
agrees with all ranks and all 18,602 joint spans. `nw.py` recomputes the Negron–Witherspoon bracket with a homotopy
solved numerically; `gauge_branch.py` compares with the logarithmic bracket π_Q{ , } branch by branch.

With the corrected formula, Theorem 5.3.2 (the bracket on HH²₀ is π_Q{ , } up to signs) holds for every Q:
`universal_check.py` (exact over Z[q^±1]: in the basis −(⟨β⟩/⟨α⟩)^{1/2} x^α ε*_β, ⟨a⟩ = ∏_{k<l} q_kl^{a_k a_l}, the bracket is
π_Q{ , } up to signs ±1), `exact_gauge0.py` + `signs.py` (exact on each of the 2105 strata: the signs are absorbed),
`refined.py` (the same 2105 strata cover every Q), `cross.py` (the cross terms [u, e_γ] vanish).

### The two cosets of D4 (`strata/d4cosets/`)

`d4_perm.py`: no permutation of the variables maps one torsion coset of D4 into the other (exact over Q); the number of
q_ij equal to 1 (1 versus 0) separates them.

### Comparison with the classification of 4-dimensional quadratic AS-regular algebras (`crosscheck/`)

These scripts compare our families with the 91 maximal families of C. Ingalls, *A classification of four-dimensional
Koszul Artin–Schelter regular algebras whose Nakayama automorphism has distinct eigenvalues* (code and data:
https://github.com/ColinIngalls/ArtinSchelterRegular, release v1.0-dim4, doi:10.5281/zenodo.24792643). They need data
from that project; the parts needed here are in `crosscheck/data/` (relations and metadata of the 91 families). They do
not enter any proof.

| content | script(s) | output |
|---|---|---|
| Magma files of all our families (input to the membership test) | `families/magma/Nook*.m` | |
| exact membership of each family in a classification component (superpotential, η, stratum) | `crosscheck/membership/` (`mk_memb.py`; needs the classification code, `CLASSIFY_DIR`) | `crosscheck/membership/memb_*.log`, `eta_*.log` |
| D8 is dense in the classification component st114_222_6 | `crosscheck/d8_dense.m2` (+ `st114_222_6_ideal.m2`) | `crosscheck/d8_dense.log` |
| boundary screen: initial subspaces in_w of the 91 families; only F1 has interior K_Q points | `crosscheck/screen/` (`inw_screen.py`, `kqscreen.m2`) | `inw_screen_5.log`, `screen/logs/` |
| block-aware degeneration screen of F2, F30, F86 (control F15) | `crosscheck/degen/` (`mk_degen.py`, `degen_lib.m2`, `run_*.m2`) | `run_*_s*.log` |

## Independent review checks (`code_for_repo/`)

`ingalls_nookala_checks.py` was written by ChatGPT as part of its review of a draft of the paper (30 pages, 29 December
2026). It does not use the code of this repository and reads no files: it recomputes the strata, the printed circle
formula, the composition from the diagonal and the homotopy, the sign systems, and the family and tangent space checks
(Table 5). It needs Python 3.10+ and SymPy 1.14.0; `--bracket` and `--families` run one half.

`Codim4_checks.py`, also written by ChatGPT, checks the 13 S4-orbits and 162 strata of dimension two (Table 8), the
244 rank-four pairs and triples, and the overlap identities of Lemma 7.4.5 (SymPy 1.14.0). `cone.py` computes the
quadratic equations of the tangent cone from the rank condition alone and compares them with the ideal K of Thm 7.1.2;
`order3.py` (which imports `cone.py`) computes the third-order obstruction on B'. Both use one random point of each
stratum modulo 1000003 and need only Python 3. Their outputs are in `code_for_repo/logs/`.

The relative Kuranishi computations (`kuranishi/`), the second-order cones (`dim2/cone.m`) and the screens
(`crosscheck/screen`, `crosscheck/degen`) are not used in the paper. They are kept as independent checks.

## Conventions

- Relations x_j x_i − q_ij x_i x_j for i < j, in the order of the pairs 12, 13, 14, 23, 24, 34. A relation matrix is
  6 × 16, with column 4(i−1)+(j−1) holding the coefficient of x_i x_j.
- A weight γ ∈ Z⁴ with |γ| = 0 labels a term x_k x_l added to the relation of (i, j), with γ = e_k + e_l − e_i − e_j.
  The torus G_m⁴ rescales its coefficient by t^γ.
- Stratum (called a *branch* in file names and code; its *support* is the *live set*): an irreducible component (a coset of a subtorus, often torsion) of the locus where a given set S of weights is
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

## Related code (credits)

- R. Nookala, *Extensions of truncated four generator polynomial rings*:
  https://github.com/RavaliNookala/Hochschild-cohomology-extensions (Macaulay2; the stratification and lattice counts of
  the first draft, reproduced by `strata/draft_counts.py`).
- F. LaRoche, *Hochschild cohomology and Kodaira–Spencer map*:
  https://github.com/RavaliNookala/Hochschild-cohomology-and-Kodaira-Spencer-Map (GAP).

Neither repository states a licence, so their code is linked here, not copied. Nothing in this repository is taken from
them.

## License and citation

Code: MIT (`LICENSE`).  Data and logs: CC BY 4.0 (`LICENSE-DATA`).  Citation: the paper above and this repository
(`CITATION.cff`), version 1.2.1, doi:[10.5281/zenodo.25782496](https://doi.org/10.5281/zenodo.25782496)
(all versions: doi:[10.5281/zenodo.25782495](https://doi.org/10.5281/zenodo.25782495)).
