# elliptic-torsion-counts

Code and computational notes for the paper

> Adrian Barquero-Sanchez, *Counting elliptic curves over Q with prescribed torsion by discriminant and conductor*, 2026.

The paper gives asymptotic formulas for the number of elliptic curves over Q with a prescribed torsion subgroup and a prescribed sign of the minimal discriminant, ordered by minimal discriminant and by conductor. This repository contains the scripts behind its numerical tables and behind the finite checks quoted in its proofs. Section, equation and table numbers below refer to the first arXiv version (December 2026).

## What the scripts do

| Script | Used in the paper for | Needs |
| --- | --- | --- |
| `verify_models.py` | The equations of Section 3, the torsion-point identities of Section 3.3, the table of Section 4.1, and the 2-adic tests of Section 4.3 | SymPy |
| `verify_sieve.py` | The exponent bookkeeping of Section 8 and the divisor identity behind the weight (8.1) | standard library |
| `comparison.py` | Proposition 9.1: the rigorous bounds for the height integral and for the local conductor factors | standard library, mpmath for one decimal estimate |
| `check_height_constant.py` | Remark 9.2: the lattice count for full two-torsion and the normalization at 3 | standard library |
| `convergence.py` | The exact counts of Table 2, of Remark 9.2 and of Table 5 | NumPy |
| `Three_torsion_check.py` | Exact counts, by sign, of curves with a point of order three (used by `convergence.py`) | standard library |
| `check_constants.py` | The constants of the four families with a logarithm (Section 6.3) | mpmath, SymPy |
| `compute.py`, `table.py` | Table 4, the numerical values of all the coefficients | cypari, SymPy, mpmath |
| `areas.py`, `local.py`, `products.py`, `families.py`, `check_roots.py` | Parts of the computation of Table 4 | as above |

The file [COMPUTATIONS.md](COMPUTATIONS.md) explains the formulas that the scripts implement. Recorded outputs are in [results/](results/).

## Running the checks

Use Python 3.10 or later, without the `-O` option, so that assertions are active. Run the commands in this directory.

    python -m venv .venv
    . .venv/bin/activate
    python -m pip install -r requirements.txt

    python verify_models.py
    python verify_sieve.py
    python comparison.py
    python check_height_constant.py
    python check_constants.py
    python Three_torsion_check.py
    python convergence.py

`convergence.py` takes several minutes. `Three_torsion_check.py` accepts other bounds as arguments, for example `python Three_torsion_check.py 1000000000000000000000` for X = 10^21.

## Reproducing Table 4

[Table 4 as CSV](results/coefficients.csv) gives eight decimal places. The first column encodes the trivial group by 1, a cyclic group of order n by n, and a product of cyclic groups by 2xm. Each group is the **entire** torsion subgroup. The two signs refer to the minimal discriminant, also in the conductor columns.

For each nontrivial group and sign, A and B are the coefficients of the discriminant expression X^(1/d) (A log X + B), and C is the coefficient of the conductor expression C X^(6/(6+d)). For trivial torsion only the two sums over signs, c_Delta and c_N, are tabulated; each multiplies X^(5/6). A blank is inapplicable and a printed zero is exact. The conductor asymptotics assume the height moment (HM) of the paper.

    python compute.py
    python compute.py --fine
    python table.py

The recorded runs used CPython 3.12 on Linux with cypari 2.5.7 (PARI 2.15.4), SymPy 1.14.0 and mpmath 1.3.0. Use **cypari**, which supplies its own PARI interface. To compare the supplied results and regenerate the CSV and the [LaTeX rows](results/rows.tex) without recalculating the integrals, run only the last command; it needs only the standard library. Full runs overwrite the corresponding files in `results/`. No external database of curves is used.

| Quantity | Base | Fine |
| --- | ---: | ---: |
| Gauss nodes per half interval | 80 | 160 |
| Decimal precision for regularized integrals | 40 | 48 |
| Initial depths at 2, 3, 5, 7 | 11, 6, 4, 4 | 12, 7, 5, 5 |
| Last prime treated directly | 101 | 257 |
| Tail expansion through powers of 1/p | 8 | 10 |

The two runs agree after rounding all 86 entries to eight places. The largest absolute difference in the supplied runs is below 2.5e-10. Agreement is a numerical diagnostic. There is no rigorous enclosure for the quadrature error, for the sampled constancy of the local reduction data or for the omitted Euler tail, and the paper does not claim certified error bounds for these entries.

### How the calculation works

* `families.py` supplies the Weierstrass equations, primitivity weights and marking multiplicities. The key 1 uses the short equation for all curves, since nontrivial torsion has lower order.
* `areas.py` integrates over four compact charts, split at the real roots. Both sign tests use the model discriminant F. `check_constants.py` uses regularized integrals in the four logarithmic cases.
* `local.py` calls PARI's `elllocalred` on one-variable charts at 2, 3, 5 and 7. It tests valuations by Taylor expansion. Near a simple zero it sums a geometric distribution and samples the reduction data on several shells. No singular curve is passed to PARI.
* `products.py` handles the primes above 7. It computes a finite Euler product, then expands the logarithm of the tail using Dirichlet characters and Hurwitz zeta functions. Its log-series coefficients are computed over the rationals.
* `compute.py` combines the real areas and local factors and divides by the marking multiplicity. It checks several known discriminant masses, the signed difference for cyclic three-torsion and the exact 2-to-1 ratio of its conductor constants.
* `check_roots.py` counts branches directly at all primes from 11 through 257 and repeats the product calculation with cutoff 401 and order 11.

The extra digits in `base.csv` and `fine.csv` are for comparison only. In the two files ending in `_factors.csv`, Dp and Cp are the local masses at p, C_above7 is the entire conductor product over primes above 7, and V_P and V_F are signed areas before dividing by the marking multiplicity. V_F is blank where the regularized formula or the separate short-equation formula is used. For key 1 the conductor area and local valuations both incorporate 16.

## The comparison of C3 and C2 x C2

Run `python comparison.py` to check the inequalities of Proposition 9.1. For the primitive short equation the height is max(4|A|^3, 27B^2); this normalization affects the limiting height ratio. The script bounds the defining real integral by monotone endpoint sums, using integer cube comparisons. For the conductor it bounds the factors at 2 and 3 and uses the first seven primes above 3, all later local ratios being strictly below one. The inequalities use integer and rational arithmetic only. The separate decimal estimate uses mpmath. Run `python check_height_constant.py` for the independent lattice count and the normalization at 3 discussed in Remark 9.2.

## Exact counts

`python convergence.py` prints the exact counts of Table 2, Remark 9.2 and Table 5, with the corresponding main terms. The counts are of curves whose torsion subgroup contains the given group. Its recorded output is [results/convergence.txt](results/convergence.txt). The conductor counts of Table 6 were read from the [LMFDB](https://www.lmfdb.org) and are not computed here.

## Scope

These scripts test components of the calculations and reproduce the tables. The proofs and the hypotheses of the asymptotic theorems are in the paper.

## Citation

If you use this code, please cite the paper above.
