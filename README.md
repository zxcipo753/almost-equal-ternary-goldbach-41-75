# Vinogradov's Three-Primes Theorem with Almost Equal Summands Above 41/75

Peiwei Wu and Qian Peng  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au) · [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25848376)

For every fixed $\theta > 41/75$, every sufficiently large odd integer $N$ is a sum of three primes satisfying

$$
N = p_1 + p_2 + p_3, \qquad |p_i-N/3| \le N^\theta \quad (1\le i\le 3).
$$

This improves the threshold $11/20$ of [Matomäki, Maynard and Shao](https://doi.org/10.1112/plms.12040). For example, $\theta=547/1000$ lies strictly between the two thresholds. The endpoint $41/75$ remains outside the theorem.

The [paper](main.pdf) applies [Guth and Maynard’s large-values estimate](https://doi.org/10.4007/annals.2026.203.2.6) to two sieve weights. A signed lower weight cancels the six- and eight-factor products left by the mean-value bounds. A separate majorant controls Fourier coefficients on short intervals. Section 10 shows how a relative density above $1/3$ in each fixed subinterval and residue class yields an exact representation. The [LaTeX source](main.tex) includes the bibliography.

## Reproducing the finite estimates

Run the following command in the directory containing the paper. The script uses only the Python standard library.

```sh
python3 -I -B -W error verify.py
```

The script checks the algebraic inequalities, the five-factor comparison at both boundary exponents, and the ordered cancellation coefficients for six and eight equal shares. It also tests the congruences for primes through 13 and the truncated sum inequality for primes through 7.

For the integrals in Section 9, integer and rational arithmetic give outward bounds on the moments, simplex volumes and Buchstab function. In particular, the script certifies

$$
3\alpha^- - \alpha^+ > 0.03759, \qquad
\alpha^-/\alpha^+ > 0.33759 > 1/3.
$$

A successful run ends with `PASS: finite inequalities and integral enclosures only.` The asymptotic estimates, general sumset inequality and compact-group transference argument are proved in the paper.

## Formalization

The accompanying release archive `almost-equal-ternary-goldbach-41-75-lean4-v101.tar.gz` formalizes selected components of the paper in Lean 4.35.0 with Mathlib (commit `56a00585`) under the namespace `AlmostEqual`, with exported proofs checked by `lean4export` 3.1.0, Lean's kernel, and `nanoda`. Theorem 1 (`AlmostEqual.VinogradovClaim`) remains open unconditionally in Lean: the archive proves a conditional reduction (`from_prime_models`, `main_reduction`, `from_local_limits`) relying on unproved analytic inputs (`PrimeModels`). The unnumbered compact-group lemma of Section 10.3 (`connected_triples`, `positive_triples`), the unnumbered corollary of Section 11 (`centred_prime`, `squares` under `AlmostEqualPrimes`), and finite sieve, logarithmic cancellation, $p=5/2$ restriction, Mellin polynomial, and lower-mass/interval-linkage estimates (`lower_mass_strict`, `density_margin`, with `bounds.py` matching `verify.py`) are proved in Lean. See `SCOPE.md` inside the archive for the statement-by-statement boundaries.

Because the archive unpacks directly into the current directory, extract it into a fresh subdirectory before checking its checksums, arithmetic enclosures, and stored proof audit:

```sh
mkdir -p lean4 && tar -xzf almost-equal-ternary-goldbach-41-75-lean4-v101.tar.gz -C lean4 && (cd lean4 && sha256sum -c SHA256SUMS && python3 -W error -IB bounds.py && python3 -W error -IB -O bounds.py && python3 -W error -IB audit.py && python3 -W error -IB -O audit.py recheck)
```
