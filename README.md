# Vinogradov's Three-Primes Theorem with Almost Equal Summands Above 41/75

Peiwei Wu and Qian Peng  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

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
