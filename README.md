# Vinogradov's Three-Primes Theorem with Almost Equal Summands Above 22/41

**Peiwei Wu and Qian Peng**  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
[Paper](main.pdf) · [LaTeX source](main.tex) · [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25848376)

For every fixed $\theta>22/41$, every sufficiently large odd integer $N$ admits a representation by primes

$$
N=p_1+p_2+p_3,\qquad |p_i-N/3|\le N^\theta\quad(1\le i\le 3).
$$

The result is unconditional. The threshold $22/41$ lies $5/984$ below $13/24$, so $\theta=0.537$ works. The theorem leaves the endpoint $22/41$ open and gives no effective starting value for $N$.

## The January 1, 2027 revision

The [original paper](https://doi.org/10.5281/zenodo.25848377) was first released on December 31, 2026 with threshold $41/75$. The [preceding revision](https://doi.org/10.5281/zenodo.25855643) retained that threshold. This revision lowers it by $31/3075$. The repository address and concept DOI remain the same.

The proof combines [Guth and Maynard’s large-values estimate](https://doi.org/10.4007/annals.2026.203.2.6) with a twisted fourth moment in the form of [Evans, Lemma 7.12](https://doi.org/10.1017/S0305004122000251). Sections 4–5 classify the exceptional products and cancel their coefficients in a signed lower weight. Sections 6–8 construct a separate Fourier majorant and bound its mass. Section 9 turns a relative density above $1/3$ into a representation of each target. Section 10 explains the strict inequality at the endpoint. Section 11 records a consequence for primes in centred intervals.

## Checking the calculation

The [verification script](verify.py) uses the Python standard library and exact integer and rational arithmetic. Run it from the directory containing the paper.

~~~sh
OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
~~~

The script checks numerical inequalities in the classification, the finite cancellation coefficients, all 127,154 admissible count vectors for the 827 coefficients of the majorant, and outward bounds for the sieve integrals. In particular it certifies

$$
3\alpha^- - \alpha^+ > 0.00508139,\qquad
\alpha^-/\alpha^+ > 0.33390225 > 1/3.
$$

The final line reads `PASS: finite inequalities, cancellation, signs and integral bounds only.` The general classification, asymptotic estimates and transference argument are proved in the paper. No Lean 4 formalization of the $22/41$ theorem is claimed.

Check the [SHA-256 manifest](SHA256SUMS.txt) before rebuilding the [source](main.tex). The PDF uses the revision date and a source-derived file identifier. The same build was reproduced locally with Tectonic 0.17.0. Other TeX or font distributions may give different PDF bytes.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
tectonic main.tex
~~~

The paper and accompanying files are available under [CC BY 4.0](LICENSE).
