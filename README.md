# Uniform conductor-dependent improvements toward the generalized Ramanujan conjecture over number fields

Peiwei Wu and Qian Peng  
December 27, 2026

[Read the manuscript](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [MIT license](LICENSE)

## Main result

For a unitary cuspidal representation $\pi$ of $\mathrm{GL}_n(\mathbb A_F)$, let $m_v(\pi)$ be the largest absolute real shift of a local parameter, keeping monodromy blocks intact. For each number field $F$ and $n\ge 2$, Theorem 1 gives

$$
\left(\frac12-\frac{1}{n^2+1}\right)-\sup_v m_v(\pi)
 \ \ge\ \frac{c_{F,n}}{\log(e+\log H(\pi))},\qquad c_{F,n}>0.
$$

The supremum includes ramified finite places and infinity. Equation (1) defines the height in terms of the finite conductor and the archimedean parameters. Corollary 10 allows the twist-invariant height $H(\operatorname{End}\phi_\pi)$. Including the absolute field discriminant makes the constant uniform in bounded field degree. The guaranteed saving tends to zero with increasing height. The paper gives no numerical value for the constant and leaves the generalized Ramanujan conjecture open.

## Reading guide

| Part | Sections | Results |
| --- | --- | --- |
| I | 2–9 | Proposition 2 controls a one-dimensional summand. The proof uses a pro-2 tower, a prime interval in the varying field and a weighted congruence estimate. Section 8 gives the five choices and limits, including the rounding loss in (42). Section 9 applies the estimate to the endomorphism parameter. |
| II | 10–17 | Residual and potentially abelian companions, degree-one traces and local comparison. Theorem 20 treats induction and certain tensors. Theorems 21 and 23 and Corollary 22 compare a given form with prescribed data under potential automorphy, including a CM symmetric-power application. |
| III | 18–23 | Stronger starting exponents in ranks two through four, orthogonal cases in ranks five and six, and a joint half-spin bound in ranks seven and eight. All the savings allow endomorphism height. Section 23 bounds the sum of four shifts by comparing exterior squares after cyclic base change. |
| IV | 24–30 | The lower relative densities in solvable Frobenius classes are at least $0.6264210595\ldots$ for one rank-three form and $0.2678614469\ldots$ for a pair. Sharpness concerns the stated moments and local root condition. The last sections give integrality tests and the split-prime mean. Theorem 35 gives a criterion independent of companions. Theorem 36 gives conditions for using adjoint first traces. |

The all-rank argument uses the [Luo–Rudnick–Sarnak bound](https://doi.org/10.1090/pspum/066.2/1703764) with the [Müller–Speh ramified extension](https://doi.org/10.1007/s00039-004-0452-0). The tower and prime-square arguments draw on [Dakota Charles Baker](https://doi.org/10.5281/zenodo.25553792) for rank two over the rationals. His real-place bound uses the arithmetic conductor. His finite-place results include strictness at each prime and a bound on the number of primes of bounded defect. At a non-tempered real place over the rationals the archimedean endomorphism height in rank two is bounded, so the height replacement also gives arithmetic-conductor dependence there.

[Yangbo Ye, Theorem 4.1 and (4.22)](https://arxiv.org/abs/2611.02071) already imply Theorem 14 and (46). Section 11 also gives a short proof by alternating products. The ordinary Selberg-class threshold corresponding to (53) appears in [Dominik M. B., Theorem 1(C)](https://doi.org/10.5281/zenodo.25200023). Section 13 treats projected meromorphic quotients.

The rank-three exponent $35/148$ and its constituent estimate occur in [Peng and Wu](https://doi.org/10.5281/zenodo.24895436) for unramified primes under a finite discrete-series hypothesis. The all-place application relies on [Gan, Shin and Takanashi, Corollary 3.11](https://arxiv.org/abs/2612.41383) and [Takanashi, Corollary 20.14](https://arxiv.org/abs/2612.41393). The rank-three density argument also uses [Gan, Theorem 1.3](https://arxiv.org/abs/2512.08307). These preprint inputs are separate from the proof of Theorem 1.

## Reproduction

Run the following in this directory with Tectonic and Python 3.8 or later. The bibliography is included in the source. The script uses only the Python standard library.

~~~sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

A successful run prints 13 groups marked PASS and exits with status 0.

| Calculation | Scope |
| --- | --- |
| Character, exponent and moment calculations | Exact Laurent coefficients, rational identities, signs and intervals. For the joint density the script checks the rational lower bound, bounds the derivative of the contraction and encloses the sharp moment constant from the measure and the polynomial majorant separately. |
| Prime-square sums | Full convolution at $(q,d)=(5,4),(7,6),(9,4),(9,8)$. Four larger examples start from the stationary reduction. |
| Field and local arithmetic | The relation inequality, shell exponents and balance for $4\le d\le128$, 256 and 1024, five rescalings and four coefficient windows. |
| Finite examples | Coset counts, finite trace examples, character projections, 2,600 triples of monodromy blocks, angular inversion on a grid, the half-spin weights and 816 comparisons with zero monodromy. |

The script does not certify a tower, establish uniform analytic estimates or prime theorems, prove automorphic transfer or descent, construct companions, establish that an extremal measure occurs for cusp forms, or check the general results on potential automorphy or split-prime means. No proof-assistant verification is claimed.
