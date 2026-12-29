# PC-16102 · Computable compiling bounds and full spectral norms for SU(d)

**Partial Result** · [PC-016102](https://openrsi.foundation/openrsi-physics/commons/p/PC-016102/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Results

[The proof](proof.md) uses positive words, the operator distance, and normalized Haar measure. Gate entries are supplied by algorithms for rational approximations. An algebraic value at each sequence index need not have a uniformly available exact algebraic description.

* **Compiling bounds.** For each fixed dimension and each size with at least two generators besides the identity, the sequence question and the Turing procedure question have the same answer. Both are equivalent to logarithmic efficiency for **every** universal tuple in that dimension, including those with noncomputable entries. If this fails, one computable sequence of algebraic, gapped inputs forces any sequence of valid coefficients to compute the halting set. See Theorem 1.
* **Gap bounds.** Theorem 2 gives the corresponding characterization for strictly positive lower bounds on gaps. Banach–Mazur computability of the full norm would imply a gap for every real universal tuple in that dimension.
* **An exact full norm.** For the 31-entry list consisting of the identity and the positive-real quaternion shell of norm squared 29, normalized to unit length, the full norm is $(1+102/\sqrt{29})/31$. All balanced moments together give at most $(1+2\sqrt{29})/31$. Theorems 3–4 certify three families, one allowing ten arbitrary extra gates. All admit $q=22$ for every offset $M\ge1$.
* **The effect of central signs.** By Theorem 5 the possible full norms from signing the same increasingly mixing projective lists in $SU(2)$ approach the entire interval $[0,4/(3\pi)]$. Each signing leaves every balanced moment unchanged.
* **Exact finite moments with control of every other block.** Theorem 6 gives a finite rational construction in every dimension. Corollary 6.1 prescribes the representation determining the norm. Corollary 6.2 realizes any rational full norm strictly between 0 and $4/(3\pi)$ on $SU(2)$, with arbitrarily small projective norm and any prescribed finite number of balanced moments exactly equal to Haar.

**What remains open.** The equivalence does not decide universal logarithmic efficiency. The full-norm algorithms apply under specified hypotheses. The arguments do not decide Banach–Mazur computability on unrestricted fixed-size universal lists. Varying the central signs changes the input matrices, and the asymptotic constructions allow the list size to grow.

## Reproduction

[verify_all.py](verify_all.py) uses only the Python standard library, exact integers and rational numbers. It runs in a single process and thread without network or data files. The expected stdout is [verification_output.txt](verification_output.txt).

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The first command must exit successfully with all 12 altered certificates rejected. The comparison must be silent and return status zero. Each control targets a named inequality or hypothesis. A failed sufficient test, such as the volume estimate at 21, does not imply the underlying coefficient is inadmissible.

The verifier enumerates the three shells, checks the squared Hilbert–Schmidt bounds both by a character recurrence and by direct symmetric powers, proves the rational inequalities used to control the infinite tail, and checks the length estimate. It also checks the sign threshold and evaluates the polynomial integral at $m=12$ two ways. It verifies finite arithmetic. The external arithmetic theorem on the sphere, the general analytic arguments and the computability reductions are justified in the proof and cited sources. The large lists in Section 7 need not be materialized for these checks.

## Public record

On 2026-12-30 the [Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-016102/) displayed open status, an evidence rating of E1, and a last-check date of 2026-12-19. The public statement asks about positive words and the full mean-zero operator norm on the special unitary group.

Searches of the two public repositories on that date returned no matching issues or pull requests in titles, bodies or comments, including closed records. The links repeat each identifier search. A further search used the phrase “Computable logarithmic compiling bounds”. These are search results, with no guarantee of exhaustive indexing or originality.

| Repository | Short ID | Six digits | Seven digits |
| --- | --- | --- | --- |
| Physics Commons | [PC-16102](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=in%3Atitle%2Cbody%2Ccomments+%22PC-16102%22) | [PC-016102](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=in%3Atitle%2Cbody%2Ccomments+%22PC-016102%22) | [PC-0016102](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=in%3Atitle%2Cbody%2Ccomments+%22PC-0016102%22) |
| OpenRSI Physics | [PC-16102](https://github.com/OpenRSI-Foundation/openrsi-physics/issues?q=in%3Atitle%2Cbody%2Ccomments+%22PC-16102%22) | [PC-016102](https://github.com/OpenRSI-Foundation/openrsi-physics/issues?q=in%3Atitle%2Cbody%2Ccomments+%22PC-016102%22) | [PC-0016102](https://github.com/OpenRSI-Foundation/openrsi-physics/issues?q=in%3Atitle%2Cbody%2Ccomments+%22PC-0016102%22) |

## Computability and generation

- [Feynman Meets Turing](https://inspirehep.net/files/8fa5711fbea66b305976649e0f3065c6#page=15), §VII, Proposition 3 and Theorem 3, studies effective lower estimates for optimal coefficients. Its special-unitary obstruction to computable majorants assumes the existence of a computable universal family outside the specified growth class. The construction allows a larger list size. Section VII-A discusses the corresponding obstruction for norm estimation.
- [A zero–one law for the spectral gap property of pairs in SU(2)](https://arxiv.org/pdf/2603.17869#page=5), proof of Theorem 1.2 and Remark 4.1, gives a topological argument. A dense gapless pair would imply a comeager set of gapless tuples by considering the tuples in its dense subgroup and countably many open almost-invariance conditions. This addresses Baire category. It does not supply an algorithm for the norm.
- [Large sets of generating tuples for Lie groups](https://arxiv.org/pdf/2106.11955#page=8), Theorem 2.4, establishes openness of dense generation for compact connected semisimple linear Lie groups. [How to check universality of quantum gates?](https://arxiv.org/pdf/2111.03862#page=4), Theorem 2, gives a projective universality test by comparing centralizers in a finite balanced tensor power. In $SU(d)$ a closed subgroup surjecting onto the projective quotient has finite index, so connectedness forces it to be the whole group.
- [A Spectral Gap Theorem in SU(d)](https://arxiv.org/pdf/1108.6264#page=2), Theorem 1, gives a spectral gap for finite algebraic generators of a dense subgroup. A gap existence theorem alone leaves open how to approximate the norm from above.

## Full and projective spectra

- [Hecke operators and distributing points on the sphere II](https://ma.huji.ac.il/~alexlub/PAPERS/Hecke%20Operators%20and%20Distributing%20Points%20on%20S2%20II.pdf#page=3), §2, equations (2.2)–(2.5) and Theorem 2.1, bounds the unnormalized rotation sum on the nonconstant spherical harmonics by $2\sqrt p$ for primes $p\equiv1\bmod 4$. These harmonics include all nontrivial irreducibles of $SO(3)$, hence the even positive degrees for $SU(2)$. Changing the signs of the lifts preserves this estimate. A separate argument is needed in odd degree.
- [Efficient Discrete Approximations of Quantum Gates](https://arxiv.org/pdf/quant-ph/0111031#page=3), Theorem 1, derives logarithmic length from a norm gap by testing against small balls. Lemma 2 states the full symmetric six-step norm $\sqrt 5/3$ for one particular choice of $SU(2)$ lifts at $p=5$, before the addition of an identity step.
- [Spectra of elements in the group ring of SU(2)](https://ems.press/content/serial-article-files/31464?nt=1#page=3), Theorem 1.1, gives bounds on the high-degree limit superior for certain quaternionic sums. The Ramanujan assertion in Remark 1.2(1) requires care about lifts. An arbitrary choice of signs can change the defining block while leaving the spherical operator unchanged.
- [Spectral gaps and slow modes of Pauli rotations and random quantum circuits](https://arxiv.org/abs/2609.40164v3), §3, Theorems 3.1 and 3.6 and Corollary 3.5, gives a continuous Pauli walk with distinct full and projective gaps for at least four qubits. A central scalar cancels from $U^{\otimes t}\otimes\overline U^{\otimes t}$. Theorem 4 here gives a finite list for which the balanced expression in [Feynman Meets Turing, Eq. (10)](https://inspirehep.net/files/8fa5711fbea66b305976649e0f3065c6#page=17) strictly underestimates the full special-unitary norm.

The sources checked here did not yield an unconditional resolution of the card for arbitrary computable lists.
