# Fixed-energy intensity and translation estimates at square-root bandwidth

**Partial Result** for [Physics Commons PC-14871](https://openrsi.foundation/openrsi-physics/commons/p/PC-014871/)

**Sole contributor**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

For every entry law and variance profile in the question, the **one-point correlation converges at every fixed bulk energy**. With $X=N\rho_{\rm sc}(E)(H-EI)$ and any smooth compactly supported $h$,

$$
 \mathbb E\operatorname{Tr}h(X)=\int_{\mathbb R}h(t)\,dt+
 O_\epsilon(N^{-1/8+\epsilon}).
$$

The result allows discrete laws, including Bernoulli entries. It holds throughout $W=N^{1/2+o(1)}$. The proof gives the same estimate with overwhelming probability when averaging just over the diagonal, and for tests $s^{-1}h(\cdot/s)$ down to $s=N^{-1/4+\delta}$ with fixed small $\delta>0$. It also gives a version for spectral measures in deterministic directions.

For every fixed order $k$, the argument proves the following additional conclusions.

- Averaging the common center over $N^\theta$ spacings, for any fixed $0<\theta<1/4$, changes a smooth microscopic correlation test by at most $O_\epsilon(N^{-1/4+\theta+\epsilon})$. This reduces the fixed-energy question to a question about the relative gaps.
- The GOE limit holds for every fixed test whose integral along each simultaneous-translation line vanishes.
- The GOE asymptotic also holds when one coordinate is resolved at or below one spacing and the relative separations are tested jointly on a scale of $N^\tau$ spacings, $0<\tau<1/2$.

**Open part.** The limiting gap statistics on the scale of one spacing remain unidentified for general tests at $k\ge2$. Intensity and translation invariance alone are compatible with both GOE and Poisson statistics.

## Proof and context

[proof.md](proof.md) states the quantitative results and proves them. The main steps are a reflected extension of the variance profile onto shorter rings, a block difference estimate that verifies the required regularity without smoothness, and a differentiation formula for shifts of the whole spectrum. The last step uses independence and centering of the diagonal variables and works even when they have atoms.

The argument invokes [The Zigzag Strategy for Random Band Matrices, Theorem 3.3](https://arxiv.org/abs/2506.06441v1) within its fixed polynomial bandwidth margin on auxiliary rings. Short-volume comparisons and Gaussian translations have precedents in the [real Gaussian block model](https://arxiv.org/abs/2609.23389v1) and the [complex Gaussian block model](https://arxiv.org/abs/2611.15085v1). The proof details how the present hypotheses and conclusions differ.

The live card displayed **open** on 2026-12-30. Searches of public issue and pull request titles, bodies and comments in Physics Commons returned no matches for [PC-14871](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-14871%22+in%3Atitle%2Cbody%2Ccomments), [PC-014871](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-014871%22+in%3Atitle%2Cbody%2Ccomments) or [PC-0014871](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0014871%22+in%3Atitle%2Cbody%2Ccomments). A title search found no competing submission for this problem. These searches do not establish priority.

## Reproduction

Run with Python 3.9 or later from the directory containing the files.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[verify_all.py](verify_all.py) uses only the standard library, integers and exact rational arithmetic. It is single-threaded and reads no input files or network resources. The expected stdout is [verification_output.txt](verification_output.txt).

The nine check groups cover the reflected closure, the full block quadratic form, the flux and Green identities, the restricted resolvent identity, the diagonal differentiation formula, factorial trace combinatorics, multiplicity exponents, signed smoothing moments and scale inequalities. Each group has a negative control. The program fails if a corrupted case passes or fails for an unintended reason. These checks verify finite calculations. The analytic estimates and limiting argument in the proof require expert review.
