# PC-4749 · Uniform boundary doubling for harmonic functions

**Partial Result** for [Physics Commons PC-004749](https://openrsi.foundation/openrsi-physics/commons/p/PC-004749/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

For the harmonic function and zero boundary patch in the question, write $H_p(r)=\int_{\Omega\cap B(p,r)}h^2$ and $N_p(r)=\log(H_p(2r)/H_p(r))$. The bound sought is uniform over boundary centers in the quarter ball and over all sufficiently small radii. It can depend on the function and the patch.

[The proof](proof.md) gives four results.

* **One scale, every dimension.** In a graph chart of radius $R$ and Lipschitz constant $\delta$ at $p$, put $Q=\log(H_p(R)/H_p(R/32))$. If $56\delta(d+25+Q)<1$, then $N_p(r)\le16(d+25+Q)$ for every $0<r\le R/64$. A neighborhood of $p$ inherits uniform boundedness.
* **An inverse-logarithmic condition.** In a fixed chart at each point let $\delta_j$ be the graph slope on the horizontal disk of radius $2^{-j}R$. The uniform conclusion follows if $\limsup j\delta_j<1/48$ at every point of the closed quarter patch. Theorem B gives a more general test. Section 4 exhibits an oscillating $C^1$ graph whose gradient modulus fails the Dini condition.
* **Rough graphs in every dimension.** Theorem C gives an independent criterion using the height needed to restore star-shapedness at each scale. It covers, for example, graphs $f(y)=-\sum_{m\ge1}2^{-m}|y_1-t_m|$ with distinct $t_m$ dense in $(-1,1)$, and finite-mass superpositions of such creases in arbitrary directions.
* **The entire planar case.** Theorem D allows any planar Lipschitz constant. It transfers interior doubling through a conformal map using a distortion estimate and subharmonicity.

The general question remains open here for $d\ge3$, including unrestricted small Lipschitz constant. A fixed positive slope bound alone need not meet the first test, since $Q$ depends on the solution.

## Main argument and prior results

Iterating the [known comparison for shifted balls](https://arxiv.org/pdf/2104.09012) can accumulate an unbounded loss. Theorems A and B use it only up to a scale where a single half-integer power weight controls all subsequent scales. The spectral gap for this weight gives an explicit tolerance for the coefficient perturbation after flattening. Theorem C instead uses a series at each center and interior balls to cross the scales where the required shift is large. This extends the use of [star-shaped comparisons for polytopes](https://arxiv.org/pdf/2403.00279) to graphs with infinitely many creases. The planar proof uses classical conformal reflection. Its role is to establish the card's proposed first step in full. The all-dimensional criteria are the principal contribution.

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004749/) displayed open status on 2026-12-30. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for `PC-4749`, `PC-004749`, `PC-0004749` and the boundary doubling title phrase returned no matching issue or pull request. These checks cannot establish priority.

## Verification

Run from the directory containing the files with standard Python 3.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses integers, rational arithmetic and sparse polynomial identities. It reads no external inputs, starts no worker threads and needs no packages or network access. [verification_output.txt](verification_output.txt) contains the expected stdout.

The verifier checks the spectral multiplier for all modes by nonnegative coefficient certificates, the absorption and radius inequalities, the comparison constants, and geometric series bounds. It also checks 2,048 finite scale histories, 54 exact weighted integrals of planar harmonic modes and 10 mixed-mode comparisons. Thirteen deliberately invalid changes must each fail at a specified check. The `REJECT` lines record those expected failures.

The computation audits algebra and examples. The weak formulation, analytic estimates, limiting arguments and geometric reductions in [proof.md](proof.md) require mathematical review.
