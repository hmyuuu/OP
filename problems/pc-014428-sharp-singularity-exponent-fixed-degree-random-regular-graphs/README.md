# PC-14428 · Sharp singularity exponent for fixed-degree random regular graphs

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Full answer from prior literature, with a proposed extension to every fixed nullity.**

For a uniform labelled simple undirected $d$-regular graph on $n$
vertices, take $d\ge3$ fixed and $nd$ even. Let $Z$ be the multiplicity
of zero in its adjacency spectrum. The answer is **yes**. The sharp
exponent is $d-2$, and
$$
 \Pr(Z\ge1)\sim a_d n^{2-d},\qquad
 a_d=\frac{d!}{2}\left(\frac{d-1}{d}\right)^d .
$$
Two vertices with the same open neighborhood account for the leading
term. Their coordinate difference is a null vector.

## Status and attribution

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014428/)
showed open, E2 and expert review on 30 December 2026, with a last
check of 6 December. On 13 December the preprint
[*Singularity of random regular graphs*](https://arxiv.org/abs/2612.20674v1)
appeared. Its [Theorem 1.2](https://arxiv.org/pdf/2612.20674v1#page=1)
answers precisely this question. Its other results include a bound
on the shortest relation and an expansion for the singularity
probability. The card answer and the preprint's methods are prior work.

On 30 December searches of the public Physics Commons repository
found no competing issue under
[PC-14428](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-14428%22),
[PC-014428](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-014428%22)
or [PC-0014428](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0014428%22).
The search included open and closed issues, titles, bodies and comments.
Searches for the title phrase “Sharp singularity exponent” and the
preprint identifier also returned no issues. A separate pull request
search for the three IDs returned no matches. These checks describe
indexed results at that time. They cannot establish priority.

## What the extension adds

A graph with twins already has a short null vector. It may also have
other zero modes. The key question is whether those can occupy a large
part of the graph. [The proof](proof.md) bounds the union of the supports
of **all** zero modes. It removes the local nullspace by fixing selected
coordinates while preserving every terminal value and source relation.
This allows the preprint's analytical estimates to be applied even in
the presence of short relations.

* **Theorem A** bounds the probability that the whole support exceeds
  $l$ by $O_{d,l}(n^{-\lceil(l+1)(d-2)/2\rceil})$ for every fixed $l\ge1$.
* **Theorem B** gives a finite formula for the exponent and positive
  rational leading coefficient of each of $\Pr(Z=k)$ and $\Pr(Z\ge k)$.
  It uses at most $2k$ active vertices. The exponents eventually increase
  by $d(d-2)$ when $k$ increases by $2d-2$.
* **Theorem C** gives closed formulas in the cubic case. The exponent
  for both events is $\lceil3k/4\rceil$ for all fixed $k\ge1$.

For $d=3$ the first four leading terms illustrate the distinction.

| $k$ | $\Pr(Z=k)$ | $\Pr(Z\ge k)$ |
|---:|---:|---:|
| 1 | $8/(9n)$ | $8/(9n)$ |
| 2 | $104/(81n^2)$ | $104/(81n^2)$ |
| 3 | $1984/(2187n^3)$ | $2056/(2187n^3)$ |
| 4 | $8/(243n^3)$ | $8/(243n^3)$ |

The extra mass at threshold three comes from an isolated $K_{3,3}$.
It has six vertices and rank two. Its four zero modes occur at the
same polynomial order as three twin differences. The two-pair weight
$104/81$ already occurs in the preprint as an overlap correction.
The extension identifies when such configurations account for the
actual multiplicity, including the effect of possible additional modes.

## Reproducing the finite checks

Use Python 3.10 or newer. [The verifier](verify_all.py) uses only the
standard library, runs in one thread, reads no data files, and uses
integer, rational and modular arithmetic. It makes no network requests.
Run the following command alongside the files.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[Captured stdout](verification_output.txt) is provided for byte comparison.
A successful run exits with code zero and reports nine rejected negative
controls. The controls deliberately supply incorrect counts, ranks,
closure decisions, exponents and modular equations.

The program enumerates the patterns that can compete for the first
three thresholds for $3\le d\le6$. It generates simple internal graphs
and unordered exterior row multisets. It prunes using the cost bound
in (12), monotonicity of rank, and the fact that a coordinate vector
already in the row span stays there. It checks the resulting masses
against the separate formulas (14)–(15). It also tests two simultaneous
local modes on $K_{3,2}$, a terminal deletion with either twin pivot
over three residue rings, and all labelled simple cubic graphs on
4, 6 and 8 vertices.

The finite checks cannot prove asymptotic estimates. The extension
requires expert review, in particular of the use of the cited preprint's
boundary estimates in Sections 2–4. The proof states the dependencies
and treats fixed $d,k$ only. No independent priority claim is made for
the original card.
