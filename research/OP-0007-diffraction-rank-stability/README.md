# How many amplitudes can one diffraction pattern resolve locally?

[The draft proposal](proposal.md) asks whether the number of independent Fourier intensities gives the sharp limit for generic local stability on a uniformly chosen support. This is the conjecture in [Zhang and Zhang, §6.2, p. 15](https://arxiv.org/pdf/2611.40405v1#page=15). It concerns a real periodic object with **known allowed sites**. The conclusions here cover finite examples and the arithmetic of an existing bound. The limiting probability remains open.

## From a detector reading to an exact test

Let $x$ be zero off the allowed set $T$ in a periodic grid $\Gamma$ of $N$ points. For the unitary Fourier transform with negative exponent, the circular autocorrelation $`A_v=\sum_i x_i x_{i-v}`$ obeys

```math
\mathcal F A=\sqrt{N}\,|\mathcal F x|^2.
```

Indeed, substituting $j=i-v$ turns the sum into a product of conjugate Fourier sums. Thus passing from intensities to autocorrelation is an invertible linear change of data. The derivative with respect to $x_i$ is $`x_{i-v}+x_{i+v}`$. Both terms count when $2v=0$.

Write $J_T$ for this Jacobian with only the columns in $T$. If it has full column rank at $x$, its least singular value stays positive in a small ball. For any $y,z$ there,

```math
A(y)-A(z)=J_T\!\left(\frac{y+z}{2}\right)(y-z).
```

This gives a local inverse Lipschitz bound. Conversely, applying such a bound along a line through $x$ and taking a derivative forces a trivial kernel. See [equations (3)–(7) and Lemma 2.4](https://arxiv.org/pdf/2611.40405v1#page=5). A single integer point with a nonzero maximal minor suffices for generic full rank because that minor is a nonzero polynomial. Its real zero set has measure zero. A zero at a single point says little about the polynomial.

## Exact checks at the proposed limit

One row per pair $v,-v$ suffices. The number of retained rows is $`R=(N+|\Gamma[2]|)/2`$, where $\Gamma[2]$ consists of the self-inverse grid points. At $t=|T|=R$ this leaves a square matrix. The following counts come from exhaustive enumeration here, independently of the paper's numerical experiments.

| Grid | $R$ | Supports | Nonzero determinant polynomials | Identically zero | Smallest nonzero absolute witness determinant |
|---|---:|---:|---:|---:|---:|
| $\mathbb Z_8$ | 5 | 56 | 56 | 0 | 3,000 |
| $`\mathbb Z_2\times\mathbb Z_4`$ | 6 | 28 | 24 | 4 | 537,264 |
| $`\mathbb Z_3\times\mathbb Z_3`$ | 5 | 126 | 126 | 0 | 23,000 |

The checker expands the determinant in the $t$ signal variables over the integers. It processes one row at a time, tracking the set of already used columns. Choosing a column contributes the sign determined by the number of previously used larger columns. Equal monomials are combined exactly. The empty coefficient list after cancellation certifies the zero polynomial.

For a second check, take the first $t$ values of $(1,2,4,7,11,16)$ in increasing order of support index. The same list works for every good support in the table. Fraction-free elimination on these integer matrices agrees with direct evaluation of every expanded polynomial. This choice was found by trying small integer vectors. The determinant magnitudes are specific to this choice and do not bound the conditioning of arbitrary signals.

## Why four supports fail

Here is a direct explanation for the middle row. Index $(a,b)$ by $4a+b$. The four pairs $(0,2),(1,3),(4,6),(5,7)$ of flat indices are the fibers of the map $\pi(a,b)=(a,b\bmod 2)$ onto $Q=\mathbb Z_2^2$. If the two omitted sites form one pair, one fiber is empty.

Set $`s_c=\sum_{\pi(i)=c}x_i`$. Group the autocorrelations by the same map. For $u\in Q$, rearranging ordered pairs gives

```math
B_u=\sum_{\pi(v)=u}A_v=\sum_{c\in Q}s_c s_{c-u}.
```

Every inversion orbit lies in a single fiber since $u=-u$ in $Q$. Consequently the four $B_u$ are independent **linear combinations of the six output coordinates** after row compression. Their coefficient vectors have disjoint nonempty supports. But one $s_c$ is identically zero on the permitted input space, so these four outputs depend on only three scalar sums. Their derivative has rank at most three. Completing the four combinations to an output basis adds at most two to the rank. Thus the original Jacobian has rank at most five for every amplitude choice. The integer witnesses certify all 24 other supports.

This illustrates the quantifiers. The exact bad fraction $4/28$ is for one grid. Refuting the conjecture requires a fraction bounded away from zero along a sequence with $N\to\infty$ and fixed dimension.

## Replay

Python 3.8 or later suffices. The verifier uses only the standard library, works offline and reads no files in its default mode.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -B -IS -W error verify_all.py
python3 -B -IS -W error verify_all.py | cmp - verification_output.txt
```

[The verifier](verify_all.py) also checks all eight Fourier identities on a signed integer signal on the $2\times4$ grid using exact fourth roots of unity. It compares all 64 Jacobian entries with centered differences, exact for quadratics. It evaluates [the published failure bound](https://arxiv.org/pdf/2611.40405v1#page=21) on a nonvacuous example detailed in [the source notes](sources.md). The [verbatim output](verification_output.txt) includes 12 expected rejections. Any unexpected acceptance or rejection fails the run. Optimized Python execution is disabled.

### Checking a single certificate

```sh
echo '{"shape":[2,4],"support":[0,1,2,3,4,5],"values":[1,2,4,7,11,16],"rows":[0,1,2,4,5,6],"det":537264}' | python3 -B -IS -W error verify_all.py --check
```

Provide one JSON object with exactly those five fields. The grid uses row-major order, last axis fastest, starting at zero. The ordered support and rows specify the columns and rows of the minor. Each list has distinct valid indices. The integer values align with the support and may include zeros. The claimed determinant is a signed nonzero integer. The optional input checker accepts up to 12 axes, 4,096 sites and 64 columns. These are implementation limits only.

A successful exit certifies this one support. Changing the determinant's sign or replacing the selected rows by a list containing both members of a nontrivial inversion pair fails. A rejected witness leaves the generic rank undecided.

[The research log](log.md) records the duplicate searches and validation steps. This package is a local draft. The proposer retains the decision on publication and credit under the [Contributor Terms](https://openrsi.foundation/openrsi-physics/#terms).
