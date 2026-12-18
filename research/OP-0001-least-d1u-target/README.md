# OP-0001 · Least target group of a differentially 1-uniform map

Status: **open** · Area: tomography, designs · Related registry problems:
[PC-11808](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11808),
[PC-10476](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10476) · Work so far:
[problems/PC-011808-weighted-2-design-bases](../../problems/PC-011808-weighted-2-design-bases/)

## Question

For $d\ge2$, let N(d) be the least order of a finite abelian group B for which some abelian group A of order d has a
map $f:A\to B$ such that $x\mapsto f(x+a)-f(x)$ is injective for every $a\ne0$ (f is *differentially 1-uniform*,
d1u). Equivalently, the graph of f is a Sidon set in $A\times B$. What is N(d) when neither d nor d+1 is a prime
power?

## Why it matters

Each d1u map gives an exact weighted projective 2-design from |B|+1 orthonormal bases (Roy–Scott 2007,
Theorem 4.2). So $m(d)\le N(d)+1$, where m(d) is the PC-11808 quantity. All best upper bounds on m(d) for
d = 14, 20, 21, 33 that I know come from such maps. A gap between N(d)+1 and m(d) would show that this
construction is not optimal.

## Known facts

- $N(d)\ge d$, because each difference map is injective.
- For even d, $N(d)\ge d+1$. More precisely $|B|\ge d+1+t_2(B)$, with $t_2(B)$ the number of elements of order 2
  (proof in [PC-11808 proof.md, Lemma 6.1](../../problems/PC-011808-weighted-2-design-bases/proof.md)).
- If d+1 is a prime power, then N(d) = d+1 for even d (Roy–Scott Prop. 4.3 gives a map into $\mathbb F_{d+1}$).

## Data

| d | lower bound | upper bound | evidence |
|---|---|---|---|
| 14 | 20 | 20 | A. Scott (reported in McConnell–Gross 2008); exhaustive rerun over all 11 groups of order 14–19 |
| 20 | 23 | 31 | exact search: no map from Z20 or Z2×Z10 into Z21 or Z22 (up to 6.5e9 nodes); orders ≤ 20 by Lemma 6.1 |
| 21 | 21 | 31 | even map into Z31; no exhaustive search yet |
| 33 | 33 | 61 | cyclotomic map into F61 |

## Ideas not yet tried

- Exhaustive search for d = 20 with |B| = 23–30. The cost grows fast: Z20 → Z21 took 3.7e9 nodes.
  A better symmetry reduction (the full affine group of A and B) could help.
- Non-cyclic B for d = 21 (orders 21–30).
- A lower-bound argument beyond counting, for example from the Fourier side: $|S(\gamma,\delta)|^4$ sums to
  $d|B|(2d^2-d)$ for a d1u map.
