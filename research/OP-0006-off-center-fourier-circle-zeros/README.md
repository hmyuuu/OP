# A Fourier zero circle away from the origin

[Proposal](proposal.md) · [Source checks](sources.md) · [Search log](log.md) · [Verifier](verify_all.py) · [Recorded output](verification_output.txt)

Can a bounded, nonempty, simply connected planar domain have an indicator whose Fourier transform vanishes on a whole circle enclosing the origin but centered elsewhere? [Hovsepyan and Vogelius](https://arxiv.org/pdf/2610.30329v1#page=2) pose the Fourier question at (2.1). Their Theorem 3.1 rules out strictly convex examples. The problem matters because a single incident plane wave that produces no scattered field would force this type of vanishing in a higher-index homogeneous inclusion.

**The question remains open in the literature checked.** This package gives two rigorous ways to reject proposed examples. One uses just a directional width. The other exhibits a point with nonzero transform for the square, even though both required double zeros are present. Neither test accepts a positive solution.

## Replay

Run from the package directory with Python 3.9 or newer. There are no third-party imports, network calls or external data dependencies.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -B -IS -W error verify_all.py
python3 -B -IS -W error verify_all.py | cmp - verification_output.txt
```

The self-test checks both circle geometries, 880 exact algebraic factorizations, three width exclusions, the square example and deliberate failures. An unexpected success of a negative control stops the run. Optimized Python is refused.

## Why the width test works

Use units of $\pi$ in frequency space. Write $c=\pi C$ and $\kappa=\pi K$, with $`0<\lVert C\rVert<K`$. Fix any real unit direction $e$. Let $W$ be an upper bound for the length of the projection of $D$ onto this direction. Put

```math
B=K^2-\lVert C\rVert^2,\qquad A=|C\cdot e|,\qquad
M=\sqrt{B+A^2}>A.
```

**Any witness must satisfy both inequalities in every direction.**

```math
W(M-A)>1,\qquad WM>2.
```

To see this, translate the domain so that $t=e\cdot x$ lies in $[-W/2,W/2]$. A translation multiplies the transform by a nonvanishing exponential, preserving zeros and vanishing gradients. The circle meets the line $z=\pi s e$ at $s=C\cdot e\pm M$. Conjugate symmetry gives zeros at both positive frequencies $s=M-A$ and $s=M+A$. In particular, the integral over the translated domain of each cosine $\cos(\pi s t)$ is zero.

1. If $W(M-A)\le1$, the lower-frequency cosine is nonnegative on the entire strip and positive in its interior. Its integral is positive, a contradiction. This is the same projection argument as the [one-frequency estimate on p. 12](https://arxiv.org/pdf/2509.19716v1#page=12).
2. If $`A>0`$, subtracting the two cosines gives $2\sin(\pi M t)\sin(\pi A t)$. For $WM\le2$ this product is positive whenever $`0<|t|<W/2`$ and nonnegative throughout the strip. A nonempty open set has positive area off the exceptional lines. The integral cannot be zero.
3. If $A=0$, the two positive frequencies coincide. At $z=\pi M e$ the circles centered at $\pm c$ cross transversely, so the gradient vanishes by [Lemma 3.3 and its proof](https://arxiv.org/pdf/2610.30329v1#page=6). Differentiating the cosine integral in $s$ at $M$ forces the integral of $t\sin(\pi M t)$ to vanish. For $WM\le2$ the same sign argument contradicts this. Boundedness justifies differentiation.

The second inequality and the following exact implementation are supporting deductions for this draft. No priority claim is intended. For a unit normal, the checker computes

```math
S=BW^2-2AW-1,\qquad P=(B+A^2)W^2-4.
```

These factor as $S=(W(M-A)-1)(W(M+A)+1)$ and $P=(WM-2)(WM+2)$. Thus $S\le0$ or $P\le0$ excludes the entire family of domains in the given enclosure. Equality counts. All operations on rational input use exact fractions.

## Check an enclosure

The following triangle has projected width $4/9$ in direction $(3/5,4/5)$. With $C=(3,0)$ and $K=5$, the first test gives $`S=227/405>0`$. Pairing the frequencies gives $P=-404/2025$, excluding every admissible domain inside the triangle.

```sh
echo '{"center":[3,0],"radius":5,"normal":["3/5","4/5"],"hull":[[0,0],["4/15","16/45"],[-4,3]]}' | python3 -B -IS -W error verify_all.py --check
```

The `hull` field gives the points whose convex hull is the enclosure. Supply at least three noncollinear points in any order. The checker takes the largest minus the smallest dot product with the unit `normal`. To use this result for a particular domain, prove separately that the enclosure contains it.

## Why two double zeros do not suffice

For the square $D=(-1,1)^2$, direct integration gives $`F_D(z)=f(z_1)f(z_2)`$, with $f(t)=2\sin(t)/t$ and $f(0)=2$ [as in the example on p. 5](https://arxiv.org/pdf/2610.30329v1#page=5). For a real frequency $\pi p$, each nonzero integer coordinate of $p$ contributes one simple factor zero.

Take $C=(1,-1)$ and $K=2$. The opposite circles meet at $\pm(1,1)$ in these units. Both are double zeros. Yet $p=(11/5,3/5)$ lies on the first circle because $p-C=(6/5,8/5)$, and neither coordinate of $p$ is an integer. This one point refutes the proposed square identity exactly.

```sh
echo '{"center":[1,-1],"radius":2,"square_probe":["11/5","3/5"]}' | python3 -B -IS -W error verify_all.py --check
echo '{"center":[1,-1],"radius":2,"square_probe":[1,1]}' | python3 -B -IS -W error verify_all.py --check
```

## Input and results

Send one JSON object on standard input to `--check`. Use the exact field sets above. The `center`, `radius` and `square_probe` fields give $C,K,p$ in units of $\pi$. Spatial points are unscaled. The probe must lie on the specified circle. Supply integers or strings such as `"-2/3"` with positive denominators, no leading zeros and at most 100 digits per integer. The input limit is 65,536 characters. Duplicate keys, extra fields, booleans and decimals fail.

| Exit | Output | Interpretation |
|---|---|---|
| 0 | `EXCLUDED` | The given hull family or the fixed square is ruled out for this center and radius. |
| 1 | `INCONCLUSIVE` | The chosen test establishes no exclusion. This includes the second square command. |
| 2 | `INVALID` | The certificate is malformed or out of scope. |

A complete answer needs a mathematical proof. The checker has no procedure for establishing the entire identity from finitely many evaluations.
