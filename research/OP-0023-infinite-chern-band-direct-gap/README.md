# OP-0023 · Is the lowest Bloch band always simple below π?

This is a local Physics Commons **problem proposal** for [Conjecture 1 of Tyler Guo, p. 33](https://arxiv.org/pdf/2610.21462v2#page=33). The question concerns the infinite Chern band model. A single allowed ground-state crossing would disprove the conjecture. A proof would have to exclude every such crossing.

| File | Purpose |
|---|---|
| [proposal.md](proposal.md) | Issue title and body in the current [Submit a problem form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) order |
| [sources.md](sources.md) | Primary PDFs, equation concordance, known results and independent checks |
| [log.md](log.md) | Literature and duplicate searches, counts, closest matches and validation history |
| [verify_all.py](verify_all.py) | Exact arithmetic for an interior point, limiting checks, format checks and deliberate failures |
| [verification_output.txt](verification_output.txt) | Unedited standard output of the command below |

## Reproduce offline

From the directory containing the six files, use Python 3.9 or later. The script uses the standard library, integer arithmetic and rational comparisons. It needs no network or catalog files.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -S -B verify_all.py --proposal
~~~

The expected exit code is zero. Each **REJECT** line means a bad input reached the intended check and failed it. An unexpected acceptance stops the run. The flag requires the sibling proposal. A standalone copy of the script without that flag or the draft still runs the mathematical tests. Format tests check selected literal expressions and headings. Assessing a proof and checking current literature still require review.

## What the interior calculation proves

For $h=3/10$, $B=\pi/2$, $k=(1/2,1/2)$, the full infinite operator satisfies

```math
0.09765253<E_2-E_1<0.09765256.
```

The following argument explains the certificate. It uses the lattice fiber in the proposal. All energy thresholds in the code are integer multiples of $10^{-8}$.

1. **Compress to a square.** Let $`S=\{-6,\ldots,7\}^2`$, let $A$ be the principal compression to $S$, and let $d_v$ count edges leaving $S$ at $v$. Extending trial vectors by zero gives $`E_j(H)\le\lambda_j(A)`$ by the min–max principle.
2. **Bound the entire exterior.** Every undirected hopping edge of modulus $1/2$ contributes at least $`-(|u_v|^2+|u_w|^2)/2`$ to the quadratic form. Apply this to edges crossing the boundary and edges entirely outside. The inner block becomes $L=A-\mathrm{diag}(d_v/2)$. Each exterior site loses at most 2. Its squared distance to the center is at least $(15/2)^2+(1/2)^2$. Thus $H\ge L\oplus(617/200)I$ in quadratic forms. This includes the corners of the square and all arbitrarily distant sites.
3. **Count below the thresholds.** For each lower endpoint $a_j$ count negative eigenvalues of $L-a_j I$. For each upper endpoint $b_j$ do the same for $A-b_j I$. The exterior lower bound exceeds every endpoint. No endpoint is a root of the corresponding finite determinant. Counts $j-1$ and $j$ therefore give $`a_j<E_j<b_j`$.

| Level | $a_j$ | Count for $L$ | $b_j$ | Count for $A$ |
|---|---:|---:|---:|---:|
| 1 | −1.25894569 | 0 | −1.25894568 | 1 |
| 2 | −1.16129315 | 1 | −1.16129313 | 2 |

Subtract opposite endpoints to bound the gap. This certifies a single momentum and parameter pair. The code does not assume the location of the smallest gap.

### Why the inertia counts are exact

Multiplication by $10^8$ clears every denominator. The horizontal phases are powers of $i$, so each entry is a pair of integers. Write $D_j$ for the leading minor of order $j$ and $D_0=1$. Fraction-free Hermitian elimination uses the current pivot $D_j$ and divides every update exactly by $D_{j-1}$. The script checks the remainders and rejects a zero or nonreal pivot. The corresponding ordinary $`LDL^*`$ pivots are $`D_j/D_{j-1}`$. Congruence preserves inertia, so each sign change contributes one negative eigenvalue.

The ordering runs along $m$ first and gives half-bandwidth 14. A column entering the active band has zero coupling to all previously eliminated rows. Its original entries need only be multiplied by the previous minor before the next update. The code keeps just this active band.

## Scope and handoff

The large- $h$ and endpoint checks are explained in [sources.md](sources.md). None of the computations proves the all-parameter assertion. No duplicate or later resolution was located in the searches recorded in [log.md](log.md). These checks are time-dependent.

Nothing was posted. The contributor row is a placeholder. Identity, affiliation, licensing and credit consent remain for the human submitter. The work log summarizes the checks. No trajectory was exported. There is no public materials or trajectory link.
