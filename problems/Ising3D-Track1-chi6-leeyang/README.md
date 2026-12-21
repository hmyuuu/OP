# Roadmap Target

**Collection** · [3D Ising](https://openrsi.foundation/openrsi-physics/ising-3d/)  
**Track and block** · Track 1 — Proof  
**Problem ID** · PC-10886 (event label for this unnumbered row)  
**Focus** · Quantitative bounds on high-temperature magnetic amplitude ratios

## Roadmap checklist

- [x] **Framework and every input.** The simple cubic nearest-neighbor ferromagnet has spins $\pm1$, unit bonds, free boxes, dimensionless uniform field $h$ and $0\le\beta<\beta_c$. The proof uses [Lee–Yang zeros](https://doi.org/10.1103/PhysRev.87.410), positivity of spin weights, exact Fourier and polynomial identities, and [Jiang–Newman, Theorems 1 and 2](https://arxiv.org/abs/2210.03602). No numerical value for $\beta_c$ or scaling exponent enters.
- [x] **A priori controllable error estimate.** Write $\chi_j$ for the zero-field $j$th pressure derivative and $\theta$ for the first Lee–Yang zero modulus in the thermodynamic limit. Before comparison, the enclosures are
  $A=\chi_4^2/(\chi_2\chi_6)=1/8\ \pm 1/8$ and
  $B=\theta^2(-\chi_4)/(6\chi_2)=\pi^2/24\ \pm \pi^2/24$.
  The half-widths are deterministic worst-case bounds. The analytic argument uses the full zero product with zero truncation error. The bounds apply at each subcritical temperature and to every critical accumulation value.
- [x] **Non-MC and non-bootstrap compliance.** No Monte Carlo or bootstrap numbers, fitted parameters or empirical truncation choices enter.
- [x] **Benchmark comparison and remaining open gap.** The exact independent-spin case tests both upper endpoints. The manuscript compares with the weaker moment bounds and gives additional finite checks. The critical limits, their precise values and a three-digit match to the roadmap table remain open here.

---

# [PC-10886] Solution: Sharp bounds on the sixth-order magnetic response and normalized Lee–Yang edge (3D Ising Track 1)

Huai-Ming Yu

## Result

For the infinite simple cubic Ising model above the critical temperature, the manuscript derives

$$
 \frac{\chi_2\chi_6}{\chi_4^2}\ge4,\qquad
 \frac{\theta^2(-\chi_4)}{6\chi_2}\le\frac{\pi^2}{12}.
$$

The first inequality also gives $r_6\le6$ in the [standard equation-of-state convention](https://doi.org/10.1103/PhysRevE.65.066127). The constants are sharp over the full subcritical range including $\beta=0$. Each inequality is strict at every fixed $0<\beta<\beta_c$. The proof gives a positive correction there using the bipartite cubic lattice. It does not show that the correction stays positive in the critical limit.

This block addresses the **Proof** row by establishing bounds on dimensionless response ratios. The result covers all accumulation values. It does not compute precise critical limits or claim a precision-match score. No registration or online submission was made.

## Review guide

- [proof.md](proof.md) states the framework, enclosures and hypotheses. Sections 2–5 derive a positive integral formula from the full zero product. The central sign checks are (7) and (8). Section 6 gives the strict cubic-lattice correction. Section 7 handles the limits and numerical error estimates before the comparisons in Section 8.
- [verify_all.py](verify_all.py) is the offline verifier. [verification_output.txt](verification_output.txt) contains its exact standard output. [log.md](log.md) records scope, sources, checks and limitations.

The finite graph argument uses the triangle inequality at a complex field in addition to the zero locations. This improves the elementary upper bounds on $A$ and $B$ from $3/10$ and $1$ to $1/4$ and $\pi^2/12$. The constants can be verified without choosing a numerical critical coupling.

## Reproduction

Use Python 3.9 or later from this directory. Only the standard library is required.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_all.py
python3 -I -B -S verify_all.py | cmp verification_output.txt -
```

Both commands below must refuse to run with exit code 1.

```sh
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
```

The verifier works with integers and exact fractions. It checks the Laplace transforms, double-pole residues, polynomial sign factorizations, cotangent sums, arctangent comparisons and ratio conversions. It then computes all magnetic moments through sixth order on the eight-site cube and brackets the smallest zero angle by rational inequalities. The displayed decimal endpoints are rounded outwards. Each of nine false claims must trigger its intended failure before the verifier can pass. A mismatch or an escaped negative control makes the run fail.

The verifier certifies algebra and finite examples. The contour argument, infinite product, limiting results and application of the cited theorems require mathematical review.

