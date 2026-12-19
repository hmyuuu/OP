# Which excitation sets the gap of a periodic colored Motzkin chain?

The proposal asks whether the lowest nonzero energy eventually equals $`g_N=1-\cos(2\pi/[N(N-1)])`$ for every fixed integer $s\ge2$. [Srinivasan, Kundu and Balram](https://arxiv.org/pdf/2612.18751v1#page=13) explicitly identify the missing proof. The question concerns the interacting spin Hamiltonian on a ring, with no boundary terms.

**The size qualification matters.** At two colors the checker proves that another state lies lower at five sites. At six sites it proves that the spin wave attains the global gap. Neither finite result decides the eventual statement.

## Package

| File | Purpose |
| --- | --- |
| [proposal.md](proposal.md) | Issue title, form fields, full Hamiltonian, quantified question and acceptance criteria |
| [sources.md](sources.md) | Primary PDF locations, model conventions, literature search and duplicate checks |
| [log.md](log.md) | Redacted, timestamped record of the work |
| [verify_all.py](verify_all.py) | Standalone Python 3 verifier for the baseline and small rings |
| [verification_output.txt](verification_output.txt) | Captured standard output of the run below |

Nothing has been posted. The contributor line is a placeholder. The contributor must supply their identity and make the licensing and credit decisions in the [live problem form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml). The work log summarizes the research, checks and outcomes. The search describes a dated snapshot and should be refreshed before any later publication.

## Reproduce

Run in this directory with Python 3.9 or newer. The script uses only the standard library and runs in one process without network access.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -IB verify_all.py
python3 -IB verify_all.py | diff -u verification_output.txt -
```

With the draft beside the script, the output should match byte for byte. The draft checks validate the structure and selected text. If copied alone, the script still runs every physics check and identifies the skipped document checks. A failed positive check or an accepted bad control causes a nonzero exit.

## What is certified

The code uses integers $0,+c,-c$ for $`f,u_c,d_c`$. For $A=2H$, every reversible move contributes a two-vertex graph Laplacian. Each oriented adjacent mismatched up–down pair adds 2 to the diagonal. The code independently assembles the projector action on all three-site words at two and three colors, including the wraparound bond.

A vector has zero energy precisely when it is constant on each connected component of the move graph and vanishes on every component containing a penalty. This follows by summing squared edge differences and nonnegative diagonal penalties. Exhaustive component enumeration reproduces the [four kernel dimensions on p. 9](https://arxiv.org/pdf/2612.18751v1#page=9). In particular, the six-site comparison includes blocks without zero modes.

**One flat step.** Moving it clockwise through $N-1$ up steps rotates the colors once per lap. A color word with only one occurrence of color $s$ and the rest color 1 has period $N-1$. Hence the graph is a cycle of length $M=N(N-1)$. For amplitude $v_r=\exp(2\pi iqr/M)$, $`(Hv)_r=v_r-(v_{r-1}+v_{r+1})/2`$. Substitution gives $1-\cos(2\pi q/M)$, minimized among positive energies at $q=\pm1$ modulo $M$. The script checks the graph and matrix entries, so no numerical eigensolver is needed.

**Five sites, two colors.** The all-flat component has 161 words and no penalty. On this component set $`v_0=161 e_{u_1d_1fff}-\mathbf1`$ and $v=(20I-A)^{400}v_0$. Extend by zero elsewhere. The script checks zero sum and positive norm and evaluates the integer quadratic form. It obtains

```math
\Delta_2(5)\le\frac{\langle v,Hv\rangle}{\|v\|^2}
<\frac{39578}{10^6}<\frac1{25}<g_5.
```

The final comparison follows from $`\pi>3`$ and $`2g_5>y^2-y^4/12`$ at $y=3/10$. The power iteration only produces a witness. Its convergence is immaterial.

**Six sites, two colors.** Among 15,625 words there are 12 unpenalized connected 30-cycles with one flat step, each attaining $g_6$. For every other block the script bounds the nonpositive inertia of $B=5000A-219I$. The target bound is one for each unpenalized block and zero for each penalized block. The known kernel accounts for exactly that many strictly negative eigenvalues of $B$. Consequently all remaining positive energies of $H$ exceed $219/10000$. With $`x=22/105>\pi/15`$, monotonicity and the alternating cosine series give

```math
2g_6<x^2-x^4/12+x^6/360<219/5000.
```

This proves the strict separation needed to conclude $`\Delta_2(6)=g_6`$.

## Why the integer inertia bound is safe

Scale $B$ by $2^{64}$ and store integer entries. Eliminating any nonzero scalar pivot $p$ gives a congruence to that pivot and a Schur complement $S=D-uu^\top/p$. The code computes each affected entry by flooring the rational update. For $k$ remaining neighbors it also subtracts $k$ from their diagonal entries. The exact $S$ minus this stored matrix has diagonal at least $k$ on those rows, off-diagonal errors smaller than one in magnitude in at most $k-1$ columns per row, and zeros elsewhere. It is symmetric, diagonally dominant and positive semidefinite.

Lowering a Hermitian matrix in this order can only increase its number of nonpositive eigenvalues. By induction, the negative pivots of the rounded calculation bound the original nonpositive count from above. Zero pivots abort. All operations use unbounded Python integers and exact integer division, including for negative pivots.

## Negative controls and limits

The script rejects malformed cycle records, non-integer parameters, invalid colors, a shorter period, a single-lap denominator and a missing penalty. It also checks that the strict bound for the competing blocks fails on a true 30-cycle. With the draft present it rejects a renamed field, the wrong cosine denominator a removed size threshold and a reversed pair term. These tests detect errors in the baseline and format. The general proof or disproof still requires review over unbounded lengths.
