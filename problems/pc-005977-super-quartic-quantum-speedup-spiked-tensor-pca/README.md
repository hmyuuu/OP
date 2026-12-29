# PC-5977 · Super-quartic quantum speedup for generic spiked Tensor PCA

**Partial Result · Order four**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

At level $\ell=\lfloor\log_2 n\rfloor$, let $F_a$ be the fraction of eigenvalues of the real Gaussian subset Kikuchi matrix at least $a$ times its largest eigenvalue. For every fixed $0<a<1$,

$$
 \mathbb E F_a=O(n^{-0.52a^2}).
$$

For $0<a\le0.73$ we also prove $\mathbb E F_a=n^{-\Theta_a(1)}$. In particular, the null spectrum at $a=1/\sqrt2$ is too crowded for an upper bound of the form $D^{-c}$ for any fixed $c>0$, where $D=\binom n\ell$. A polynomial in $n$ is much smaller than a fixed positive power of $D$ in this regime.

The [proof](proof.md) gives explicit bounds throughout $\ell\to\infty$, $\ell=o(n)$. With expected squared row norm normalized to one, except with probability $\exp(-\Omega(n^2/\ell))$,

* the operator norm is at most $1.167\sqrt\ell$,
* at least a $2^{-200010\ell}$ fraction of eigenvalues exceed $0.853\sqrt\ell$.

The constant in the fraction is conservative. The useful comparison is $1.167/\sqrt2<0.853$. The proof accounts for every splitting of a four-set sharing the same Gaussian entry.

## Consequence for detection

Theorem 2 treats a product of copies of an independent Gaussian guide projected onto symmetric disjoint four-set blocks. At logarithmic levels divisible by four, even the joint preparation and spectral success probability under the null is $D^{-o(1)}$ in the specified cutoff range. With a uniformly randomized amplification length from zero up to $J-1$, $J\ge D^\eta$ for any fixed $\eta>0$, declaring a spike on success gives null error $1/2+o(1)$. The target is at most $1/3$.

Section 7.1 gives an explicit signal of order $1/(n\sqrt\ell)$ where the level-$2\ell$ classical norm test succeeds and the level-$\ell$ amplified test described above fails. This addresses the density premise behind level halving. The best classical spectral runtime, other guides and decision rules, and the existence of a super-quartic quantum speedup remain open.

## Reading and verifying

| File | Contents |
| --- | --- |
| [proof.md](proof.md) | Theorems, proofs, comparison at the same signal and references |
| [verify_all.py](verify_all.py) | Standalone single-threaded verifier using integers and rational numbers |
| [verification_output.txt](verification_output.txt) | Exact standard output, including nine intentionally rejected mutations |

Run with Python 3.10 or newer from the directory containing the files.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

For a byte comparison, pipe the command above into `cmp - verification_output.txt`. No network, data files or third-party packages are needed.

The verifier certifies the cubic inequality on the entire simplex in (9) by exact tangents, checks the constant chain, enumerates multiset transitions and heap identities, compares Gaussian moments by two independent expansions, and checks the guide and amplification formulas on finite instances. Each negative control must fail its designated invariant. The finite checks supplement the mathematical proof. The asymptotic arguments and the cited polynomial sublevel theorem require mathematical review.

## Public record

Checked 2026-12-30.

The [Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-005977/) displayed **open**, with a last-check date of 2026-12-01. Its runtime question includes the costs of tensor access and preparation. Its narrower Lean milestone concerns order four at level $\lfloor\log_2 n\rfloor$. It asks for polynomial decay of the expected proportion of noise eigenvalues exceeding a fixed fraction of that sample’s largest eigenvalue.

The [repository’s package description](https://github.com/OpenRSI-Foundation/physics-commons#problem-packages) directs readers to a gated distribution for checker files. The public description supplies the scope used here. No official Lean checker verdict is claimed.

Searches of the Physics Commons repository covered issue and pull request titles, bodies and comments without a state filter. None returned a match for [PC-5977](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-5977%22+in%3Atitle%2Cbody%2Ccomments), [PC-05977](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-05977%22+in%3Atitle%2Cbody%2Ccomments), [PC-005977](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-005977%22+in%3Atitle%2Cbody%2Ccomments) or [Tensor PCA](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22Tensor+PCA%22+in%3Atitle%2Cbody%2Ccomments). A broader [Kikuchi search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22Kikuchi%22+in%3Atitle%2Cbody%2Ccomments) found [issue 1002](https://github.com/OpenRSI-Foundation/physics-commons/issues/1002), which addresses a different observation model, noisy planted 4-XOR in PC-5978. These results describe the indexed public record on the search date. They cannot establish priority.
