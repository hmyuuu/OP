# A missing factor in two-dimensional bootstrap percolation

The proposed question asks whether a small **fixed** multiple of $p^2/\log(1/p)$ in permanently closed sites still lets the origin become occupied with probability tending to one. Gravner, Holroyd, Lee and Sivakoff explicitly leave the extra log-log power open in [§1, p. 2](https://arxiv.org/pdf/2503.15746v1#page=2). The draft gives the constant-factor interpretation of their question. Neither the optimal constant nor the limiting probability throughout the transition is requested.

[Read the issue draft](proposal.md) · [Check the sources](sources.md) · [Review the uniqueness search](log.md) · [Inspect the verifier](verify_all.py) · [See the captured run](verification_output.txt)

## Review status

Ready for proposer review. No matching question or later resolution was found in the checks recorded on 20 December 2026 in Taipei. The catalogues and GitHub change over time. No issue, file or comment was posted. The required contributor identity and the publication and credit decisions remain with the human proposer. The optional materials and trajectory fields disclose that no public link exists. The research log records checks and outcomes, without claiming to be a session export.

## Reproduce the checks

Run from this directory with Python 3.9 or newer. Only the standard library is used. No network requests, installation or other data files are needed.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -IBS verify_all.py --proposal proposal.md
```

The command above produced [the saved output](verification_output.txt). Omitting `--proposal proposal.md` runs the mathematical checks alone. The script returns nonzero on an unexpected failure or on acceptance of a negative control. The `REJECT` lines identify deliberate failures. The Markdown test protects this specific draft's wording and formulas. It does not validate a research proof, search the literature or query live catalogues.

## What the exact examples measure

Use $p=1/4$, $q=1/8$ and $r=1-p-q=5/8$. These values exercise the dynamics at fixed parameters. They are independent of the asymptotic question.

| Event at the origin | Probability |
|---|---:|
| Occupied by time one on the infinite lattice | $757/2048$ |
| Occupied by time two on the infinite lattice | $928291307/2147483648$ |
| Eventually occupied in the centered $3\times3$ square with permanently closed exterior | $757/2048$ |
| Same square with occupied exterior | $114430227/134217728$ |

At time one the exact probability is $`p+r[1-(1-p)^2]^2`$. The two required neighbor pairs are disjoint. The closed-exterior answer agrees because if the center and its two horizontal neighbors start without a seed, that whole row stays seedless. The same argument applies to the column.

For time two, condition on an initially open origin. Only the four neighbors and eight sites at distance two matter. The script enumerates all $3^4 2^8$ reduced configurations. Each outer site enters only through its initial occupancy. As a second calculation, condition on the four diagonal seed indicators. Each axial neighbor is then occupied at time one with probability $p+rp$ if either adjacent diagonal is a seed, and $p$ otherwise. The four events are conditionally independent because their remaining inputs are disjoint. Averaging gives the same rational result.

For both exterior choices the script compares parallel bit operations with repeated coordinate sweeps on all $3^9$ initial states. Both methods reach the least stable occupied set containing the seeds by monotonicity. Making any one additional open site closed is also checked with closed exterior. The time-two probability gives a stronger lower bound here than the small closed square. The occupied exterior gives an upper bound, so

```math
\frac{928291307}{2147483648} \le \theta(1/4,1/8) \le
\frac{114430227}{134217728}.
```

## Why replacing the denominator in the existing proof fails

Here is a direct check of one condition in the [primary PDF, §3, p. 6, (G4), and p. 8, Lemma 3.3](https://arxiv.org/pdf/2503.15746v1#page=6). Put $L=\log(1/p)$, $\ell=\log L$ and $n=\lfloor\ell\rfloor$. In a square of side $W=\lfloor nL/p\rfloor$, the authors require every horizontal strip of width $W$ and height $H=\lfloor n^2/p\rfloor$ to contain at most $n/4$ closed sites. Such a strip fits for small $p$ because $n/L\to0$.

For one prescribed strip the closed count $X$ is binomial with mean $\mu=WHq$ and variance at most $\mu$. At $q=p^2/(L\ell^4)$ its mean is asymptotic to $n^3/\ell^4\sim 1/n$. At $q=cp^2/L$ the mean is asymptotic to $cn^3$. For any fixed $`c>0`$ it therefore eventually exceeds $n/4$. Chebyshev's inequality gives

```math
\Pr(\text{G4 holds})\le\Pr(X\le n/4)
\le\frac{\mu}{(\mu-n/4)^2}\longrightarrow0.
```

This rules out keeping (G4) unchanged with those box parameters. It gives no upper bound on the probability of occupation itself. Other growth mechanisms could succeed.

The script checks a finite instance without floating point. For $p=2^{-128}$, rational bounds on $\log 2$ and $e$ give $`4<\ell<5`$. Then $n=4$, $H$ is integral, and $`n^3-n^2p/L<WHp^2/L\le n^3`$. Thus the known sufficient endpoint has mean below $1/4$. At $q=p^2/L$ the mean exceeds $63$ and the chance of at most one closed site is below $63/62^2$. All strip estimates here are deductions for this audit.
