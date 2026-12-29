# PC-14430 · Point probabilities of nonzero determinants of random sign matrices

**Partial Result** · [Physics Commons card PC-014430](https://openrsi.foundation/openrsi-physics/commons/p/PC-014430/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

Let $D$ be the determinant of an $n$ by $n$ matrix of independent uniform signs. Write $Y=\log(|D|/\sqrt{n!})$, assigning $-\infty$ at zero. The question asks for $\Pr(D=d)\le n^{-(1/2-\varepsilon)n}$ uniformly over $d\ne0$ for all large $n$.

[The proof](proof.md) establishes the conjectured bound for a growing upper range of targets. Put $b_*=1/4-(\log 2)/2$, approximately $-0.09657$. For all sufficiently large $n$,
$$
 |d|\ge\sqrt{n!}\exp\{\sqrt n\,(\tfrac12\log n+b_*)\}
 \quad\Longrightarrow\quad
 \Pr(D=d)\le n^{-n/2}\exp(-c n/\log n)
$$
for an absolute $c>0$. The proof also gives the explicit bound $n^{-n/2}\exp(-n/5)$ for $n\ge64$ and $|d|\ge\sqrt{n!}(2\sqrt n)^{\sqrt n}$.

The constant $b_*$ describes the **whole upper tail**. Moving the fixed shift below $b_*$ makes that tail larger than $n^{-n/2}$ for all large $n$. More generally, the probability decays faster than every fixed exponential in $n$ whenever $\log(|d|/\sqrt{n!})/\sqrt{n\log n}\to+\infty$. The expansion in Theorem 1 controls the log tail at a fixed shift through order $n/\log n$. The proof uses a growing-moment comparison with Gaussian determinants. For integer $n^{1/4}\le k\le n^{3/4}$ the ratio of the $2k$th sign moment to the Gaussian one has logarithm
$$
 -k(k-1)+O_B\big(k^2/(\log n)^B\big)
$$
for every fixed $B>0$. Deleting columns controls how much successive projections concentrate on a few coordinates. This is needed to determine the shift and prove the matching lower estimate.

There are two further pointwise bounds.

- For every fixed $\gamma>0$, the largest nonzero atom is at most $C_\gamma n^{1+\gamma}2^{-n}$. In particular it is asymptotically smaller than the zero atom.
- Even after conditioning on $Y\ge v\sqrt{n\log n}$ for any fixed $v>0$, the largest atom is at most $2^{-n+o(n)}$. The conditioning event has probability $\exp[-(2v^2+o(1))n]$. A related estimate holds when matrices are sampled with probability proportional to $|D|^{2k}$ for $1\le k\le C\sqrt{n/\log n}$.

**Remaining question.** The bounds leave open uniform superexponential decay for smaller nonzero targets, including those around $\sqrt{n!}$. The position of the transition for the total tail does not give the location or size of the largest atom.

## Proof and prior work

- Sections 2–5 prove the moment and tail estimates. They use elementary projection and determinant identities, standard Gaussian and sphere concentration, and exponential tilting.
- Sections 6–8 prove the localized estimate (24) by removing bounded groups of exceptional coordinates and using several row deletions. The specialized input is [arXiv:2609.39463v2, Lemma 5.3](https://arxiv.org/pdf/2609.39463v2#page=40). This preprint also gives the zero-atom asymptotic. Its net estimate is stated with the parameters used in the proof.
- The original problem is [Conjecture 6.8 of arXiv:2005.02797](https://arxiv.org/pdf/2005.02797#page=10). The card cites the [determinant remark in arXiv:2509.22577](https://arxiv.org/pdf/2509.22577#page=2) for exponential decay.

On 2026-12-30 the live card showed open status. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) found no match for PC-14430, PC-014430, PC-0014430 or the exact title. Priority remains subject to further review.

## Reproduction

Run with Python 3.10 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses the standard library, a single thread, integers and exact rational numbers. It reads no data files and makes no network calls. Its expected stdout is [verification_output.txt](verification_output.txt). A byte comparison can be made with

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The checks enumerate normalized sign matrices through order four and absolute determinant counts at order five. They compare projected sign moments to an independent Gaussian pairing calculation, test weighted column deletion, cofactor identities, cube counts and insertion probabilities, and enclose logarithms by rational intervals for the finite bound and critical shift. Eight deliberate mutations must each trigger the specified failure. An unexpected success or other error stops verification.

These finite checks support the analytic proof. They do not certify its limiting estimates or the external net lemma. Expert review is required.
