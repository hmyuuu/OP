# Six phase masks for a four-mode Fourier interferometer

**Question.** Can a lossless optical processor with five identical four-port Fourier mixers and six adjustable phase planes implement every unitary transformation of the four input amplitudes?

[Álvarez-Vizoso and Barral, v3, p. 4](https://arxiv.org/pdf/2510.19397v3#page=4) explicitly leave this case open. Their lower and upper bounds differ by one mask. [Issue #131](https://github.com/OpenRSI-Foundation/physics-commons/issues/131) asked whether the parameter count suffices in all even dimensions. Its four-mode counterexample uses five masks. This draft asks what happens after adding one more mask and mixer.

## Files

| File | Purpose |
|---|---|
| [proposal.md](proposal.md) | One issue draft in the order of the Physics Commons submission form |
| [sources.md](sources.md) | Primary PDF links, source locations, derivation checks and Fourier conventions |
| [log.md](log.md) | Search strategy, duplicate review, retrieval limits and run record |
| [verify_all.py](verify_all.py) | Offline exact checks, test witnesses and rejection tests |
| [verification_output.txt](verification_output.txt) | Unedited standard output of the command below |

No public submission was made. Contributor identity, licensing confirmation and credit consent are reserved for the human contributor. No public materials or trajectory link was created. The local log is a research summary.

## Reproduce

From the directory containing the six files, run

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B verify_all.py --proposal
~~~

Python 3 standard library only, tested with 3.14.7. The script uses a single process and no network. With no arguments it is self-contained. The option above adds checks of the neighboring Markdown file. Every expected rejection must occur for its specified reason. Unexpected acceptance or an incorrect baseline causes a nonzero exit, including when Python assertions are disabled.

The verifier uses sparse Laurent polynomials in unit phases with coefficients in $\mathbb Q(\zeta)$, $\zeta=e^{i\pi/4}$. It reduces $\zeta^4=-1$ and represents conjugation by exponent negation. It checks the five-mask trace obstruction, the exact six-mask swap, 48 shifted products covering all 24 permutations, the two symbolic paired-basis identities in the seven-mask construction and an example of its final reversal. The continuous existence steps are checked in [sources.md](sources.md). It does not prove or disprove six-mask universality, rerun literature searches or reproduce numerical optimizations.

## Try a swap certificate

Each JSON row lists four integer exponents of $\zeta$. The first row is the leftmost mask $D_6$, and the last is the input mask $D_1$. The command accepts a single witness for the exact matrix swapping ports 3 and 4. This optional format is restricted to eighth roots of unity. The actual problem allows every phase.

~~~sh
printf '%s\n' '[[0,-1,2,1],[0,-2,0,-2],[0,1,-2,-1],[0,-1,2,1],[0,2,0,2],[0,3,0,-3]]' |
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B verify_all.py --check-swap
~~~

Changing a single exponent in this example by one must fail. Global phase must also be correct in the witness, since an overall phase is easy to correct on one mask.

## Why permutations cannot disprove universality

Use zero-based indices $k=0,1,2,3$ and the cyclic shift $`X e_k=e_{k+1\bmod 4}`$. The three seeds are $I$, $J=F^2$ and the swap in [note 74](https://arxiv.org/pdf/2510.19397v3#page=7). For the first two, choose $\epsilon=1,-1$ respectively and write $h_k=\epsilon k^2$. Their exponent rows are $(h-\epsilon,h,h,0,0,0)$, with subtraction componentwise and zeros denoting whole rows. The checker expands both quadratic phase identities and each resulting matrix.

For a seed $U$, form $X^a U X^b$ with $`0\le a,b<4`$. Reindex the leftmost mask by $k-a$ and the rightmost by $k+b$ modulo 4. Add $2ak$ to the second row and subtract $2bk$ from the fifth. This follows from $X^a F=F\mathrm{diag}(i^{ak})$ and $FX^b=\mathrm{diag}(i^{-bk})F$. The checker independently constructs the corresponding target permutation and compares all 16 complex entries. The resulting sets have sizes 4, 4 and 16 with no intersections. These witnesses require no external port reordering. The general question still includes arbitrary coherent mixtures of modes.
