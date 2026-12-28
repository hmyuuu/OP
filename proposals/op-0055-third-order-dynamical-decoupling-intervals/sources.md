# Can fewer than 14 intervals protect a qubit from any bath to third order?

**Literature check, 28 December 2026.** The certified range is $10\le N_3\le14$. I found no sequence with fewer than 14 intervals, no proof that 14 is minimal, and no published lower bound close to 10.

## What was opened

| Source | Metadata checked | Text read |
| --- | --- | --- |
| West, Fong and Lidar, [PRL **104**, 130501 (2010)](https://doi.org/10.1103/PhysRevLett.104.130501) | Crossref: journal article, 1 April 2010. The DOI resolves to the PRL page | Full author manuscript [0908.4490v2](https://arxiv.org/abs/0908.4490) |
| Wang and Liu, [PRA **83**, 022306 (2011)](https://doi.org/10.1103/PhysRevA.83.022306) | Crossref: journal article, 8 February 2011 | Introduction, optimality passages and conclusions of [1006.1601v4](https://arxiv.org/abs/1006.1601) |
| Kim and Marvian, [PRL **137**, 120801 (2026)](https://doi.org/10.1103/bvkl-8pq2) | Crossref: journal article, 14 September 2026 | Theorem 1, Lemma 2 and their proofs in [2602.05343](https://arxiv.org/abs/2602.05343) |

The typeset journal articles were **not** opened in full. Quotations are from the arXiv manuscripts.

Keyword searches for optimality, minimum pulse numbers, lower bounds and open questions were run in these related papers. None contains a proof or a bound for third order:

- [1106.2151](https://arxiv.org/abs/1106.2151), Kuo and Lidar: proof that quadratic decoupling works.
- [1111.3289](https://arxiv.org/abs/1111.3289), Xia, Uhrig and Lidar: error bounds. It says near-optimality is known "from brute-force symbolic algebra solutions for small N" and cites [1].
- [1009.1810](https://arxiv.org/abs/1009.1810), Khodjasteh, Erdélyi and Viola: limits from a minimum switching time.
- [1210.5538](https://arxiv.org/abs/1210.5538), Quiroz and Lidar: genetic search for finite-width and equally spaced pulses.
- [2512.13890](https://arxiv.org/abs/2512.13890), [2604.25807](https://arxiv.org/abs/2604.25807) and [2611.22933](https://arxiv.org/abs/2611.22933): recent sequence design and error scaling.

The titles of works that OpenAlex lists as citing [1] (134 in total) were filtered by keyword and read. None announces a minimality proof.

## What the papers establish

- **West, Fong and Lidar.** The $(n+1)^2$ construction. The Conclusions report optimal lengths 7, 14 and 23 for $n=2,3,4$ from a numerical search. The sequences, the method and the allowed pulses are not given. The paper also states that pure dephasing needs $n+1$ intervals.
- **Wang and Liu.** "A question is whether NUDD is optimal or nearly optimal in terms of the number of control pulses." For one qubit they refer to the numerical check in [1]. They also ask for optimal higher-order sequences for multi-qubit systems.
- **Kim and Marvian.** Theorem 1: moment conditions of order $K$ can be met with at most $(|G|-1)K$ pulses. For one qubit $|G|=4$, so $K=3$ needs at most 9 pulses. Lemma 2: at least $K$ pulses are needed. Their sequences cancel only terms linear in the coupling.

**Honest scope.** No source states the question "Is $N_3=14$ for arbitrary unitary pulses?" in these words. Source [1] reports the number 14 without proof. Source [2] asks the general optimality question. The extension to arbitrary pulses, the closed form, the value $N_2=7$ and the lower bound 10 were derived for this proposal. They have not been peer reviewed.

## The conditions

Let $`L_0=s_j`$ and $`L_b=s_jU_j^\dagger\sigma_bU_j`$ during interval $j$. Expand the product in words $`B_{b_1}\cdots B_{b_m}`$. Bath operators exist for which all words of length at most 3 are linearly independent. So order 3 holds exactly when the qubit factor of every such word is a multiple of $I$. For Pauli frames, 63 of the 84 words have a factor proportional to $X$, $Y$ or $Z$. These 63 numbers must vanish.

Words with one $B_b$, $b\ne0$, and $m$ factors $B_0$ give $\int_0^1t^mR(t)\thinspace dt=0$ for $m=0,1,2$. Here $R(t)$ is the rotation matrix of the frame. Its nine entries form a basis of the traceless symmetric quadratic forms in $q\in\mathbb R^4$. This gives the matrix identity in the proposal.

## Lower-bound chain

Let $e_j$ be the end of interval $j$. The verifier proves $`e_j<x_j`$ in turn. Step $j$ uses a block of $k$ intervals that starts at $`e_{j-k}<x_{j-k}`$. If the block ended at or after $x_j$, it would cover $`[x_{j-k},x_j]`$. The listed polynomial $p$ excludes that.

| $j$ | $x_j$ | $k$ | $p(t)$ |
| ---: | ---: | ---: | --- |
| 1 | 0.069 | 1 | $(t-0.77)(t-0.59)$ |
| 2 | 0.147 | 2 | $(t-0.85)(t-0.50)$ |
| 3 | 0.235 | 3 | $(t-0.93)(t-0.42)$ |
| 4 | 0.417 | 1 | $-t(t-0.93)$ |
| 5 | 0.559 | 2 | $-(t-0.87)(t-0.05)$ |
| 6 | 0.687 | 3 | $-(t-0.83)(t-0.12)$ |
| 7 | 0.826 | 1 | $(t-0.23)(t-0.12)$ |
| 8 | 0.918 | 2 | $(t-0.37)(t-0.11)$ |
| 9 | 0.978 | 3 | $(t-0.52)(t-0.06)$ |

For order 2 only linear polynomials are allowed. Six steps then end at 0.922, so $N_2\ge7$.

## Exploratory numerics, not a certificate

Every process used one thread. At most four ran at once. The search code is in `explore/` (`dd3.c`, `su2.c`, `phys.py`). The programs minimized the sum of squares of the word coefficients.

**Pauli frames.** Words were listed up to relabelling of the four frames and time reversal. A word with 13 intervals includes shorter words as limits.

| Intervals | Order | Inequivalent words | Starts per word | Words solved |
| ---: | ---: | ---: | ---: | ---: |
| 6 | 2 | 15 | 30 | 0 |
| 7 | 2 | 50 | 30 | 1 |
| 12 | 3 | 14,356 | 20 | 0 |
| 13 | 3 | 43,474 | 20 and 11 | 0 |
| 14 | 3 | 131,145 | 10 | 3 |

These results reproduce the lengths 7 and 14 in [1]. The three 14-interval words are IXIYZYZIXIXYZY, IXIYZYZIXIXZYZ and IXIYZYZXIXIYZY. They use the same set of lengths. The second is certified in the proposal. The length 23 at order 4 was not tested.

**Arbitrary frames.** All lengths and rotations were free.

| Intervals | Order | Random starts | Solved | Best squared residual |
| ---: | ---: | ---: | ---: | ---: |
| 6 | 2 | 30,282 | 0 | $8.0\times10^{-2}$ |
| 7 | 2 | 39,357 | 39,350 | rounding error |
| 12 | 3 | 7,715 | 0 | $1.9\times10^{-3}$ |
| 13 | 3 | 20,381 (three seeds) | 0 | $7.8\times10^{-4}$ |
| 14 | 3 | 6,425 | 1,418 | rounding error |

The printed solutions with 14 intervals were Pauli sequences up to a rotation. This suggests that non-Pauli pulses do not help. It is not proved.

**Physical test.** A random Hamiltonian with a six-dimensional bath was simulated at $T=0.4,0.2,0.1$. The error of the 14-interval sequence fell with slopes 3.99 and 4.00. The 7-interval sequence gave 2.98 and 2.99. These are the expected values for orders 3 and 2.

## Preparation record

1. Dynamical decoupling was chosen because neither the catalogs nor the issues contain a question on it.
2. The numbers 7, 14 and 23 were found in [1]. An independent search reproduced 7 and 14.
3. The search was widened to arbitrary unitary pulses. It again found 14 and nothing shorter.
4. High-precision refinement gave the closed form of the 14-interval sequence.
5. The moment argument gave the lower bounds 7 and 10. Reference [3] showed that 10 is the limit of that argument.
6. The verifier was written with exact arithmetic only. It does not use the numerical searches.
