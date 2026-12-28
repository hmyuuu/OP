# Can a spin-9/2 state have isotropic moments through third order?

**Literature check, 28 December 2026.** I found no spin-9/2 state of order 3 and no proof that none exists. The published statements conflict.

## What was opened

| Source | Metadata checked | Text read |
| --- | --- | --- |
| Martin, Weigert and Giraud, [Quantum **4**, 285 (2020)](https://doi.org/10.22331/q-2020-06-22-285) | Crossref and the journal page: journal article, 22 June 2020 | **Publisher PDF** from quantum-journal.org, Sections 4.3 and 4.4 |
| Björk et al., [PRA **92**, 031801 (2015)](https://doi.org/10.1103/PhysRevA.92.031801) | Crossref: journal article, September 2015 | Author manuscript [1503.03446](https://arxiv.org/abs/1503.03446), Table I and its discussion |
| Denis and Martin, [PRResearch **4**, 013178 (2022)](https://doi.org/10.1103/PhysRevResearch.4.013178) | Crossref: journal article, 4 March 2022 | Author manuscript [2106.11680v2](https://arxiv.org/abs/2106.11680), Table IV |
| Baguette and Martin, [PRA **96**, 032304 (2017)](https://doi.org/10.1103/PhysRevA.96.032304) | Crossref: journal article, September 2017 | Author manuscript [1707.01246](https://arxiv.org/abs/1707.01246), Section IV and Fig. 6 |
| He, [Zenodo 25119300](https://doi.org/10.5281/zenodo.25119300) (2026) | DataCite. Not peer reviewed. Zenodo removed the record on 18 December 2026 | Abstract in the DataCite metadata only |

The first row meets the requirement for a peer-reviewed source opened directly. The typeset APS articles were **not** opened. The published version of Table IV in the third row may differ from the manuscript.

Keyword searches for spins 7/2 and 9/2, order 3 and nonexistence were run in these papers. None contains a proof for spin 9/2: [1407.1738](https://arxiv.org/abs/1407.1738), [1509.08300](https://arxiv.org/abs/1509.08300), [1610.05841](https://arxiv.org/abs/1610.05841), [1612.06804](https://arxiv.org/abs/1612.06804), [2103.02786](https://arxiv.org/abs/2103.02786), [2306.00532](https://arxiv.org/abs/2306.00532), [2404.15548](https://arxiv.org/abs/2404.15548), [2505.06154](https://arxiv.org/abs/2505.06154), [2601.20922](https://arxiv.org/abs/2601.20922), [2605.15008](https://arxiv.org/abs/2605.15008) and [2605.29436](https://arxiv.org/abs/2605.29436).

The titles of the 46 works that OpenAlex lists as citing the Quantum paper were read. So were the first 100 results for "anticoherent spin states" and the DataCite records that mention anticoherence. None announces a result for order 3 at spin 9/2.

## What the papers say

- **Björk et al., Table I caption.** "In the second column, we indicate the order $M$, which we conjecture is the highest possible." The row for $S=9/2$ has $M=2$ and design strength $t=2$.
- **Martin, Weigert and Giraud, Section 4.4.3.** "For $j=9/2$, there is no anticoherent state to order $t\ge3$." The sentence has no proof or reference. Eq. (65) gives the states with the largest $`\mathcal A_3=2347/2352`$ that they found. Section 4.4.5 reports that numerical results "seem to suggest" the match with spherical designs.
- **Denis and Martin, Table IV.** The row for $j=9/2$ has $q=3$. It also lists $`\rho_{3-3}=(10\sqrt{429}-3\sqrt{2002})/1287\ne0`$. Order 3 requires this number to vanish.
- **Baguette and Martin, Fig. 6.** Existence is read from a numerical optimization. No nonexistence proof for spin 9/2 is given.
- **He, abstract.** An order-3 state with a $g$-fold Majorana point needs $g\le j-\sqrt{j(j+1)/3}$. This excludes repeated points at spin 9/2, but not states with nine distinct points. The abstract also excludes order 4 at spins 5 and 11/2. A [related abstract](https://doi.org/10.5281/zenodo.25124931) says that the best third-order value at spin 9/2 "remains separate". The full texts were not read.

**Honest scope.** Source [2] states nonexistence as a fact. The question is open because no proof was found and a later table states the opposite. The numerical evidence favours nonexistence. The classification of all other spins was derived for this proposal from published states and short arguments. It has not been peer reviewed.

## Derivations

**The finite system.** View the state as nine qubits in the symmetric space. In the Dicke basis the three-qubit state has entries $`\sqrt{\tbinom3a\tbinom3b}\thinspace G_{ab}`$, where $`G_{ab}=\sum_l\tbinom6l x_{a+l}\overline{x_{b+l}}`$. Order 3 means that this matrix is $I_4/4$. Moments through order $t$ and the $t$-qubit state carry the same information.

**Rotation symmetry.** Put the axis along $z$. A state that is invariant up to phase under a rotation by $2\pi/k$ uses levels in one residue class modulo $k$. For $k\ge4$ only the four diagonal equations matter, and no class solves them. For $k=3$ only $k$-indices 0, 3, 6, 9 survive, with weights $1/6,1/3,1/3,1/6$. Then $G_{03}=0$ needs $`20|x_3|^2\le2|x_0x_3|`$, which is false.

**Repeated points.** Put a $g$-fold point at a pole. Then $m\ge a=g-j$. With $V=j(j+1)/3$, order 3 gives $`\langle(m-a)(m-\sqrt V)^2\rangle=-2V(a+\sqrt V)\ge0`$. For $j=9/2$ and $g=2$ this needs $5/2\ge\sqrt{33/4}$, which is false.

## Exploratory numerics, not a certificate

Every process used one thread. At most four ran at once. The code is in `explore/`.

**Local searches** (`min3.py`, `ac.py`). The objective is $`\sum_{L=1}^3\sum_M|\mathrm{Tr}(\rho T_{LM}^\dagger)|^2`$ with normalized tensors.

| Spin | Random starts | Smallest value |
| --- | ---: | ---: |
| 3 | 60 | rounding error |
| 7/2 | 1,500 | $5.95238\times10^{-3}$, equal to 1/168 to eight digits |
| 4 | 1,500 | rounding error |
| 9/2 | 1,000 (four seeds) | $3.89824\times10^{-3}$ |
| 5, 11/2, 6 | 60 each | rounding error |

At every spin, all starts ended at the smallest value.

**Relaxations.**

| Test | Spin 7/2 | Spin 9/2 |
| --- | --- | --- |
| Two-copy linear program (`lp.py`) | not excluded | not excluded |
| With complementary projections and time reversal (`lp2.py`) | excluded | not excluded |
| Three-copy semidefinite relaxation with partial transpose (`sdp3.py`) | bound 1/168, excluded | bound 0, not excluded |

As a control, `lp2.py` also excludes order 4 at spins 5 and 11/2. This agrees with the abstract of He. Higher levels were not tried.

## Preparation record

1. First candidate, **dropped**: whether ten measurement outcomes identify every pure state in dimension 4. [arXiv:2607.27719](https://arxiv.org/abs/2607.27719) reports the answer 11, and issue #11386 covers three qubits.
2. Second candidate, **dropped**: the minimum time of a global Rydberg CZ gate. It is Physics Commons Problem 101.
3. A numerical survey of isotropic-moment states showed order 3 at $2j=6,8,10,11,12$ but not at 7 or 9.
4. Published statements for spin 9/2 were compared. The conflict was found in Table IV of Denis and Martin, and the state was recomputed.
5. The rank argument removed spin 7/2 from the question. The two families settled all other spins.
6. The relaxations were run to see whether a standard method already answers the question. They do not.
7. An independent calculation with spherical tensors agreed with the verifier's test on four states.
