# Evidence for the seven-measurement cube question

Checked 28 December 2026, Asia/Taipei. The physical benchmark and the exact optimization problem both have refereed journal sources. The latest bounds and the explicit statement of the remaining question come from a separate preprint. Page numbers below refer to the linked open PDFs.

## Published basis

### 1. Seven projective measurements and Werner steering

Jessica Bavaresco, Marco Túlio Quintino, Leonardo Guerini, Thiago O. Maciel, Daniel Cavalcanti and Marcelo Terra Cunha, “Most incompatible measurements for robust steering tests,” *Physical Review A* **96**, 022110 (7 August 2017). The [APS publication record](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.96.022110) gives the canonical DOI [10.1103/PhysRevA.96.022110](https://doi.org/10.1103/PhysRevA.96.022110). [Manuscript record](https://arxiv.org/abs/1704.02994v3).

- [PDF p. 3, §II.D, Eqs. (7)–(8)](https://arxiv.org/pdf/1704.02994v3#page=3) relates the visibility in the steering experiment to joint measurability. For a rank-one qubit projector the trace is one, so depolarizing noise contributes the same $I/2$ as a fair coin. A two-qubit maximally entangled state mixed with white noise is locally equivalent to the noisy singlet.
- [PDF p. 7, Table I](https://arxiv.org/pdf/1704.02994v3#page=7) calls these “numerical results for the critical visibility of two-qubit Werner states subjected to N projective measurements.” Row $N=7$, general optimization, upper column, gives $0.5234$. This is rounded numerical evidence. The exact algebraic endpoint below agrees at the displayed precision.

### 2. The precise real-vector optimization

Andreas Bluhm, Eric Evert, Igor Klep, Victor Magron and Ion Nechita, “Inclusion constants for free spectrahedra with applications to quantum incompatibility,” *International Mathematics Research Notices* **2026**, issue 23, rnag255. [Oxford University Press](https://academic.oup.com/imrn/article-abstract/2026/23/rnag255/9173394) lists publication on 2 December 2026. The [Crossref record](https://api.crossref.org/works/10.1093/imrn/rnag255) confirms the journal article and DOI [10.1093/imrn/rnag255](https://doi.org/10.1093/imrn/rnag255). [Manuscript record](https://arxiv.org/abs/2512.17706v1).

[PDF p. 46, Proposition 6.12, Eq. (42)](https://arxiv.org/pdf/2512.17706v1#page=46) begins “In the case of qubits (d = 2), we further have” and expresses $1/s_{\mathbb C}(2,g)$ as the maximum sum of lengths of $g$ vectors in $\mathbb R^3$ when every signed sum has norm at most one. The proposal uses $g=7$. Neither an equal-length condition nor an assumed symmetry is allowed. The equation number identifies the author manuscript.

## Recent results and open status

### 3. Which measurements the reduction covers

Ion Nechita and Monique Laurent, [“Most incompatible dichotomic qubit measurements: four and six settings via the cut polytope and the elliptope”](https://arxiv.org/abs/2612.36545v1), 22 December 2026, preprint.

- [PDF pp. 4–5, Eqs. (2.3)–(2.5), Proposition 2.3 and Lemma 2.4](https://arxiv.org/pdf/2612.36545v1#page=5) identify the random-noise visibility with the reciprocal vector maximum. Proposition 2.3 states “For every g ≥ 1, γ(2, g) = 1/Rg.” Here the final subscript is flattened in transcription.
- [PDF pp. 6–7, Lemma 2.5 and Corollary 2.8](https://arxiv.org/pdf/2612.36545v1#page=6) show how sharp axes attain the worst visibility. Theorems A and B give the four- and six-setting values $2/\sqrt{13}$ and $\sqrt{10}/6$. The five-setting question on p. 19 has since attracted a claimed solution in [4].

### 4. Exact candidate, current gap and explicit open question

Amos J. Maley, [“Extremal Binary Qubit Measurements: Rigidity, Thresholds, and Cut Certificates”](https://doi.org/10.5281/zenodo.25576216), 23 December 2026, public preprint. [Revised PDF](https://zenodo.org/records/25576216/files/Extremal%20Binary%20Qubit%20Measurements%20Rigidity%2C%20Thresholds%2C%20and%20Cut%20Certificates.pdf) and [earlier edition](https://doi.org/10.5281/zenodo.25574378). Both PDFs were read at the relevant passages. The revision moves an acknowledgement. The mathematical text agrees. SHA-256 of the revised PDF is `9fa4d5ac6898637b5dbca718bfd3996b712084286c26fea80db7200859a0437b`.

- Abstract, p. 1, “The global seven-setting threshold remains open.” Theorem 1.1 supplies the separate five-setting claim. Proposition 2.1 on p. 4 gives the support-function argument.
- Theorem 7.1, p. 24, Eq. (7.1), reports $`\sqrt{2131/7875}<\gamma(2,7)\leq3/(4+\sqrt3)`$. Section 7.2 on pp. 26–27 gives the cube, its boundary parent and local optimality modulo scaling and rotations.
- Section 7.3, p. 27, “The question is whether R7 > R.” In that notation $R=(4+\sqrt3)/3$ and $R_7=1/\gamma(2,7)$. Theorem 7.2 and Table 1 report 90 classes with twelve antipodal maximizing sign pairs and 12 with thirteen that could contain a better maximizer. These 102 classes use necessary conditions at a maximum. The table leaves 129 classes before that last test.

The independent check below verifies the exact cube endpoint. It does not certify the preprint’s strict lower bound, its local analysis or its computer-assisted classification. The published reduction and an explicit equality example suffice to pose the question without assuming those claims.

## Why an integer witness would settle the question

For sharp axes $u_i$, write a parent as $`G_s=a_s I+b_s\cdot\sigma`$. Positivity and normalization imply $`\sum_s\|b_s\|\leq 1`$ and $`\sum_s s_i b_s=\eta u_i`$. Conversely, if vectors satisfy these two conditions, replace $b_s$ by $`(b_s-b_{-s})/2`$, preserving the moments. Assign scalar weights equal to the new lengths plus equal shares of the leftover mass. The resulting effects are positive, sum to $I$ and have the required marginals.

The convex body of attainable moments therefore has support function $`M(X)=\max_s\|Xs\|_2`$ for $`X=[x_1\ \cdots\ x_7]`$. Maximizing $`\eta\sum_i u_i\cdot x_i`$ independently over unit axes gives $\eta L(X)$. Convex separation gives the sharp universal condition $\eta L(X)\leq M(X)$ for all $X$. A general binary observable has form $a I+r u\cdot\sigma$, with $r\geq0$ and $|a|+r\leq1$. Given a noisy sharp output $s_i$, output a sign with conditional mean $\eta a+r s_i$. Applying this independently to each coordinate of a joint readout realizes the noisy general effects. This explains why biased binary measurements are covered [2–4].

For the benchmark take $X$ as in the proposal, $M=3\sqrt3$ and $L=3+4\sqrt3$. Of 128 strings, 8 attaining $M$ have absolute coordinates $(3,3,3)$ and 24 have permutations of $(5,1,1)$. Give these groups total mass $p=(81/L-7)/2$ and $1-p$ respectively, divided equally inside each group. Put $`G_s=w_s(I+(Xs/M)\cdot\sigma)`$ for the resulting masses $w_s$, and zero elsewhere. The script checks every effect and marginal in $\mathbb Q(\sqrt3)$. The support-function inequality with this $X$ forces $\eta\leq M/L$ for these axes.

Run `python3 verify_proposal.py` (Python 3.8 or later) to reproduce `verification_output.txt`. In `--counterexample` mode supply a JSON array of seven integer triples on standard input. The script rounds each vector length down, then bounds $4M$ by four times the upward-rounded $M$ and rounds $\sqrt3 M$ up using integer square roots at scale $10^{60}$. Only a positive lower bound for $3L-4M-\sqrt3 M$ certifies a violation. A rejected candidate may be too close to equality for that precision. Any strict real violation persists under a sufficiently small rational perturbation, after which a common denominator can be cleared.

## Follow-up search

The [OpenAlex forward-citation query](https://api.openalex.org/works?filter=cites:W2950739899%7CW7116844918,from_publication_date:2024-01-01,to_publication_date:2026-12-28&select=id,doi,title,publication_date&per_page=200) returned 35 records citing either journal paper. Titles were screened and relevant claims checked against abstracts or PDFs. In particular the search recovered [3] and [4].

- **2024.** M. J. Renner, [*Physical Review Letters* **132**, 250202](https://doi.org/10.1103/PhysRevLett.132.250202), [abstract](https://arxiv.org/abs/2309.12290), gives the unrestricted Werner steering threshold $1/2$. A limit with unrestricted settings leaves the finite seven-setting optimum undetermined.
- **2025.** D. Grinko and R. Uola, [*Physical Review Letters* **135**, 200201](https://doi.org/10.1103/vv1h-5mf9), [abstract](https://arxiv.org/abs/2407.07711), characterize compatibility of a specified unbiased family. The outer optimization over the axes remains.
- **2026.** S. Designolle, [*New Journal of Physics* **28**, 064509](https://doi.org/10.1088/1367-2630/ae72ba), [abstract](https://arxiv.org/abs/2509.10381), treats anticommuting observables. Seven mutually anticommuting sharp spin directions would require seven orthogonal real three-vectors. The [linear-programming study in *Quantum* **10**, 2141](https://doi.org/10.22331/q-2026-06-19-2141), [§4.1](https://arxiv.org/pdf/2506.03045#page=11), treats chosen configurations including Fibonacci and planar settings.
- **After [4].** OpenAlex showed one citation to [4]. Its daily quota expired before the citing-list request completed. A separate [Zenodo search](https://zenodo.org/api/records?q=%22binary%20qubit%22%20OR%20%22seven-setting%22&sort=mostrecent&size=25) located a direct citation in A. J. Maley, [“Quadratic locality in spin-one decays with signed angular correlations”](https://doi.org/10.5281/zenodo.25592209), 24 December, pp. 23 and 34, ref. [37]. It cites §§12–13 on records and tests, and concerns decay locality. The [23–28 December archive search](https://zenodo.org/api/records?q=%22qubit%22%20AND%20%28%22incompatibility%22%20OR%20%22visibility%22%20OR%20%22joint%20measurability%22%29%20AND%20publication_date%3A%5B2026-12-23%20TO%202026-12-28%5D&size=25) returned 12 records, including the revised [4].

For a geometric cross-check, [Joós and Lángi, *Isoperimetric Problems for Zonotopes*, p. 18, Theorem 11](https://arxiv.org/pdf/2206.03204#page=18) give asymptotic estimates for sufficiently many generators. Those estimates do not supply the sharp seven-generator value.

Additional web searches included `"seven binary qubit measurements" proof "body diagonals"`, `"seven-setting" "qubit" "Maley"`, `"0.52337289" "qubit"`, `"Extremal Binary Qubit Measurements"`, and `seven cube mean width inscribed zonotope optimal 7 generators circumradius`. No proof or refutation of the global seven-setting inequality was found as of the check. Indexing delays and unpublished work remain possible.

## Preparation record

Redacted summary of actions on 28 December 2026. Codex read the brief and public issue form, checked journal metadata and the indicated PDF passages, screened recent citations, and excluded two candidates with published or preprinted solutions. It compared the seven-setting target with both live catalogs and GitHub issues, transcribed the benchmark into independently written standard-library code, ran the benchmark and negative controls, tested the integer-certificate mode on malformed inputs and equality cases, and drafted the issue. The duplicate search is documented in `duplicate_check.md`. No issue or materials were posted.
