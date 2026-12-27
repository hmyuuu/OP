# Evidence for the three-trit qutrit problem

The issue asks whether the explicit three-basis strategy attains the global maximum of the average success probability. It asks for a decision on this one value. A counterexample can use different bases or genuinely nonprojective measurements.

## Publication and open status

Máté Farkas, Nikolai Miklin and Armin Tavakoli, [*Simple and general bounds on quantum random access codes*](https://doi.org/10.22331/q-2025-02-25-1643), **Quantum 9**, 1643 (25 February 2025).

- The [journal record](https://quantum-journal.org/papers/q-2025-02-25-1643/) and [Crossref work record](https://api.crossref.org/works/10.22331/q-2025-02-25-1643) agree on DOI `10.22331/q-2025-02-25-1643`, title, authors, journal, volume, article number and publication date. Crossref classifies it as `journal-article`. The [journal describes its peer review](https://quantum-journal.org/about/). The published PDF records acceptance on 11 February 2025.
- The [arXiv record](https://arxiv.org/abs/2312.14142v3) matches by title, authors, journal reference and DOI. Version 3 is dated 18 February 2025. The journal article supplies the open question.
- [Page 2, Eqs. (2)–(4)](https://quantum-journal.org/papers/q-2025-02-25-1643/pdf/#page=2) defines the unrestricted measurement problem and gives the solved two-letter case and three-bit qubit case.
- [Page 8](https://quantum-journal.org/papers/q-2025-02-25-1643/pdf/#page=8) calls the target “The smallest unsolved case of quantum RAC” and explicitly sets $n=d=D=3$. Here $n$ counts letters, $d$ is the alphabet size and $D$ is the message dimension. [Section 4, p. 10](https://quantum-journal.org/papers/q-2025-02-25-1643/pdf/#page=10) singles out optimality of mutually unbiased bases as unresolved. The record in Table 2 for $(d,D)=(3,3)$ is $0.69715$ versus $0.71823$ after rounding.
- The analytical upper bound follows by substituting into [Corollary 1, Eqs. (25)–(27)](https://quantum-journal.org/papers/q-2025-02-25-1643/pdf/#page=6). The derivation below checks the specialization independently.
- [Page 9, Table 1 and surrounding text](https://quantum-journal.org/papers/q-2025-02-25-1643/pdf/#page=9) gives the numerical value $0.69853$ under a projectivity assumption. The authors’ [README](https://github.com/nikolai-miklin/qrac_bounds) identifies the Table 1 code. In [`RAC333.m`](https://github.com/nikolai-miklin/qrac_bounds/blob/main/RAC333.m), `sampleOperators` constructs three rank-one projective measurements by fixing the first basis and conjugating it twice. Figure 2 on p. 10 separately plots a numerical upper estimate allowing general POVMs. No value read off that plot is used as a rigorous bound.

## Exact benchmark

Set $\omega=e^{2\pi i/3}$. For a word $(j,b,c)$ let $`e_j,u_b,v_c`$ be the three selected vectors from the computational, Fourier and quadratic Fourier bases in `proposal.md`. All distinct-basis squared overlaps equal $1/3$. For their projector sum $S$, this gives $\mathrm{Tr}(S)=3$ and $\mathrm{Tr}(S^2)=5$, so the coefficient of $t$ in $\det(tI-S)$ is $(9-5)/2=2$.

The determinant of $S$ equals the determinant of the three-vector Gram matrix. Its diagonal contribution cancels the three squared overlaps. What remains is twice the real part of the cyclic product

```math
\langle e_j|u_b\rangle\langle u_b|v_c\rangle\langle v_c|e_j\rangle
=\frac19\sum_{\ell=0}^2\omega^{\ell^2+(2j+c-b)\ell}.
```

For each $(j,b)$ exactly one $c$ gives $2j+c-b=0$ modulo three. The sum in that case is $1+2\omega$ with zero real part. For the other two choices it is $2+\omega^2$ with real part $3/2$. Thus nine words have determinant zero and eighteen have determinant $1/3$. This explains why a single word's success probability cannot stand in for the uniform average.

Writing $t=1+z$ gives $t^3-3t^2+2t=z^3-z$. The top roots for the two groups are $2$ and $1+r$, with $3r^3-3r-1=0$ and $`r>1`$. The cubic is strictly increasing for $r\ge1$. With a top eigenstate for each word, the average is

```math
p_{\mathrm{MUB}}=\frac{9\cdot2+18(1+r)}{81}=\frac{4+2r}{9},
\qquad
0.697146231689612 < p_{\mathrm{MUB}} < 0.697146231689613 .
```

This is an exact reconstruction of the published lower benchmark. The finite calculation covers the stated measurements. It leaves the optimization over all measurements open.

## Independent check of the general upper bound

For uniform independent $x_y$, set $`A_y=M_{x_y|y}-I_3/3`$ and $`A=\sum_y A_y=S_x-I_3`$. Each $A_y$ has mean zero and independence kills the cross terms in the mean trace of $A^2$. Since $0\preceq M\preceq I_3$ implies $M^2\preceq M$,

```math
\mathbb E\,\mathrm{Tr}(A^2)=
\sum_y\left(\frac13\sum_b\mathrm{Tr}(M_{b|y}^2)-\frac13\right)\le2.
```

Also $`\mathrm{Tr}[(\rho_x-I_3/3)^2]\le 2/3`$ for every state and $\mathbb E\thinspace\mathrm{Tr}(A)=0$. Cauchy–Schwarz for the trace inner product and the uniform average gives

```math
3p-1=\mathbb E\,\mathrm{Tr}[(\rho_x-I_3/3)A]\le\sqrt{(2/3)\cdot2}=2/\sqrt3 .
```

This reproduces the unrestricted $0.71823351\ldots$ ceiling and requires no rank assumptions.

## Search for a later resolution

Checked on 28 December 2026 in Taipei. The search included the journal’s [cited-by list](https://quantum-journal.org/papers/q-2025-02-25-1643/), arXiv and web searches by title, authors, `2312.14142`, `three trits`, `qutrit QRAC`, `ternary`, `three MUBs`, `n-fold unbiased`, `0.69715`, `0.697146` and `0.69853`. Searches also targeted GitHub, Zenodo and public proof collections. The following are scope checks based on the authors’ abstracts, separate from the publication establishing the problem.

- [High-dimensional multi-input quantum random access codes and mutually unbiased bases](https://arxiv.org/abs/2111.08890) gives a three-input analytical result conditional on mutually unbiased measurement bases. Nonoptimality of a choice of bases in other parameters does not settle the unrestricted qutrit value.
- [Random Access Codes: Explicit Constructions, Optimality, and Classical-Quantum Gaps](https://arxiv.org/abs/2604.21274) and [Measurement Geometry for Quantum Random Access Codes: Beyond Nayak Bound and Toward Optimality](https://arxiv.org/abs/2606.12700) concern bits and qubits.
- [Optimal Average Success Probabilities of Binary $(n,n-1)$ and $(n,n-2)$ Quantum Random Access Codes](https://arxiv.org/abs/2607.10414) and [Exact Rigidity of Optimal $(n,n-1)$ Quantum Random Access Codes](https://arxiv.org/abs/2612.05055) also use a binary alphabet.

I found no proof of the proposed unrestricted inequality or strategy exceeding the stated value. This is a dated literature search, with the usual limits of indexing and coverage. The independent Physics Commons search is recorded in `duplicate_check.md`.

## Reproducing the finite checks

Run `python3 -B -IS -W error verify_proposal.py`. The expected standard output is in `verification_output.txt`. The program uses one thread, the Python standard library and no network. It rejects optimized Python runs that would disable assertions.

The code stores three times each projector in the Eisenstein integers and expands the characteristic polynomial directly from the matrix entries. It checks every triple and pair among the computational basis and the three quadratic Fourier bases with $a=0,1,2$. The two-trit test gives $(1+1/\sqrt3)/2$, agreeing with Eq. (3). With one basis repeated, the best encoder sends a most frequent symbol. For a separate classical check, a three-symbol message picks one of three strings of possible answers. Up to message relabeling there are $\binom{29}{3}=3654$ multisets of three strings. Exhausting them with the best encoder gives $17/27$, the repeated-basis score.

The verifier rejects an incomplete measurement, a repeated setting in the unbiasedness check, exchanged spectral multiplicities and a displaced rational interval. It verifies the numerical evaluation of the analytical upper bound. The general proof above and any future global optimality proof require separate review.

## Preparation record

Codex reviewed the journal text and records, searched subsequent work, checked the public form and catalogs, derived the algebraic score and ran the offline verifier. A research assistant checked the catalog locations, form and existing proposal titles. This summary contains no raw session transcript. All materials remain local.
