# [New problem] Is the 11-anyon phase B11-00119 outside the Chern–Simons Witt classes?

### Field

Condensed matter physics — topological phases in $2+1$ dimensions, anyon condensation and gapped interfaces.

### Statement

Can the bosonic topological order **B11-00119** share a fully gapped topological interface with any stack of Abelian and simple Lie Chern–Simons phases? Work at the level of complex modular tensor categories, so the interface question means Witt equivalence. **Prove or disprove** the rank-11 case of the conjecture in [1, Appendix D, (D.1)].

Fix $\mathcal M$ to be the unitary category constructed in [2] for [B11-00119](https://anyonatlas.org/data/B11-00119).

* In the order $`V_0=\mathbf1,V_1,\ldots,V_{10}`$ of [1, §5], the twists are $`\theta_j=\exp(2\pi i t_j/35)`$ with $t=(0,3,13,33,28,0,5,10,20,14,28)$. For example, $`V_1^{\otimes2}=V_0\oplus V_1\oplus V_2\oplus V_4\oplus V_5\oplus V_6\oplus V_9`$, and every simple occurs in $V_1^{\otimes3}$.
* For a compact specification of the fusion rules, let $N_i$ act by multiplication by $V_i$ on column vectors in the simple basis. Each line below is a row of $N_1$ with one digit per entry.

~~~text
01000000000
11101110010
01000010111
00010001111
01001110111
01001111111
01101111111
00010111112
00111111111
01111111122
00111112122
~~~

Writing $e_i$ for the basis vectors, let $`K=[e_0,N_1e_0,\ldots,N_1^{10}e_0]`$. Direct calculation gives $\det K=-38269$. Since the fusion matrices commute and $`N_i e_0=e_i`$, recover any $N_i$ from $`N_i K=[e_i,N_1e_i,\ldots,N_1^{10}e_i]`$.

Use the specific associator and braiding of [2], up to braided equivalence. The Atlas v1 data are fixed by the following SHA-256 identifiers. This matters because modular matrices alone need not specify a braided category.

| Exact data | SHA-256 of compressed export |
|---|---|
| [F symbols](https://anyonatlas.org/symbols/objects/68c6c51cae73efed00b350b1/AnyonAtlas-B11-00119-F-symbols-v1.tar.xz) | `68c6c51cae73efed00b350b1dbfacf01af0c0dab2030cada54dac228fb9cabac` |
| [R symbols](https://anyonatlas.org/symbols/objects/3b077ae57b9a7ac8e389b753/AnyonAtlas-B11-00119-R-symbols-v1.tar.xz) | `3b077ae57b9a7ac8e389b753b4ed8c68f6bf9c1447d9d3d757a239ef2975718b` |

Allow every finite product

```math
\mathcal C=\mathcal P\boxtimes\mathcal C(\mathfrak g_1,k_1)\boxtimes\cdots\boxtimes\mathcal C(\mathfrak g_n,k_n),\qquad n\ge 0,\quad k_i\in\mathbb Z\setminus\{0\}.
```

Here $\boxtimes$ means independent stacking. The factor $\mathcal P$ may be any pointed modular category, meaning all simple objects are invertible. The trivial theory is allowed. Each $\mathfrak g_i$ is a finite-dimensional simple complex Lie algebra. At positive integer level $k$, $\mathcal C(\mathfrak g,k)$ is the modular category of integrable highest-weight representations of the corresponding untwisted affine Lie algebra at that level. Negative levels mean reversed braiding at $|k|$. Repetitions are allowed. There is no rank or level cutoff.

Set $\mathcal B=\mathcal C\boxtimes\mathcal M^{\mathrm{rev}}$, where $\mathrm{rev}$ reverses the braiding. The conjecture says that for **every** such $\mathcal C$, there is **no** Lagrangian algebra $A$ in $\mathcal B$. Explicitly, look for a unital associative multiplication $m$ on $A$ that is commutative under the braiding and admits an $A$-bimodule section, with

```math
\dim_{\mathbb C}\mathrm{Hom}(\mathbf1,A)=1,\qquad
\left(\sum_x n_x d_x\right)^2=\sum_x d_x^2 .
```

Here $x$ runs over the simples of $\mathcal B$, $`A=\bigoplus_x n_x x`$ with $n_x$ nonnegative integers, and $d_x$ is the Frobenius–Perron dimension of $x$. By [3], such an algebra exists exactly when $\mathcal B$ is braided-equivalent to a Drinfeld center, i.e. when the two phases are Witt equivalent.

### Best known result

[1] (18 October 2026) reports an exhaustive exclusion through **parent rank 10,000** for the rank-11 example (Appendix D, p. 71, footnote 15). The authors also give an infinite family passing their necessary tests. Its $t=0$ member in (D.4) has rank $544{,}376{,}060{,}452{,}224$. No condensation to $\mathcal M$ or minimality is established for it. [2] (18 November 2026) supplies the unitary realization and exact certification method for $\mathcal M$. It leaves the unrestricted Witt question unresolved.

### Why it matters

A gapped interface would relate the 11-anyon phase to familiar gauge theories even though it has no nontrivial condensation of its own. An obstruction for all products would exhibit a unitary topological order outside the Chern–Simons Witt classes discussed in [1, §§1.3 and 5].

### How an answer can be checked

* **Disproof.** Specify one product, including the pointed factor, levels and orientations. Give the decomposition of $A$ and exact maps for the unit, multiplication and bimodule section. Check the two scalar conditions above, the unit and associativity diagrams with the actual associator, $m\circ c_{A,A}=m$, bimodule linearity and $m\circ s=\mathrm{id}_A$ for the section $s$. These are finite checks in fusion bases. Include verifiable exact arithmetic or a rigorous construction implying the identities.
* **Proof.** Supply an obstruction covering every allowed product. A finite reduction needs a proof of coverage and reproducible certificates for the remaining cases. Matching twists, dimensions or central charges gives only necessary tests. Expert review is needed for the unrestricted argument and any categorical identifications.

### Sources

1. J. Berean-Dutcher, C. Córdova, J. Parra-Martinez and R. Tuddenham, [The Anyon Atlas](https://arxiv.org/abs/2610.25439v1), [primary PDF](https://arxiv.org/pdf/2610.25439v1). See pp. 9, 42–45 and 69–71, especially the conjecture at (D.1).
2. The same authors, [Computing F-Symbols from Modular Data](https://arxiv.org/abs/2611.24753v1), [primary PDF](https://arxiv.org/pdf/2611.24753v1). See pp. 4 and 13 and §§3.3–3.4.
3. A. Davydov, M. Müger, D. Nikshych and V. Ostrik, [The Witt group of non-degenerate braided fusion categories](https://arxiv.org/abs/1009.2117v2), [primary PDF](https://arxiv.org/pdf/1009.2117v2). See Corollary 4.1(i), Proposition 4.4, Definition 4.6 and Corollary 5.9.

### Materials

The [authors’ catalog record](https://anyonatlas.org/data/B11-00119) supplies the input data. The local draft package contains an offline baseline checker and its output.

### Tools used

OpenAI Codex, web and GitHub searches, Poppler and Python 3 standard library.

### AI trajectory

The accompanying materials include a redacted research log in `log.md`. A full session export is separate.

### Contributors

[Proposer to supply name, affiliation and credit details before posting.]

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
