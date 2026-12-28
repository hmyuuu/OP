# Source and open-status record

Checked on 28 December 2026 (UTC). Target: the minimum number of outcomes of an optimal measurement on three identical pure qutrits. This equals the minimum number of rays in a weighted projective 3-design in $\mathbb C^3$.

| Bound | Origin | Status |
| --- | --- | --- |
| $n\ge18$, and 18 not attained | Acín, Latorre and Pascual, PRA 2000 | published |
| $n\le21$ | Bilyk et al., Rev. Mat. Iberoam. 2022 | published, re-verified exactly here |
| $n\ge20$ | argument below | new here, not peer reviewed |
| $n=20$ | none found | open |

## Primary sources

I read the arXiv or author versions listed here. I did not open the typeset journal versions. Crossref supplied the journal metadata.

1. **Acín, Latorre, Pascual.** *Physical Review A* **61**, 022113. DOI [10.1103/PhysRevA.61.022113](https://doi.org/10.1103/PhysRevA.61.022113). [Crossref](https://api.crossref.org/works/10.1103/PhysRevA.61.022113) type: journal-article, 14 January 2000. Read: [quant-ph/9904056v1](https://arxiv.org/abs/quant-ph/9904056).
   - Eqs. (8)–(13): the optimal measurement form and the fidelity $(N+1)/(N+2J+1)$. This is $2/3$ for $N=3$, $J=1$.
   - Eq. (45): $n\ge(J+1)(2J+1)^2$, so $n\ge18$ for $J=1$.
   - Text after Eq. (45): equality would need $\tfrac12J(2J+1)^2=9/2$ orthogonal partners per ray for $J=1$, "which is absurd".
   - Sec. 1: "Higher number of copies still need further ingenuity to get rigorous bounds."
   - The conclusions claim explicit minimal measurements for two copies and only a bound for three. This is the motivating gap. The paper does not name the 20-outcome case.
2. **Bilyk, Glazyrin, Matzke, Park, Vlasiuk.** *Revista Matemática Iberoamericana* **38** (4), 1129–1160. DOI [10.4171/rmi/1329](https://doi.org/10.4171/rmi/1329). [Crossref](https://api.crossref.org/works/10.4171/rmi/1329) type: journal-article, online 3 January 2022. Read: [arXiv:1908.00885](https://arxiv.org/abs/1908.00885), Table 2 and Sec. 5.2.11 (21 rays, weights $4/90$ and $1/20$). Table 2 concerns conjectured minimizers of an energy. It does not claim that 21 is the least size of a 3-design.
3. **Hughes, Waldron.** *Linear Algebra and its Applications* **608**, 84–106 (2021). DOI [10.1016/j.laa.2020.08.010](https://doi.org/10.1016/j.laa.2020.08.010). Metadata from Crossref. Read: the [author preprint dated 5 September 2018](https://www.math.auckland.ac.nz/~waldron/Preprints/Numerical-t-designs/numerical-t-designs.pdf). Table 2 gives 22 weighted and 27 equal-norm vectors for $t=3$, $d=3$, "as calculated numerically". The 21-ray set improves the weighted entry. I did not check whether the journal table differs.
4. **Latorre, Pascual, Tarrach.** *Physical Review Letters* **81**, 1351–1354 (17 August 1998). DOI [10.1103/PhysRevLett.81.1351](https://doi.org/10.1103/PhysRevLett.81.1351). Read: [quant-ph/9803066](https://arxiv.org/abs/quant-ph/9803066). It poses outcome minimization for qubits.
5. **Cheng, Yu.** [arXiv:2609.40210](https://arxiv.org/abs/2609.40210), 30 September 2026, preprint. It proves 22 and 32 for qubit degrees 7 and 9, and announces 28 for degree 8 without proof. It treats the sphere $S^2$ only.

Also read: [arXiv:2610.14287](https://arxiv.org/abs/2610.14287) (abstract and search extracts; the minimum is 18 for degree 6 on $S^2$) and S. Waldron, [arXiv:2511.07452](https://arxiv.org/abs/2511.07452), Sec. 9, which restates the general bound $n\ge\tfrac12d^2(d+1)$ and lists known tight 3-designs only in $\mathbb C^2$, $\mathbb C^4$ and $\mathbb C^6$.

## Why optimality is the 3-design condition

For a guess $\phi$, the score operator on $\mathrm{Sym}^3$ is $M_\phi=\mathbb E[\psi^{\otimes3}\langle\phi|\psi|\phi\rangle]$. It is the partial trace of $\Pi_{\mathrm{sym}^4}(I\otimes\phi)/15$. In the occupation basis of the mode $\phi$ its eigenvalues are $(1+k)/60$, with $`k\in\lbrace0,1,2,3\rbrace`$ copies in state $\phi$. The largest value is $1/15$ and its eigenvector $\phi^{\otimes3}$ is unique. The score is $`\sum_r\mathrm{Tr}(E_rM_{\phi_r})\le\mathrm{Tr}(\Pi_{\mathrm{sym}})/15=2/3`$. Equality forces every nonzero $E_r$ to be proportional to $\phi_r^{\otimes3}$. Outcomes with the same guess can be merged, so distinct rays lose nothing.

## Proof that $n\ge20$

All sums run over a design with distinct unit vectors $\phi_r$, weights $`w_r>0`$ and $`\sum_r w_r=1`$. Exactness means that $`\sum_r w_rf(\phi_r)`$ equals the Haar average of $f$ for every polynomial $f$ of bidegree $(3,3)$. This includes bidegrees $(1,1)$ and $(2,2)$, because $\phi^\dagger\phi=1$.

**Kernel.** Let $V$ be the polynomials of bidegree $(2,1)$ on the unit sphere. Then $\dim V=6\cdot3=18$. The averages of $|z|^2$, $|z|^4$ and $|z|^6$ are $1/3$, $1/6$ and $1/10$. They give the reproducing kernel $K=30z(|z|^2-2/5)$, with diagonal value 18. Take an orthonormal basis $f_i$ of $V$ and $`M_{ri}=\sqrt{w_r}f_i(\phi_r)`$. Exactness gives $M^\dagger M=I_{18}$, so $P=MM^\dagger$ is a rank-18 projection on $\mathbb C^n$. Up to complex conjugation, its entries are $`\sqrt{w_rw_s}K(\phi_r,\phi_s)`$. So $n\ge18$.

**A ray with zero defect.** Suppose the row of $I-P$ for $\phi_s$ is zero. Then $w_s=1/18$ and every other overlap $|z_{rs}|^2$ is 0 or $2/5$. The average of $|z|^2$ gives $1/18+(2/5)W=1/3$, so $W=25/36$. The orthogonal rays therefore have total weight $1-1/18-25/36=1/4$.

**$n=18$.** Every defect is zero and every weight is $1/18$. Then $9/2$ rays are orthogonal to each ray. This is impossible and agrees with source 1.

**$n=19$.** Now $I-P=\xi\xi^\dagger$ with $`\Vert\xi\Vert=1`$. So $`w_r=(1-|\xi_r|^2)/18`$. Let $`A=\lbrace r:\xi_r\ne0\rbrace`$ and rephase the vectors so that $`\xi_r>0`$ on $A$.

1. *Real overlaps.* For distinct $r,s\in A$, $`30\sqrt{w_rw_s}\thinspace z_{rs}(|z_{rs}|^2-2/5)=-\xi_r\xi_s`$ is real and nonzero. So $z_{rs}$ is real. A set of vectors with a real Gram matrix lies in a real form of its span. Extend it to a real form $\mathbb R^3\subset\mathbb C^3$ and choose coordinates there.
2. *Size of $A$.* Since $M^\dagger\xi=0$, the evaluations at the rays of $A$ on $V$ satisfy a linear relation with all coefficients nonzero. Evaluation at one ray is nonzero. For two rays, a relation makes the tensors $\phi\otimes\phi\otimes\overline\phi$ parallel, so the rays coincide. Hence $|A|\ge3$.
3. *Half-mass rule.* Let $s\notin A$ and let $q$ be the number of rays orthogonal to $\phi_s$. Their weight is $1/4$, so $q-m=9/2$, where $m$ is their total $\xi^2$ mass. Since $0\le m\le1$ and $q$ is an integer, $m=1/2$.
4. *$A$ spans $\mathbb C^3$.* Let $\phi_s$ with $s\notin A$ be nonreal, meaning that it is not a phase times a real vector. Write $\phi_s=x+iy$ with $x,y$ linearly independent and real. A real ray orthogonal to $\phi_s$ is orthogonal to $x$ and $y$, so it is unique. By step 3 it exists, belongs to $A$ and has $\xi_a^2=1/2$. If two nonreal rays gave different $a,a'$, these would carry all the mass and $|A|=2$. So one real $a$ is orthogonal to every nonreal ray.
   - If a nonreal ray exists, use $f(\phi)=|\langle a|\phi\rangle|^2|\phi^T\phi|^2$. It equals $|\langle a|\phi\rangle|^2$ on every ray: real rays have $|\phi^T\phi|=1$, and both sides vanish on nonreal rays. The design sum is $1/3$. The Haar average is $1/6$, a contradiction.
   - If all rays are real, $|\phi^T\phi|^2$ has design sum 1 and Haar average $1/2$, a contradiction.
5. *$A$ spans a plane.* Let $s\notin A$. If $\phi_s$ is normal to the plane, all of $A$ is orthogonal to it and $m=1$, against step 3. Otherwise only one ray in the plane is orthogonal to $\phi_s$. As in step 4, one fixed $a\in A$ is orthogonal to all rays outside $A$. Let $b$ be the unit normal of the plane. Then $|\langle a|\phi\rangle|^2|\langle b|\phi\rangle|^2$ vanishes on every ray, but its Haar average is positive, a contradiction. The same function works if there are no rays outside $A$.
6. *$A$ spans a line.* Then $|A|=1$, against step 2.

So $n\ge20$. The script checks the numerical identities in this proof (moments, kernel, $1/4$, $1/2$, $1/6$). It does not formalize the case analysis. For $n=20$ the matrix $I-P$ has rank 2, and step 1 gives no common phase.

## Exploratory numerics (not part of the certificate)

SciPy `least_squares` with an analytic Jacobian, one thread per process. Unknowns: $n$ unnormalised complex 3-vectors, with the weights absorbed in the norms. Target: $`\sum_r v_r^{\otimes3}(v_r^{\otimes3})^\dagger=I_{10}`$ in an orthonormal symmetric basis. The residual is the sum of squares over the real and imaginary parts of the upper triangle. Starts were random Gaussian.

| $n$ | Random starts | Best squared residual |
| ---: | ---: | ---: |
| 18 | 87 | $5.92\times10^{-2}$ |
| 19 | 83 | $4.03\times10^{-2}$ |
| 20 | 470 | $2.31\times10^{-2}$ |
| 21 | 107 | $5.5\times10^{-31}$ |

At $n=20$ the five best values in each batch agreed to about three digits. Local search can miss a small basin, so this is evidence only.

## Search for a later resolution

- Citations of source 1: 23 records in Semantic Scholar and 32 in OpenAlex. Citations of source 2: 41 in OpenAlex (Semantic Scholar was rate-limited). Citations of source 3: 23 in OpenAlex. I screened the titles.
- The closest new item is [Zenodo 25629018](https://zenodo.org/records/25629018) (25 December 2026). Its abstract claims proofs for three *real* configurations from source 2, in $\mathbb R^3$, $\mathbb R^6$ and $\mathbb R^7$. The complex 21-ray set is not among them.
- Zenodo 24959106, on projective three-designs from Clifford orbits, has been deleted. I could not read it, and I do not rely on it. Its title concerns constructions.
- Web searches used the terms: weighted projective 3-design in dimension three, SIC joined with mutually unbiased bases, 20 or 21 points, positive cubature on the complex projective plane, qutrit three-copy minimal measurement.

**Assessment.** No proof of $n\ge21$ and no 20-ray design surfaced. Citation lists and search indexes can miss recent work.

## Candidates rejected first

- *Three orthonormal bases for all pure states in $\mathbb C^4$* (Eur. Phys. J. D 69, 179): arXiv:2607.27719 and a 2026 note report a negative answer.
- *Minimum outcomes for six, seven, eight and nine identical qubits* (source 4): settled or announced in 2026 (source 5 and arXiv:2610.14287).

## Preparation record

1. Read the brief, the repository rules and earlier local packages. Downloaded the issue form and both live catalogs.
2. Rejected the two candidates above after the literature check.
3. Read sources 1–5, rebuilt the 21-ray measurement and derived the bound $n\ge20$.
4. Ran the numerical search and the exact verifier.
5. Repeated the duplicate search before finishing. Nothing was posted.
