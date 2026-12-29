# [New problem] Can 16 product states leave only genuine entanglement on two qutrits and one ququart?

### Field

Quantum information theory — multipartite entanglement, unextendible product bases and positive partial transpose (PPT).

### Statement

Let $A=B=\mathbb C^3$ and $C=\mathbb C^4$, with the standard Hermitian inner products. **Do there exist 16 nonzero, mutually orthogonal vectors**

$$
p_i=a_i\otimes b_i\otimes c_i \in A\otimes B\otimes C,\qquad i=1,\ldots,16,
$$

**such that every nonzero vector orthogonal to all 16 is entangled across each of $A|BC$, $B|AC$ and $C|AB$?**

For example, on $A|BC$ the requirement is that for every nonzero $u\in A$ and every nonzero $w\in B\otimes C$ some $i$ satisfies

$$
\langle u,a_i\rangle\langle w,b_i\otimes c_i\rangle\ne 0.
$$

Here $w$ may itself be entangled. Impose the corresponding condition on the other two cuts as well. All coordinates may be complex and local factors may repeat. This asks whether a genuinely unextendible product basis (GUPB) attains the counting bound in dimensions $(3,3,4)$.

### Best known result

The bounds I could verify are **$16\le m_{\min}\le23$**. Shi et al. [1, Theorem 1 and Table I, 31 August 2023] give 16 for these exact dimensions. For a family of $m$ rows, at most $m-12$, $m-12$ and $m-9$ other rows can be orthogonal to a given row at $A,B,C$ respectively. Otherwise the joint factors that remain on the corresponding cut cannot span. These three neighborhoods cover the other $m-1$ rows, so $2m\ge32$. At 16 every pair is orthogonal at exactly one site, with local degrees $4,4,7$.

Shi et al. [2, Table I and Eq. (4), 13 August 2026, preprint] give 14 rows on three qutrits. Embed the third qutrit into the first three levels of $C$ and add the nine computational products using its fourth level. This gives 23 rows and keeps the original entangled complement. Their outlook leaves minimum sizes in other spaces open. The December construction [3] settles $(4,4,4)$, a different dimension tuple.

### Why it matters

A yes answer gives a 20-dimensional subspace containing only genuinely entangled nonzero vectors. Its normalized projector is genuinely multipartite entangled and PPT across every cut because partial conjugation preserves orthogonality of the excluded products [1,2]. A no answer limits the dimension attainable by this construction to at most 19.

### How an answer can be checked

**Yes.** Give exact coordinates and check all 120 pairs. For each cut write $p_i=x_i\otimes y_i$ with single-site dimension $d$ and opposite dimension $D$. Check that the $x_i$ span. For every independent choice of $d-1$ of them, let $H$ be their span. Require the $y_i$ with $x_i\notin H$ to have rank $D$. The three $(d,D)$ pairs are $(3,12),(3,12),(4,9)$, so there are at most $120+120+560=800$ tests. This suffices because the local factors killed by any nonzero $u$ span a proper subspace that can be enlarged to such an $H$ using the given factors. A failed rank test gives a product extension via the two orthogonal complements.

**No.** Give a proof over all complex factors, or a reproducible exhaustive certificate with a proof of coverage. For example, one may enumerate edge partitions of the required degrees and certify that every remaining realization fails a rank condition. A search restricted to real vectors, selected symmetries or bounded coefficients cannot establish nonexistence.

### Sources

1. F. Shi, G. Bai, X. Zhang, Q. Zhao and G. Chiribella, [Graph-theoretic characterization of unextendible product bases](https://doi.org/10.1103/PhysRevResearch.5.033144), Physical Review Research **5**, 033144 (2023). [Published PDF](https://hub.hku.hk/bitstream/10722/337820/1/content.pdf), pp. 1 and 5.
2. F. Shi, G. Bai, X. Zhang, Q. Zhao and L. Li, [A Minimum-Cardinality Genuinely Unextendible Product Basis in Three Qutrits](https://arxiv.org/abs/2608.12785), arXiv:2608.12785v1 (2026), especially pp. 2–4.
3. M. Millañanco Fernández, [Minimum genuinely unextendible product bases for three ququarts](https://doi.org/10.5281/zenodo.25164734), preprint, 13 December 2026, Theorem 1.

### Materials

Local draft package with sources.md, duplicate_check.md, verify_proposal.py and verification_output.txt. No public upload.

### Tools used

OpenAI Codex, public literature and GitHub searches, and Python 3 standard-library exact arithmetic.

### AI trajectory

AI-assisted draft. No public trajectory attached.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
