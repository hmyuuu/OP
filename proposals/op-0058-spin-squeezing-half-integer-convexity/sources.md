# Sources and what was checked

All checks were made on 28 December 2026.

## Primary source: published version opened

**Vitagliano et al., New J. Phys. 19, 013027 (2017).** DOI [10.1088/1367-2630/19/1/013027](https://doi.org/10.1088/1367-2630/19/1/013027)

- The publisher PDF was downloaded from iopscience.iop.org and read. It is open access and peer reviewed (received 13 September 2016, accepted 20 December 2016, published 20 January 2017).
- Crossref: `journal-article`, New Journal of Physics, volume 19, issue 1, article 013027, IOP Publishing. The record lists no correction.
- Eq. (3) defines `F_J` as a minimum over quantum states. Eq. (6) defines `G_J(X) = F_J(sqrt X)`.
- Footnote 5: "The convexity of F_J(X) is observed numerically [18]." It adds that the convex hull must be used if the function is not convex.
- Section 3: "we can observe numerically that G_J(X) is convex already by itself."
- Appendix B.3, half-integer spin: "the ideas mentioned before cannot be used", and "Based on numerics, we can make the same statements about the convexity of G_J(X)".
- Appendix B.3 also reports that `F_J(X^(1/alpha))` is not convex for `alpha > 2`. The verifier has an exact `alpha = 3` example.

The paper reports the convexity as a numerical observation. It does not use the words "open problem". The question is the missing proof.

## Supporting sources

**Sørensen and Mølmer, Phys. Rev. Lett. 86, 4431 (2001).** DOI [10.1103/PhysRevLett.86.4431](https://doi.org/10.1103/PhysRevLett.86.4431)
- Read as arXiv:quant-ph/0011035. The published PDF was not opened. Crossref confirms the journal record (issue 20, pages 4431–4434).
- It says of convexity: "We can prove this property for integer spins, and for half integer spins in the range of large |<J_z>|".
- It gives the splitting range 0.83 to 0.88 for `J < 100`. My floating-point values lie inside it: 0.8790 at J=3/2, 0.8346 at J=21/2, 0.8631 at J=199/2.

**Fadel and Gessner, Phys. Rev. A 102, 012412 (2020).** DOI [10.1103/PhysRevA.102.012412](https://doi.org/10.1103/PhysRevA.102.012412)
- Read as arXiv:2004.01591, Appendix F. Crossref confirms the journal record.
- It lists convexity under the assumption "S integer" and cites Sørensen and Mølmer for the proof.

**Suzuki and Fisher, J. Math. Phys. 12, 235 (1971).** DOI [10.1063/1.1665583](https://doi.org/10.1063/1.1665583)
- Only the abstract was read (Crossref and OpenAlex). It states the theorem for pair couplings with `J^z >= |J^x|` and `J^z >= |J^y|` in "an arbitrary transverse field (Hx, Hy)".
- It is used only in the integer-spin argument. The open question does not depend on it.

## Search for a later answer

- Three web searches on convexity of the Sørensen–Mølmer functions, half-integer spin and extreme spin squeezing found no proof and no counterexample.
- OpenAlex lists 35 papers citing the 2017 paper. I read all the titles. None announces a proof.
- OpenAlex lists 76 papers since 2021 that cite the 2001 paper and match "convex". I read the first 50 titles. None announces a proof.
- Full-text searches for "convex" in arXiv:2408.15350, 2104.05663, 1609.01609, 1705.09090, 1708.06986 and 2504.07814 found no proof. arXiv:1705.09090 treats a different, planar bound and uses convex hulls.

This is a literature search, not a proof that no answer exists.

## Derived for this proposal, not peer reviewed

- The equivalence between convexity of `G_J` and convexity of `e_J(sqrt s)`.
- The integer-spin argument.
- The small-lambda coefficient `J(J+1)/2 - 1/8` for half-integer spin.

## Candidate rejected before this one

"Do three orthonormal bases distinguish all pure states in dimension four?" was posed in Eur. Phys. J. D (2015). A search found arXiv:2607.27719, which claims to settle it. I dropped it.
