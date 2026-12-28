# Sources and what was checked

All checks were made on 28 December 2026.

## Primary source

**Latorre, Pascual and Tarrach, Phys. Rev. Lett. 81, 1351 (1998).** DOI [10.1103/PhysRevLett.81.1351](https://doi.org/10.1103/PhysRevLett.81.1351)

- The DOI was opened. It leads to the APS article page. Title, volume, page, date and abstract were read there.
- The APS full text needs a subscription and was **not** read. The full text was read as arXiv:quant-ph/9803066v1.
- Crossref: `journal-article`, volume 81, issue 7, pages 1351–1354, 17 August 1998. No correction is listed.
- The APS abstract says the measurements are constructed "up to N=7" and verified as minimal "up to N=5".
- arXiv Eq. (29) is the formula for all N, introduced by "The formula we propose is". The rendered page was checked by eye.
- On N = 6 and 7 the arXiv text says: "we have not been able to rigorously exclude POVMs with one projector less".

**Difference between versions.** The arXiv abstract announces the formula for arbitrary N. The APS abstract does not. The two papers below still attribute a conjecture for general N to the published article. One of them cites it as "Eq. (24)", so the equation number seems to differ in print. Someone with APS access should confirm this before posting.

## Peer-reviewed papers that call it a conjecture

**Iblisdir and Roland, Phys. Lett. A 358, 368 (2006).** DOI [10.1016/j.physleta.2006.05.045](https://doi.org/10.1016/j.physleta.2006.05.045)
- Read as arXiv:quant-ph/0410237. Crossref confirms the journal record. The publisher page refused automated access.
- "...the conjectured minimal number of points given by Eq. (24) of [4]", where [4] is the PRL article.
- "Although the connection doesn't solve the problem of finding minimal optimal povm's, at least it..."
- Its Table I gives 50 (Lebedev) as the best entry for N = 11.

**Vidal, Latorre, Pascual and Tarrach, Phys. Rev. A 60, 126 (1999).** DOI [10.1103/PhysRevA.60.126](https://doi.org/10.1103/PhysRevA.60.126)
- Read as arXiv:quant-ph/9812068. After Eq. (5.4) it says that for N > 5 the minimal pure-state number "relies on a conjecture proposed in [3]", where [3] is the PRL article.

## Supporting sources

**McLaren, Math. Comp. 17, 361 (1963).** DOI [10.1090/S0025-5718-1963-0159418-2](https://doi.org/10.1090/S0025-5718-1963-0159418-2)
- The scanned **journal version** was read from a university copy (linux.ime.usp.br). The AMS page blocked automated access. Crossref confirms the record.
- Table 2 lists degree 14 with 72 points and icosahedral symmetry. The text calls it "super-efficient (E > 1)".
- The point was recomputed to 62 digits. The verifier confirms all equations through degree 14.
- The paper does not mention quantum measurements. The comparison with the 1998 formula was made for this proposal.

**Elzenaar and Waldron, J. Combin. Des. 33, 222 (2025).** DOI [10.1002/jcd.21979](https://doi.org/10.1002/jcd.21979)
- Read as arXiv:2405.19353. Crossref confirms the journal record. The Wiley page refused automated access.
- Table 1, row "5 3 24 35": 24 weighted lines in R^3 for t = 5. This is 48 outcomes at N = 11. The row t = 6 has 32 lines, which is 64 outcomes at N = 13.
- The table is "calculated numerically". It is not a proof of minimality. It covers antipodal sets only.

**Cheng and Yu, arXiv:2609.40210 (30 September 2026).** Preprint, not peer reviewed.
- Theorem 1.1: a positive rule of degree 2m+1 cannot have (m+1)(m+2)+1 nodes. For m = 5 this excludes 43.
- Exact values are given for N = 7 and 9. For N = 6 and 8 the paper says: "The proof is currently being prepared."

**Gorbachev, arXiv:2610.14287 (9 October 2026).** Preprint. It proves that 18 is minimal for N = 6.

**Tanaka, Zenodo 10042399 (2023).** Dataset. Only the file names were used: 28, 42, 58 and 77 points for degrees 8, 10, 12 and 14. The 77 is not optimal, because McLaren has 72.

## Why the obvious choice was rejected

The first candidate was N = 6: can 17 outcomes suffice? The two 2026 preprints above settle N = 6 and N = 7. So the proposal moved to N = 11, the smallest case where the formula's value was not reached.

## Search for an answer at N = 11

- OpenAlex lists 96 papers that cite the PRL article. All returned titles were read. None announces a minimum for N = 11.
- OpenAlex lists four papers that cite arXiv:2609.40210. One is relevant: W. Xie, "Spherical designs near the Fisher bound" (Zenodo 24858936, December 2026, not peer reviewed). Its Theorem 4.1 forces antipodal pairs only if every weight is almost 1/42. This does not cover 44 to 46 outcomes with free weights.
- The 30 newest arXiv records for "cubature" and "sphere" were read by title. arXiv:2611.36828 was opened. It does not treat this count.
- Web searches for degree-11 rules with 46, 47 or 48 nodes found no proof and no 46-node rule.

This is a literature search, not a proof that no answer exists.

## Made for this proposal, not peer reviewed

- The exact proof that 48 outcomes suffice at N = 11. I did not find an earlier exact proof, but one may exist.
- The remark that McLaren's rule contradicts the 1998 formula at N = 14.
- The exclusion of n = 42. The verifier checks the arithmetic step. The reduction to 21 equal-weight antipodal pairs is standard; see Lemma 4.1 of arXiv:2609.40210.
- The numerical searches: 1,436 free and 1,728 antipodal starts at 46, and 1,002 free starts at 47.
- A symmetry scan of sets with 43 to 47 points, for point groups of order 6 or more. It ran 1,309 of 1,660 orbit patterns, so it is incomplete. It only included patterns with at most one more equation than unknowns.

An early version of the symmetry scan reported false solutions with 44 and 46 points. The cause was a wrong column in the invariant basis. The code was corrected, and every hit is now tested against all 144 equations. The numbers above are from the corrected code.

The search scripts are in `screen/` in the working folder. They are not part of the deliverables.
