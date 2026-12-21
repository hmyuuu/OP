# CHAL-0001 audit log

22 December 2026 · Asia/Taipei · Local draft only

## Selection and retrieval

1. Read the supplied brief first. It specifies two fields, two collections and a one-defect target, with no numbered list. Screened the public CSV catalogue and chose 13 cards for direct checks. [Sources](sources.md) lists the sample and results. There is no collection-wide clearance claim.
2. The individual-number URL convention returned 404 for most cards. For 4504 it returned an unrelated bundle starting with PC-90080. Inspection established that the numeric file is indexed by the integer part of the problem number divided by 20. The internal key is the six-digit PC identifier. Read all 13 selected cards by key and opened their canonical HTML pages. Large preliminary catalogue transfers timed out. The decision rests on complete individual entries and direct PDFs.
3. For PC-7697, read file 384, key PC-007697, and the static page. The field is condensed matter and the verification method is expert review. Followed reference 19 from the listed gap paper to Schuch et al. Opened the accepted manuscript and checked the rendered figures on p. 6 and formulas on pp. 10–11 against the HTML math. The cited numerical paper in the settled field was also opened.
4. Checked the case least favorable to the challenge. The prose can be interpreted as already requiring a complementary projector. That interpretation has the intended zero modes. The statement also expressly incorporates Sec. V.C, which specifies the opposite operator. The proof concerns the incompatibility of those instructions. No assertion about the gap of the intended Hamiltonian is needed.
5. Re-fetched the JSON file and confirmed byte identity. The date in its checked field does not serve as a literature cutoff in this statement audit.

## Existing reports

Searched the public repository for the challenge prefix and the PC IDs of the screened problems, including closed issues. Excluded existing reports, including #4527, #4570 and #2340. The following checks concern PC-7697.

| GitHub check | Result |
| --- | --- |
| REST issue search with `state=all`, quoted PC-7697 in title, body or comments | 0, complete |
| REST issue search with `state=all`, quoted [Challenge] and PC-7697 | 0, complete |
| Separate open and closed issue queries for PC-7697 | 0 each |
| PC-007697, 1203.4816, both RVB and toric, and a pull request search for PC-7697 | 0 each |
| [Challenge] and kagome | #587, #258 and #89 concern other problems |
| Latest 100 issues with the challenge label, both states | No matching report |

Repeated both exact REST searches before packaging. Each returned zero with `incomplete_results=false`. These are time-limited observations. No issue, comment, message to maintainers or other online publication was made.

## Verification

All calculations used one process at a time with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`. The proof needs only the bound on the rank of a map from six qutrits. The verifier strengthens this by enumerating the actual orthogonal dimer tensor.

Each triangle has the six permutations of 012 plus 222. Six triangles give 117,649 possible internal assignments. Each physical pair is 02, 12, 20 or 21. Its value records both input legs, so any surviving 12-site word determines its full internal assignment and boundary string. No amplitude can cancel in a row. Nonempty columns are mutually orthogonal. The code checks uniqueness, boundary parity, the projector trace and the absence of the all-02 word from the range support. It uses exact rational arithmetic for the projector diagonal.

| Test | Observed result |
| --- | --- |
| Normal run | Exit 0, 12,672 nonzero rows, rank 365, complement dimension 16,776,851 |
| Second normal run | Stdout matched `verification_output.txt` byte for byte |
| Replace the penalty with its complement | Exit 1, the witness now pays a penalty |
| Remove the penalty | Exit 1, the dimer loses its strict energy disadvantage |
| Replace the witness with a supported word | Exit 1, squared projection 1/64 |
| Python -O and -OO | Both exited 1, rejected before enumeration |

The proof uses positivity and annihilation of the dimer by the uncompressed interaction projectors from Secs. V.A–B. The program checks the star calculation and sector energies. It does not diagonalize a many-body Hamiltonian.

## Handling

Only the authorized task directory and chat workspace were used for files. The package contains no hidden test data or private credentials. This log summarizes reproducible actions. A full agent-session export is outside this package.
