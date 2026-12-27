# Redacted activity log · CHAL-0022

This local log records selected actions, inputs and results from the Codex audit on 2026-12-28 in Asia/Taipei. It omits private session information, machine paths and unrelated search results. It is a curated account of the work, without a raw session export.

## 1. Find and screen candidates

- Opened `BRIEF.md` first. Applied its exclusion list when selecting cards from the public catalog. Used the assigned estimation, sensing and control scope. All command-line computations used `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1` and `RAYON_NUM_THREADS=1`.
- Used GitHub `fetch_file` on `OpenRSI-Foundation/physics-commons` for `problems/index.csv` (blob `48346333279831f10af2b812dad610ffda90f71a`) and `.github/ISSUE_TEMPLATE/challenge-problem.yml` (blob `1d207e444a630d8ad3f532a50a5e47de800b13b1`). Filtered the catalog for topics including Fisher information, estimation, sensitivity, quantum control, state transfer and sensing.
- Read public statements and current community results from the website. Screened Founding and Community entries. Representative checks included the PC-90121 Rydberg drive convention against the public Hamiltonian in proposal #1229, the PC-90469 exchange sequence against Fong and Wandzura, and the PC-90916 distinction between survival probability and reaction yield. None of these supplied the challenge. Dropped an already documented cooling issue.
- Selected PC-15521 because it makes a specific experimental claim about the minimum added torque spectrum. No private task package, answer or test was accessed.

## 2. Establish the exact claim

- Read the public HTML for PC-015521 and its JSON statement in `data/commons/p/776.json`. The card has three paragraphs. The last two specify the noise budget and the experimental criterion.
- Compared plain text after normalizing whitespace and the rendered superscript on Omega. The entire statement matched. The JSON value and literature check date are identified in [sources.md](sources.md).
- Used the web PDF reader to examine arXiv 2012.14231, 2109.08444, 1607.06831 and 2011.14716. Checked the exact equations and journal dates in [sources.md](sources.md). The original levitated-particle experiment concerns backaction heating. The separate linear-response paper states the extra conditions for the SQL explicitly.

## 3. Check public overlap

- Called GitHub `search_issues` in the specified repository with no state filter for the plain ID, padded ID, ID plus challenge tag and associated terms. Repeated the plain and tagged ID searches with each of the two explicit states. No matching issue in either state.
- Called GitHub `search_commits` for the ID. No matching commit. Checked the present card for a correction. Its formula still omits the covariance. Search links and results appear in [sources.md](sources.md).

## 4. Reproduce and test the effect

- Built a linear angular readout with one optical vacuum input and two choices of local oscillator phase. Used the same stable oscillator and optical coupling for both. The independent bath includes the zero-temperature term.
- Wrote `verify_challenge.py` using exact fractions. Computed each noise spectrum from the covariance matrix and independently by squaring the coefficients of the two input vacuum quadratures. Checked their equality, the minimum uncertainty determinant, the balance of both terms, the bath floor, the squared angular gain and the uncorrelated control.
- Ran `python3 -IBS verify_challenge.py` and saved [the complete output](verification_output.txt). The control gives 1. The two phase settings give 144841/159999 and 176761/159999 in SQL units. Their difference is 80/401. The checks passed. A repeat run matched the saved text.
- Prepared the ten-section draft under the statement category. The sole named contributor is the one specified in the brief. Personal licensing and credit choices are left unchecked. No public issue, external message or upload was made.
