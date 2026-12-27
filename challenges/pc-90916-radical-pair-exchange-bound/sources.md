# Sources and verification notes

## Physics Commons reporting rules

The following files were read from the official GitHub repository at revision `05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc`.

- The [Challenge issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc/.github/ISSUE_TEMPLATE/challenge-problem.yml) supplies the field order, category choices and confirmation text. It asks for a correction, dated sources or reproducible evidence, and assigns the `red-team` role to the person who identified the defect.
- The [catalogue guide](https://github.com/OpenRSI-Foundation/physics-commons/blob/05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc/join.txt#L62-L74) identifies the full statement as authoritative. The [prior-work instructions](https://github.com/OpenRSI-Foundation/physics-commons/blob/05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc/join.txt#L153-L183) distinguish accepted results from the broader search over GitHub issues in all states.
- The [challenge and credit instructions](https://github.com/OpenRSI-Foundation/physics-commons/blob/05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc/join.txt#L297-L335) reserve consent for the contributor. The [contribution rules](https://github.com/OpenRSI-Foundation/physics-commons/blob/05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc/CONTRIBUTING.md#L19-L27) require checked sources and an explicit account of the limits of the result.

## The live statement and its history

- [PC-90916, official problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-090916/), inspected 28 December 2026, Asia/Taipei. The opening **Listed question** describes a static magnetometry problem and states the QFI floor. In **Background from the proposal**, compare the last term of the Hamiltonian with the parenthesis in **Bounded static exchange and hyperfine couplings**. The former uses $`+J\mathbf S_A\cdot\mathbf S_B`$. The latter associates $|J|/(2\pi)\le50$ MHz with the scan in arXiv:2506.21389. The challenge concerns that association.
- [Official catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json), `problems[]` entry `no = 90916`, `id = PC-090916`. The fields read `status = open`, `verification = expert`, `checked = 2026-12-26` and `community_issue = 7906`. The third paragraph of `best_known` gives the one-nucleus reference. The entry also lists a community result. The [accepted contributions file](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) identifies it under `solutions["8879"]`. The separate [result-record index](https://openrsi.foundation/openrsi-physics/data/records/index.json) had no matching problem.
- [Proposal #7906](https://github.com/OpenRSI-Foundation/physics-commons/issues/7906), opened 25 December 2026 UTC and [accepted 26 December](https://github.com/OpenRSI-Foundation/physics-commons/issues/7906#issuecomment-8085377479). Use its revised body, especially **Statement**, **Best known result** and **How an answer can be checked**. The last section fixes the calibration angle at $27.2^\circ$. The [revision reply](https://github.com/OpenRSI-Foundation/physics-commons/issues/7906#issuecomment-8081496176) gives the single-nucleus data, $J=-d$ and the rounded QFI and efficiency.
- [Solution #8879](https://github.com/OpenRSI-Foundation/physics-commons/issues/8879), submitted and [accepted as AI-checked](https://github.com/OpenRSI-Foundation/physics-commons/issues/8879#issuecomment-8100047170) on 26 December 2026 UTC. **Result**, item 4, reports a separate one-nucleus check. In order, $p_S,F,\mathcal F,F/\mathcal F$ round to $0.327812,0.037335,0.097595,0.382547$. The local script recomputes these from the problem's equations. The four-nucleus result plays no role in the derivation.

## Exchange convention in the original publication

L. D. Smith, F. T. Chowdhury, J. Glatthard and D. R. Kattnig, *Interradical motion can push magnetosensing precision toward quantum limits*, [Physical Review Applied **25**, 024074](https://journals.aps.org/prapplied/abstract/10.1103/4l3h-b66c), DOI `10.1103/4l3h-b66c`. The [published PDF, p. 1](https://harvest.aps.org/v2/journals/articles/10.1103/4l3h-b66c/fulltext#page=1) gives **24 February 2026**.

| Published PDF location | What to check |
| --- | --- |
| [p. 2, Eqs. (1)–(2)](https://harvest.aps.org/v2/journals/articles/10.1103/4l3h-b66c/fulltext#page=2) | The dipolar tensor and the scalar exchange enter separately. The exchange term carries a factor of $-2$. |
| [p. 8, Eq. (A2)](https://harvest.aps.org/v2/journals/articles/10.1103/4l3h-b66c/fulltext#page=8) and [p. 10, Eq. (A4) and following line](https://harvest.aps.org/v2/journals/articles/10.1103/4l3h-b66c/fulltext#page=10) | The dipole has the same traceless form after aligning the axis. The exchange coefficient is $-2J(r)$ with $`J(r)=J_0\exp[-\beta(r-r_0)]`$. At $r=r_0$ the exponential is one. |
| [p. 6, Fig. 4 caption](https://harvest.aps.org/v2/journals/articles/10.1103/4l3h-b66c/fulltext#page=6) | The scan includes a static curve. The axis is $J_0/(2\pi)$ from $-50$ to $+50$ MHz. These are the scan limits at issue. |
| [p. 5, Fig. 3(b) caption](https://harvest.aps.org/v2/journals/articles/10.1103/4l3h-b66c/fulltext#page=5) | A concrete reference value is $J_0/(2\pi)=39$ MHz. Only the coefficient at the reference distance is compared. |
| [p. 13, Eq. (D2)](https://harvest.aps.org/v2/journals/articles/10.1103/4l3h-b66c/fulltext#page=13) and [p. 15, Eqs. (H1)–(H2)](https://harvest.aps.org/v2/journals/articles/10.1103/4l3h-b66c/fulltext#page=15) | The uncorrelated random-field dissipator uses individual spin components. The singlet measurement uses the probability conditional on survival. The static model, state reduction and floor in the numerical test are taken directly from PC-90916. |

The [arXiv history](https://arxiv.org/abs/2506.21389) identifies v2 as **18 November 2025**. In the [preprint PDF, p. 11](https://arxiv.org/pdf/2506.21389#page=11) Eq. (A4) has the same normalization. See also [Fig. 4 on p. 6](https://arxiv.org/pdf/2506.21389#page=6) and [Fig. 3 on p. 5](https://arxiv.org/pdf/2506.21389#page=5). Both versions predate the proposal.

## Inputs for the static cross-check

P. J. Mohr, D. B. Newell, B. N. Taylor and E. Tiesinga, *CODATA recommended values of the fundamental physical constants: 2022*, Rev. Mod. Phys. **97**, 025002, DOI `10.1103/RevModPhys.97.025002`. The [published PDF, p. 1](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf#page=1) gives **30 April 2025**. [Table XXXIII, p. 45](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf#page=45) supplies the SI inputs below. The [NIST numerical table](https://physics.nist.gov/cuu/Constants/Table/allascii.txt) agrees.

| Quantity | Value used |
| --- | --- |
| Planck constant $h$ | $6.62607015\times10^{-34}$ J Hz $^{-1}$, exact |
| Vacuum permeability $\mu_0$ | $1.25663706127\times10^{-6}$ N A $^{-2}$, nominal |
| Bohr magneton $\mu_B$ | $9.2740100657\times10^{-24}$ J T $^{-1}$, nominal |

All other physical inputs come from the statement and the one-nucleus calibration in #7906. The QFI values for the intentionally misconverted inputs and the independent frequency perturbations are new control calculations documented in [README.md](README.md).
