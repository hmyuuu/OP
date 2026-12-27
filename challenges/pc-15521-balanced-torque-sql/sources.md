# Evidence for PC-15521

## What the card asks

The [public card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015521/) describes continuous angular sensing on a levitated dielectric particle. Paragraph two gives an additive noise budget and identifies the balanced minimum with the SQL. The final paragraph makes balanced imprecision and radiation torque the operational test. Neither paragraph fixes the optical quadrature, imposes zero cross spectrum or restricts the signal to mechanical resonance.

The [public catalog](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/problems/index.csv) lists the problem as open with no machine checker. The [card data](https://openrsi.foundation/openrsi-physics/data/commons/p/776.json) give key `PC-015521`, expert verification, experimental data required and a literature check date of 2026-12-09. The site and JSON statements agree after rendering the exponent on the resonance frequency. SHA-256 of the UTF-8 statement value, without JSON quoting or an added newline, is `25a4669232553ce8bd3727efec35697526af8a0b8a33a648fe5d7d459627201d`.

This is a missing hypothesis in an experimental criterion. All four papers below appeared before the card's check date. No record or priority claim depends on treating that date as a separate freeze date.

## Primary papers opened

Equation numbers refer to the PDFs linked here. Dates are the journal publication dates checked against the publisher metadata in the linked Crossref records.

1. F. van der Laan et al., *Sub-Kelvin Feedback Cooling and Heating Dynamics of an Optically Levitated Librator*, Phys. Rev. Lett. **127**, 123605, [16 September 2021](https://api.crossref.org/works/10.1103/PhysRevLett.127.123605). The card cites [arXiv:2012.14231v2](https://arxiv.org/abs/2012.14231), dated 14 January 2021, with a different preprint title. The [PDF, pp. 3–4](https://arxiv.org/pdf/2012.14231#page=3), describes the reheating protocol and its backaction result. The conclusion puts SQL operation among the goals of future work. The challenge concerns the extra operational definition on the card.
2. F. Tebbenjohanns et al., *Optimal orientation detection of an anisotropic dipolar scatterer*, Phys. Rev. A **105**, 053504, [5 May 2022](https://api.crossref.org/works/10.1103/PhysRevA.105.053504). [arXiv:2109.08444v2](https://arxiv.org/abs/2109.08444), 22 April 2022. [PDF, pp. 3–4](https://arxiv.org/pdf/2109.08444#page=3), Eqs. (7), (9), (12) and (13), gives the angular imprecision, fluctuating torque and ideal noise product for the same type of librator. The discussion following Eq. (12) identifies the single incident dipole mode responsible for each angular backaction. Appendix A treats the local oscillator overlap.
3. F. Ya. Khalili and E. Zeuthen, *Quantum limits for stationary force sensing*, Phys. Rev. A **103**, 043721, [26 April 2021](https://api.crossref.org/works/10.1103/PhysRevA.103.043721). [arXiv:2011.14716v2](https://arxiv.org/abs/2011.14716), 18 December 2020. [PDF, p. 2](https://arxiv.org/pdf/2011.14716#page=2), Eqs. (3)–(7), separates the bath floor, uncorrelated SQL and general noise inequality. [Eq. (43)](https://arxiv.org/pdf/2011.14716#page=5) gives the input-referred noise including the cross spectrum. Use angle and its conjugate torque in place of displacement and force, with both susceptibility modifications zero.
4. N. S. Kampel et al., *Improving Broadband Displacement Detection with Quantum Correlations*, Phys. Rev. X **7**, 021008, [18 April 2017](https://api.crossref.org/works/10.1103/PhysRevX.7.021008). [arXiv:1607.06831v2](https://arxiv.org/abs/1607.06831), 7 March 2017. [PDF, pp. 2–3](https://arxiv.org/pdf/1607.06831#page=2), Fig. 1 and Eq. (1), shows how a homodyne quadrature changes the correlation term. The experiment uses a membrane. Its relevance is the optical readout principle. The numerical example here is derived independently for the torsional response.

## Conventions and physical checks

- **Spectrum.** Integrate a two-sided symmetrized power spectral density with $d\omega/(2\pi)$. Multiplying each spectral density in Tebbenjohanns et al. by $2\pi$ brings Eq. (13) to the product $\hbar^2/4$. Ratios of noise powers to the SQL are unchanged by a common spectral convention change.
- **Coupling.** For a normalized temporal slice with $[\theta,p]=[X,Y]=i$ in the chosen units, the unitary $\exp(iG\theta X)$ shifts $p$ by $GX$ and $Y$ by $G\theta$, leaving $\theta,X$ invariant. The two shifted variables commute because $[p,G\theta]+[GX,Y]=0$. In the continuous limit the coupling per normalized slice scales as $\sqrt{dt}$. The model has no optical spring or dynamical damping. A change in local oscillator phase mixes the two outgoing quadratures without changing the torque drive.
- **Calibration.** The normalized readout is $`(Y_{\mathrm{out}}+qX_{\mathrm{out}})/\sqrt{1+q^2}`$. Dividing by its angular gain $G/\sqrt{1+q^2}$ gives the noise in the draft. The squared relative gain $1/(1+q^2)$ describes quadrature projection. Detector quantum efficiency is unity in this model.
- **Balance.** At fixed $D$ and $q$ the only power-dependent part is $|D|^2(1+q^2)/(2G^2)+G^2/2$. Its minimum occurs at $G^2=|D|\sqrt{1+q^2}$. Both signs therefore give actual minima with respect to strength for the fixed response. A phase rotation alone changes the cross term. The witness needs no scan of trap power.
- **Bath.** Equation (3) of Khalili and Zeuthen gives a zero-temperature symmetrized bath spectrum of $`\hbar|\mathrm{Im}\,D|`$. This is $40$ in the example. Any independent bath adds the same separate contribution to both spectra. The SQL comparison concerns the meter contribution.
- **Limiting case.** At exact mechanical resonance the cross term vanishes for this real cross spectrum. The card permits the off-resonance frequency used here. With $q=0$ the uncorrelated benchmark is recovered at any frequency.

## Duplicate check

The [official issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/challenge-problem.yml) supplies the ten headings. GitHub searches on 2026-12-28 (Taipei) covered both issue states. The unfiltered query includes all states. Explicit open and closed queries independently returned zero for both the ID and the ID with the challenge tag.

| Search in OpenRSI-Foundation/physics-commons | Result |
|---|---|
| [PC-15521 in titles, bodies and comments](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-15521%22%20in%3Atitle%2Cbody%2Ccomments) | 0 |
| [PC-015521 in titles, bodies and comments](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-015521%22%20in%3Atitle%2Cbody%2Ccomments) | 0 |
| [PC-15521 and the challenge tag](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-15521%22%20%22%5BChallenge%5D%22) | 0 |
| [Challenge titles with PC-15521](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22%5BChallenge%5D%22%20in%3Atitle%20%22PC-15521%22) | 0 |
| [Imprecision and backaction](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22imprecision%22%20%22backaction%22) | 0 |
| [Commits mentioning PC-15521](https://github.com/OpenRSI-Foundation/physics-commons/commits/main/?query=PC-15521) | 0 search hits |

Additional title and topic searches for torque sensing, radiation torque and levitated librators returned only other problems. No matching challenge, submission or maintainer correction was found. The live card still contains the disputed criterion.
