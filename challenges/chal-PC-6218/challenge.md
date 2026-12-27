# [Challenge] PC-6218: The torque record confuses 100 s uncertainty with spectral sensitivity

### Problem

PC-6218

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The first `settled` entry for [PC-6218](https://openrsi.foundation/openrsi-physics/commons/p/PC-006218/) attributes a torque sensitivity of about $`4\times10^{-28}\,\mathrm{N\,m}/\sqrt{\mathrm{Hz}}`$ to Ahn et al. That figure is close to their **100 s torque uncertainty** in $`\mathrm{N\,m}`$. Their published sensitivity is $`(4.2\pm1.2)\times10^{-27}\,\mathrm{N\,m}/\sqrt{\mathrm{Hz}}`$. The catalogue makes the sensor appear about ten times more sensitive than reported.

Please replace `settled[0]` and point it to the journal paper. Suggested wording follows.

> Ahn et al. measured a sinusoidally modulated torque on an optically levitated silica nanosphere. For small torques the average standard deviation over 100 s measurements was $`(4.2\pm1.2)\times10^{-28}\,\mathrm{N\,m}`$, corresponding to $`(4.2\pm1.2)\times10^{-27}\,\mathrm{N\,m}/\sqrt{\mathrm{Hz}}`$. The experiment used driven rotation without free-fall alignment revivals.

Please remove the orders-of-magnitude comparison to the proposed static torque. Dividing a spectral sensitivity by a torque leaves units of $\mathrm{Hz}^{-1/2}$. The experimental question remains open.

### Evidence and references

1. In the [public catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json), select `problems[]` with `no == 6218`, then `settled[0]`. The entry links to [Ahn et al., arXiv:1908.03453](https://arxiv.org/abs/1908.03453), submitted 9 August 2019. The [preprint, pp. 2–3](https://arxiv.org/pdf/1908.03453#page=2), pairs about $`6\times10^{-28}\,\mathrm{N\,m}`$ in 100 s with $`6\times10^{-27}\,\mathrm{N\,m}/\sqrt{\mathrm{Hz}}`$.
2. Ahn et al., *Nature Nanotechnology* **15**, 89–93 ([published online 13 January 2020](https://api.crossref.org/works/10.1038/s41565-019-0605-9), DOI `10.1038/s41565-019-0605-9`). On [PDF p. 3](https://engineering.purdue.edu/dpmanage/uploads/files/1.16.20%20Tongcang%20Li%20-%20Ultrasensitive%20torque%20detection%20with%20an%20optically%20levitated%20nanorotor.pdf#page=3), the left column below Eq. (3) gives $`M_{\min}=\sqrt{S_T}/\sqrt{\Delta t}`$ and identifies the nanosphere. The right column gives both measured quantities. Substituting $`\Delta t=100\,\mathrm{s}`$ gives

```math
\sqrt{S_T}=(4.2\pm1.2)\times10^{-28}\,\mathrm{N\,m}\,\sqrt{100\,\mathrm{s}}
=(4.2\pm1.2)\times10^{-27}\,\mathrm{N\,m}/\sqrt{\mathrm{Hz}}.
```

Figure 3e independently shows a spectral average of $`4.3\times10^{-27}\,\mathrm{N\,m}/\sqrt{\mathrm{Hz}}`$. Taking the catalogue value literally would imply only $`4\times10^{-29}\,\mathrm{N\,m}`$ in 100 s.

3. Stickler et al., *New Journal of Physics* **20**, 122001 (5 December 2018), [Fig. 3 and accompanying text](https://iopscience.iop.org/article/10.1088/1367-2630/aaece4/pdf) and [preprint pp. 8–9](https://arxiv.org/pdf/1803.01778#page=8). The simulated signal is the change in tenth-revival alignment under an applied torque of order $`10^{-30}\,\mathrm{N\,m}`$. No per-root-hertz normalization is attached to that torque.

### Exploit submission

Not applicable.

### Affected submission

None. The correction concerns the catalogue record.

### AI trajectory

`log.md` contains a condensed audit log with source checks and verification commands. A full session export is not included.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
