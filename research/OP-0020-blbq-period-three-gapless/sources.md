# Sources and scope of the spin-chain conjecture

Checked on 21 December 2026. I opened each of the five arXiv PDFs directly, read the relevant passages, and compared the title, author list, identifier and version with the abstract record. Publication dates below refer to the APS records. The equation, section and figure pointers use the arXiv PDFs.

## 1. Where the problem is stated

Robert Ferydouni and Bruno Nachtergaele, *On the Spectrum of Some Temperley-Lieb Spin Chains*, 29 September 2026. [arXiv:2609.38074v1](https://arxiv.org/abs/2609.38074) · [PDF](https://arxiv.org/pdf/2609.38074) · [DOI](https://doi.org/10.48550/arXiv.2609.38074).

- The introduction on pp. 2–3 identifies the interval and momenta. In §6.2, p. 30, immediately before (6.6), the authors write “this phase is conjectured to be gapless with soft modes at momenta” and specify $\pm2\pi/3$. They also discuss correlations. The proposal isolates the spectral claim.
- On p. 30 the spin-one region has $`K_0>K_2>K_1`$ in the bond-spin notation of (6.4). On p. 31, (6.8) uses $`\cos\theta\,X+\sin\theta\,X^2`$. It has the same spectrum as our bond multiplied by $\cos\theta$ at the corresponding angle. The factor is positive and independent of length at every fixed interior angle.
- The authors do not specify the exact finite-ring limit in the draft. The sequence $L=3n$, one-site translation eigenvalues, absolute crystal momenta and exclusion of the entire ground space are our explicit conventions. These conventions permit an unambiguous energy comparison even at accidental degeneracies. The test asks only for low energies. It does not require a nonvanishing dynamical response matrix element or a proof of critical exponents.
- The singlet Hamiltonian itself is at the other endpoint $\theta=\pi/2$, after shifting and scaling. The extrapolation of one-sided slopes in §6.2.1 concerns a different spacing and takes the perturbation to zero at fixed length. No theorem about that endpoint or those derivatives is used to infer an interior gap.

## 2. Normalization and continuum theory

Chigak Itoi and Masa-Hide Kato, *An extended massless phase and the Haldane phase in a spin-1 isotropic antiferromagnetic chain*. [arXiv:cond-mat/9605105v2](https://arxiv.org/abs/cond-mat/9605105), 8 December 1996 · [PDF](https://arxiv.org/pdf/cond-mat/9605105) · [Phys. Rev. B 55, 8295](https://doi.org/10.1103/PhysRevB.55.8295), 1 April 1997.

Page 2, (1.1), and p. 3, (2.1), give the angle convention and the rescaling $H(\gamma)=H(\theta)/\cos\theta$, $\gamma=\tan\theta$. The introduction specifies a continuum renormalization-group analysis near $\pi/4$. It predicts massless behavior on the higher-angle side. Extending this to a controlled bound on the microscopic chain for each fixed $`\gamma>1`$ is the unresolved step.

## 3. Finite-chain evidence

Andreas Läuchli, Guido Schmid and Simon Trebst, *Spin nematic correlations in bilinear-biquadratic S = 1 spin chains*. [arXiv:cond-mat/0607173v1](https://arxiv.org/abs/cond-mat/0607173), 6 July 2006 · [PDF](https://arxiv.org/pdf/cond-mat/0607173) · [Phys. Rev. B 74, 144426](https://doi.org/10.1103/PhysRevB.74.144426), 26 October 2006.

Equation (1) on p. 1 gives the two couplings. Section II, pp. 2–3, distinguishes the exactly solvable $\theta=\pi/4$ point from the extended phase. It discusses the lowest spin-two mode at the target momenta. The upper panel of Fig. 2 and the accompanying text report static structure factors at $2\pi/3$ up to $L=18$. This size refers to the correlation data. The small-ring energy bounds in the proposal are independent calculations.

## 4. Exact boundary and interior dynamics

Moritz Binder and Thomas Barthel, *Low-energy physics of isotropic spin-1 chains in the critical and Haldane phases*. [arXiv:2005.03643v2](https://arxiv.org/abs/2005.03643), 15 October 2020 · [PDF](https://arxiv.org/pdf/2005.03643) · [Phys. Rev. B 102, 014447](https://doi.org/10.1103/PhysRevB.102.014447), 27 July 2020.

Equation (1) on p. 1 uses the same angle. Section III on p. 3 gives the two soliton dispersions from the nested Bethe ansatz at $\theta=\pi/4$. The first branch vanishes at $0,2\pi/3$ and the second at $0,4\pi/3$, as follows by evaluating the cosines at their domain endpoints. The two-particle threshold hence reaches zero at the stated momenta. In §IV and Fig. 3 the interior spectra are matrix product state calculations. The panels at $0.35\pi$ and $0.45\pi$ show the contraction of the continua. Finite numerical resolution cannot exclude a small positive gap.

## 5. Recent interpretation

Yonatan Lin, Oleg A. Starykh and Anna Keselman, *Probing spinon interactions in the spin-1 bilinear-biquadratic chain*. [arXiv:2604.12975v1](https://arxiv.org/abs/2604.12975), 14 April 2026 · [PDF](https://arxiv.org/pdf/2604.12975) · [Phys. Rev. B 114, 274432](https://doi.org/10.1103/p98l-7b5m), 20 November 2026.

Page 2, §II, (1) includes an overall $|J|$ and gives $k_F=\pi/3$ in the following low-energy discussion. Section III on the same page identifies zero-field soft response at $0,\pm2k_F$. Thus the two nonzero momenta equal $\pm2\pi/3$. The authors use a critical low-energy description to study response. This supplies contemporary physical support without an all-length lattice estimate.

## Independent convention checks

On a bond of total spin $J=0,1,2$, the identity $`2X=(\mathbf S_j+\mathbf S_{j+1})^2-4I`$ gives eigenvalues $-2,-1,1$. Consequently

```math
(K_0,K_1,K_2)=(4\gamma-2,\gamma-1,\gamma+1).
```

The differences $`K_0-K_2=3(\gamma-1)`$ and $`K_2-K_1=2`$ put exactly $`\gamma>1`$ in the region of §6.2. In the magnetic basis let $s=|1,-1\rangle-|0,0\rangle+|-1,1\rangle$. The exchange operator $P$ acts with signs $+,-,+$ in those sectors, and $|s\rangle\langle s|$ is three times the singlet projector, in agreement with [1], (2.2)–(2.3), p. 4. Hence

```math
X+\gamma X^2=\gamma I+P+(\gamma-1)|s\rangle\langle s|.
```

The verifier also checks all 81 entries directly from the ladder operators. This identity sets the normalization used for the integer matrix construction.

## Commons records

The [issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) defines the headings and the consent text. The [participation guide](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/join.txt) gives the catalogue paths. The [founding catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json), [contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json), [benchmark list](https://openrsi.foundation/openrsi-physics/data/commons.json) and [all issue states](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue) were checked separately. The search log records coverage and near matches.
