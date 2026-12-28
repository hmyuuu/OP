# [Challenge] PC-6937: Cooperative emission can give g⁽²⁾(0) far below one half, so the "cannot be met" premise is false

### Problem

[PC-6937](https://openrsi.foundation/openrsi-physics/commons/p/PC-006937/) · Quantum non-Gaussian light from cooperative hBN B-centre emission

### Challenge type

Statement is ambiguous or differs from its source

### Description

The card states as fact:

> N equally bright, independent emitters give an intensity correlation g⁽²⁾(0) = 1 − 1/N, and cooperative emission raises it. Criteria that need g⁽²⁾(0) below one half, as for single-photon sources, therefore cannot be met.

The first clause is correct for distinguishable emitters. The rest is false as a general statement. Cooperative emission can raise **or lower** g⁽²⁾(0). The simplest superradiant state is a counterexample.

**Counterexample.** Two emitters share one excitation, $|S\rangle=(|eg\rangle+|ge\rangle)/\sqrt2$. This state decays at the cooperative rate $\gamma(1+f)$, which tends to $2\gamma$ at small separation. It emits exactly one photon. Hence $g^{(2)}(0)=0$. For N emitters, the shared single excitation decays at up to $N\gamma$, again with $g^{(2)}(0)=0$. This light is collective "through its decay rate", as the card requires, and it is quantum non-Gaussian at every nonzero collection efficiency.

**Why this matters for the card.**

1. It wrongly closes a valid route. Dipole coupling at sub-wavelength separation shifts the doubly excited state out of resonance. A resonantly driven pair then acts as one collective single-photon source. Tests that need $g^{(2)}(0)<1/2$ are possible in principle.
2. It makes the card inconsistent. The only `settled` entry offers the $g^{(2)}$, $g^{(3)}$ bound of arXiv:2511.08488 as "a possible witness for an hBN experiment". That witness is $\sqrt{g^{(3)}}+3\sqrt{g^{(2)}}<2$, so it needs $g^{(2)}<4/9$. If the card's premise held, $3\sqrt{g^{(2)}}\ge 3/\sqrt2>2$, and the witness could never fire.
3. It biases the no-go branch. A solver could show that the (N+1)-fold test fails and rely on the premise to exclude every low-$g^{(2)}$ test. That no-go would be invalid.

**Suggested correction.** Replace the two sentences with:

> N equally bright, independent and distinguishable emitters give g⁽²⁾(0) = 1 − 1/N. Cooperative emission can raise or lower this value, depending on excitation, dipole coupling, dephasing and the collected mode. The source reports about 0.62 for its two-emitter ensemble, so criteria that need g⁽²⁾(0) below one half are not met by that measurement. A shared single excitation can meet them.

Also add to the `settled` entry that its witness applies only for g⁽²⁾ < 4/9, and so not to the reported value of about 0.62. If the card is meant to cover multiphoton light only, it should say so and exclude the single-excitation case explicitly.

**Scope.** This challenge does not claim that room-temperature hBN reaches this regime. Strong dephasing removes the effect (see the last control below). It shows that the stated impossibility does not follow from cooperativity.

### Evidence and references

**Exact driven model.** Take two emitters with single-emitter rate $\gamma=1$, cooperative decay $\gamma_{12}=f$ and dipole coupling $J$. For parallel dipoles normal to the separation axis, with $x=kr$ in a homogeneous medium,

$$
f=\tfrac32\left(\frac{\sin x}{x}+\frac{\cos x}{x^2}-\frac{\sin x}{x^3}\right),\qquad
J=\tfrac34\left(-\frac{\cos x}{x}+\frac{\sin x}{x^2}+\frac{\cos x}{x^3}\right).
$$

At $x=3/10$ (separation about $\lambda/21$ in the medium), rational Taylor bounds give $f>49/50$ and $J>26$. The table uses these two rounded values. The drive is tuned to $|S\rangle$, with amplitude $1/7$ on each emitter. Each steady state is solved exactly over the Gaussian rationals. The two columns count all emitted light, and the symmetric mode $\sigma_1^-+\sigma_2^-$ alone.

| Case | g⁽²⁾(0), all light | g⁽²⁾(0), symmetric mode |
|---|---|---|
| Cooperative, J = 26, no dephasing | 0.00039 | 0.00039 |
| Same, pure dephasing 1γ | 0.00152 | 0.00155 |
| Same, pure dephasing 5γ | 0.01319 | 0.01345 |

All values lie below both 1/2 and 4/9.

**Certification.** With collection efficiency $\eta$, the pulse from $|S\rangle$ is $(1-\eta)|0\rangle\langle0|+\eta|1\rangle\langle1|$. It has $g^{(2)}=g^{(3)}=0$, so it satisfies $0<2$ and is certified by the witness the card cites. With 1% double and 90% single excitation, the pulse-integrated value is still $g^{(2)}=0.0236$.

**Negative controls.** The same code finds no violation in these cases:

- A fully inverted pair emits two photons and gives pulse-integrated $g^{(2)}=1/2$ exactly.
- Independent pairs give exactly 1/2 for all light, whether pulsed, incoherently pumped, or driven with dephasing.
- Incoherently pumped cooperative emitters give 1.359. Here cooperativity does raise $g^{(2)}(0)$, as the card says.
- Removing the dipole coupling from the driven cooperative pair gives 0.912.
- Dephasing of 100γ, larger than J, gives 0.774.

`verify_challenge.py` uses only the Python standard library and rational arithmetic. It passes 40 of 40 checks.

**Sources opened (29 December 2026).**

- [Khanonkin et al., arXiv:2601.21544v1, 29 January 2026](https://arxiv.org/abs/2601.21544), the card's posing source. It infers two emitters from a measured g⁽²⁾(0) of about 0.62. It says that, if cooperativity exists, a bunching antidip gives g⁽²⁾(0) above 1 − 1/N, and cites its references 38–40. It does not say that criteria below one half cannot be met. That conclusion is the card's addition.
- [Cygorek et al., arXiv:2208.06258v2, 26 February 2023](https://arxiv.org/abs/2208.06258), Phys. Rev. A 107, 023718. This is reference 40 of the posing source. Its introduction says that g⁽²⁾(0) for two trapped ions was "demonstrated to exceed or fall below the expected value of 1/2 for two identical uncorrelated emitters, depending on the detection angle". It also reports that weak coherent driving with equal phases gives symmetric-mode zero-delay coincidences below 1, suppressed relative to incoherent pumping. So the cited literature describes changes in both directions.
- [Hotter et al., arXiv:2511.08488v2, 23 June 2026](https://arxiv.org/abs/2511.08488), Eq. (18) and conclusion. The witness holds for g⁽²⁾ < 4/9. The authors state that quantum non-Gaussianity "for states with n ≥ 2 cannot be detected" by it.

**Duplicate search.** Open and closed issues were searched for the card number, both arXiv numbers and the topic. No challenge or solution for PC-6937 was found. Challenges #4724 (PC-14191) and #4725 (PC-1557) also mention non-Gaussianity but concern other cards and other defects.

### Exploit submission

Not applicable. The card uses expert review and has no automatic checker. The state $|S\rangle$ above is the explicit counterexample to the premise.

### Affected submission

None identified. The card has no listed community solution.

### AI trajectory

An AI agent screened open quantum-optics and quantum-metrology cards, opened the sources above, and compared the card's wording with them. It built the two-emitter model in the symmetric/antisymmetric basis, then rebuilt it independently in the product basis for the verifier. The two versions agree. The agent then added the negative controls, including the dephasing case that limits the claim.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
