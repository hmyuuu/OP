# PC-3055 — Proofs

**Card:** PC-3055 (PC-003055). Persistence of the low-temperature super-Arrhenius-to-Arrhenius crossover under isobaric cooling and in fragile liquids.
**Status of this submission:** **Partial Result.** The isobaric half of the question is answered conditionally. It is answered unconditionally for pure inverse-power-law (IPL) mixtures. The fragile-liquid half is reduced to an isochoric question but is not decided.
**Contributor:** Huai-Ming Yu (Independent researcher, https://github.com/hmyuuu).

Every identity and inequality below that the verifier checks is listed with its check ID (A1 … D3) from `verify_all.py`.

---

## 0. Setting and notation

- Classical particles of mass $m$. Units: $k_B = 1$, $m = 1$. $\beta = 1/T$.
- A state is $(\rho, T)$. $\tau(\rho,T)$ is a structural relaxation time.
- A **path** is a $C^1$ curve $T \mapsto \rho(T)$. Its log-expansivity is
  $$a(T) := -\frac{d\ln\rho}{d\ln T}.$$
  On an isochore $a = 0$. On an isobar $a = \alpha_P T$, with $\alpha_P = -(\partial\ln\rho/\partial T)_P$.
- The apparent activation energy along a path is $E_{\rm path}(T) := d\ln\tau/d\beta$. This is Eq. (12) of the source paper (Ciamarra, arXiv:2610.36071). $E_V(\rho,T) := (\partial \ln\tau/\partial\beta)_\rho$ is the isochoric value. $E_P$ is the isobaric value.

**Hypothesis DS$_p$ (density scaling).** On a domain $\mathcal D$ of states there are $C^1$ functions $h>0$ and $L$, and constants $p_\rho, p_T$, such that
$$\ln\tau(\rho,T) = L(\Gamma) - p_\rho\ln\rho - p_T\ln T + {\rm const},\qquad \Gamma := h(\rho)/T. \tag{DS}$$
We write $\gamma(\rho) := d\ln h/d\ln\rho$.

Two cases of DS appear in the literature. Both were checked in primary sources:
- **Reduced-unit (isomorph) form.** $p = (1/3, 1/2)$. Bøhling et al., arXiv:1112.1602 (New J. Phys. 14, 113035 (2012)), write $\tilde\tau = f(g(\tilde\rho)/T)$ with $\tilde\tau_\alpha \equiv \rho^{1/3}(k_BT/m)^{1/2}\tau_\alpha$. For Lennard-Jones systems their Eq. (9) is $g(\tilde\rho) = \tilde\rho^4(\gamma_*/2-1) - \tilde\rho^2(\gamma_*/2-2)$. They also state $\gamma = d\ln g/d\ln\rho$.
- **Raw-time power-law form.** $p = (0,0)$ and $h = \rho^\gamma$. Casalini & Roland, arXiv:cond-mat/0503489 (Phys. Rev. E 72, 031503 (2005)), write $\log\tau = \Im(T v^\gamma)$.

---

## 1. Lemma 0 — Exact density scaling for IPL mixtures

**Lemma 0.** Take a mixture with pair potentials $v_{ij}(r) = \epsilon_{ij}(\sigma_{ij}/r)^n$. All pairs have the same $n$. The diameters $\sigma_{ij}$ are arbitrary, so polydisperse and non-additive mixtures are included. There is no cutoff. The dynamics is Newtonian. Then DS$_p$ holds exactly on the whole state space, with $h = \rho^{n/3}$, $\gamma = n/3$ and $p = (1/3,1/2)$. This holds for any relaxation time defined from a correlation function whose probe length scales with $\rho^{-1/3}$, for example $F_s(q,t)$ with $q \propto \rho^{1/3}$ or a nearest-neighbour bond-breaking function.

*Proof.* $U(\lambda x) = \lambda^{-n}U(x)$, so $\nabla U(\lambda x) = \lambda^{-n-1}\nabla U(x)$. Let $x(t)$ solve $\ddot x = -\nabla U(x)$. Set $\kappa = \lambda^{1+n/2}$ and $y(s) = \lambda x(s/\kappa)$. Then
$$y''(s) = \lambda\kappa^{-2}\ddot x = -\lambda^{-n-1}\nabla U(x) = -\nabla U(y).$$
So $y$ is a Newtonian trajectory. Its velocities are $y' = \lambda^{-n/2}\dot x$, so its kinetic temperature is $T' = \lambda^{-n}T$. The box scales by $\lambda$, so $\rho' = \lambda^{-3}\rho$. The Boltzmann weight $e^{-U(y)/T'} = e^{-U(x)/T}$ is preserved, so equilibrium ensembles map to equilibrium ensembles. Time scales by $\kappa$, so $\tau' = \kappa\tau$. Then
$$\Gamma' = \rho'^{n/3}/T' = \Gamma,\qquad \tilde\tau' = \tau'\rho'^{1/3}T'^{1/2} = \lambda^{1+n/2-1-n/2}\,\tilde\tau = \tilde\tau.$$
Any two states with equal $\Gamma$ are connected by $\lambda = (\rho/\rho')^{1/3}$. So $\tilde\tau$ depends on $\Gamma$ only. $\square$

Primary-source support: Gnan et al., arXiv:0905.3497 (J. Chem. Phys. 131, 234504 (2009)): "In reduced units the dynamics of an IPL liquid is also invariant along the ρ^(n/3)/T=Const. curves". Also: "Although only IPL liquids have exact isomorphs …".

*Verifier.* B1 and B3 check the scaling for velocity Verlet, in exact rational arithmetic. They use a 3-particle non-additive mixture and $n = 10$ and $n = 12$. The trajectory maps exactly under $x \to \lambda x$, $v \to \lambda^{-n/2}v$, $\Delta t \to \lambda^{1+n/2}\Delta t$. B2 shows that adding a smoothing term $c_2(r/\sigma)^2$ breaks the exact map.

**Important caveat.** The polydisperse model behind Fig. 2 of the source paper is the Guiselin–Scalliet–Berthier model (arXiv:2103.01569, Nat. Phys. 18, 468 (2022), Methods Eq. (2)). Its potential is $\epsilon(\sigma_{ij}/r)^{12} + c_0 + c_2(r/\sigma_{ij})^2 + c_4(r/\sigma_{ij})^4$, cut at $r/\sigma_{ij} = 1.25$. The polynomial terms break Lemma 0. So for that model, DS is an approximation and not a theorem. (The source paper's text describes "the three-dimensional … model with repulsive $r^{-10}$ interactions studied so far" in the context of Refs. [13, 36]. Its Fig. 2 data come from Ref. [29], the Guiselin et al. model.) For the Kob–Andersen (KA) mixture, DS is also approximate. Coslovich & Roland (arXiv:0709.1090, J. Phys. Chem. B 112, 1329 (2008)) report $\gamma = 5.0$ for $m = 12$ LJ liquids, "a value which we also found to provide scaling of D* for … the mixture of Kob and Andersen". Bøhling et al. show that power-law scaling breaks down for KA over large density changes. Their $g(\tilde\rho)$ repairs this.

---

## 2. Theorem 1 — Exact path identity

**Theorem 1.** Assume DS$_p$ on a domain that contains the path. Then at every point of the path
$$\boxed{E_{\rm path} = \big(E_V - p_T T\big)\big(1+\gamma a\big) + p_T T - p_\rho T a,}$$
where $E_V = E_V(\rho(T),T)$ and $\gamma = \gamma(\rho(T))$. For Newtonian reduced units, $p = (1/3,1/2)$:
$$E_{\rm path} = (E_V - T/2)(1+\gamma a) + T/2 - Ta/3.$$

*Proof.* $d\rho/d\beta = -T^2\,d\rho/dT = T\rho a$. With $\Gamma = h\beta$:
$$\frac{d\Gamma}{d\beta} = h + \beta h'(\rho)\,T\rho a = h(1+\gamma a).$$
Also $d(-p_\rho\ln\rho)/d\beta = -p_\rho T a$ and $d(-p_T\ln T)/d\beta = p_T T$. So
$$E_{\rm path} = L'(\Gamma)\,h(1+\gamma a) - p_\rho T a + p_T T.$$
On the isochore, $a = 0$, so $E_V = L'(\Gamma)h + p_T T$. Substitute $L'(\Gamma)h = E_V - p_T T$. $\square$

**Special case.** For $p = (0,0)$ on an isobar: $E_V/E_P = (1+\gamma\alpha_P T)^{-1}$. This is Eq. (3) of Casalini & Roland, cond-mat/0503489, evaluated at $T_g$. So Theorem 1 is that known relation plus the exact reduced-unit corrections. **We do not claim the leading factor $(1+\gamma\alpha_P T)$ as new.**

*Verifier.* A1 checks 165 exact equalities: 5 systems × 3 relaxation laws × 4 paths × several states. The systems are IPL with $n = 6, 10, 12$ and the LJ-isomorph $h$ with $\gamma_* = 5$ and $27/5$. A2 checks the identity on an explicit isobar, with $a$ computed independently from the equation of state. A4 checks general $(p_\rho, p_T)$ and the Casalini–Roland special case.

A useful rewriting is
$$E_{\rm path} - p_T T + p_\rho T a = L'(\Gamma)\,c(T),\qquad c(T) := h(\rho(T))\big(1+\gamma a\big) = \frac{d\Gamma}{d\beta}\Big|_{\rm path}. \tag{1}$$
The factor $c$ depends only on thermodynamics: the equation of state and $h$. It contains no dynamics. (Check C0 confirms $c = d\Gamma/d\beta$ on the toy isobar.)

---

## 3. Theorem 2 — Path invariance of the asymptotic class

**Theorem 2.** Assume DS$_p$ on $\mathcal D \supseteq \{(\rho,T): \rho\in K,\ 0 < T \le T_*\}$. Here $K \subset (0,\infty)$ is a compact interval. $h$ and $\gamma$ are continuous on $K$, with $h_{\min} = \min_K h > 0$ and $\gamma_{\max} = \max_K|\gamma|$. Take a path with $\rho(T)\in K$ for $T\in(0,T_*]$. Assume $0 \le a(T) \le A$. (On an isobar this means $\alpha_P \ge 0$ and $\alpha_P T$ is bounded.) Then $\Gamma(T) \to \infty$ as $T \to 0$, and:

1. **(Boundedness is path invariant.)** $E_{\rm path}$ is bounded on $(0,T_*]$ if and only if $L'$ is bounded on $[\Gamma(T_*),\infty)$. That holds if and only if $E_V$ is bounded as $T \to 0$ on every isochore $\rho_0\in K$.
2. **(Arrhenius limit transfers.)** Suppose $L'(\Gamma)\to b\in[0,\infty)$. This is the isochoric Arrhenius plateau: $E_V \to b\,h(\rho_0)$ on each isochore. Suppose also $\rho(T)\to\rho_0$ and $a(T)\to a_0$. Then
   $$E_{\rm path}\to b\,h(\rho_0)\,(1+\gamma(\rho_0)a_0).$$
   On an isobar with bounded $\alpha_P$, $a_0 = 0$. So $E_P \to b\,h(\rho_0)$, which is the isochoric plateau value at the limiting density.
3. **(Parabolic growth transfers.)** If $L'(\Gamma)\to+\infty$, then $E_{\rm path}\to+\infty$ on every such path. The parabolic law $L = J^2(\Gamma-\Gamma_o)^2$ is one example.

*Proof.* $\Gamma = h(\rho)/T \ge h_{\min}/T \to \infty$. By (1), $E_{\rm path} = L'(\Gamma)c + p_T T - p_\rho Ta$, with
$$0 < h_{\min} \le c \le h_{\max}(1+\gamma_{\max}A).$$
The correction terms are $O(T)$.

For (1): if $|L'| \le M$, then $|E_{\rm path}| \le M h_{\max}(1+\gamma_{\max}A) + O(T_*)$. Conversely, $\Gamma(T)$ is continuous on $(0,T_*]$ and tends to $\infty$. So its range contains $[\Gamma(T_*),\infty)$. There $|L'(\Gamma)| \le (|E_{\rm path}| + |p_T|T_* + |p_\rho|T_*A)/h_{\min}$. Isochores are paths with $a = 0$, so the same argument applies to them.

(2) and (3) follow from (1): $c(T) \to h(\rho_0)(1+\gamma(\rho_0)a_0)$, and $c$ is bounded below by $h_{\min} > 0$. $\square$

**Corollary 2′ (path dependence falsifies density scaling).** Suppose an isochore in $K$ shows a bounded $E_V$, and an isobar inside $K$ shows an unbounded $E_P$, or the reverse. Then no choice of $h, L, p$ makes DS hold on $\mathcal D$. So the alternative raised in the source paper, "a dependence on thermodynamic path", can occur only where density scaling fails.

*Verifier.* C1 uses the toy isobar with $L' \to b$: $|E_P - b\,h(\rho_0)|$ shrinks as $T \to 0$. C2 uses a parabolic $L'$: $E_P$ on the same isobar grows about tenfold per decade of $1-r$. C5 checks $E_V - T/2 \le E_P - T/2 + Ta/3 = (E_V - T/2)(1+\gamma a)$ at sample states.

*Toy isobar used by the verifier.* We use an IPL system with $n = 10$ and the harmonic equation of state
$$P = \rho T(1+n/2) + (n/3)e_0\rho^{1+n/3},$$
with $e_0 = 1$, $P = 10/3$ and $\rho = r^3$. This gives $T(r) = \tfrac59(1-r^{13})/r^3$. With $u = r^{13}$:
$$\Gamma = \frac{u}{\tfrac59(1-u)},\qquad a = \frac{3(1-u)}{3+10u},\qquad c = \frac{13r^{10}}{3+10u}.$$
This equation of state is **illustrative only**. It is not a fit to any simulated model.

---

## 4. Corollary 3 — The crossover occurs at the same reduced relaxation time on every path

**Corollary 3.** Assume DS$_p$ with $L' > 0$. Let $W = [\Gamma_1,\Gamma_2]$ be a plateau window, so $(1-\delta)b \le L' \le (1+\delta)b$ on $W$. Then on every path, the states with $\Gamma\in W$ have reduced relaxation times in the same interval $[e^{L(\Gamma_1)}, e^{L(\Gamma_2)}]$, up to the constant. So the plateau covers the **same number of decades of $\tilde\tau$** on isochores and on isobars.

Compare an isochoric state $(\rho_V,T_V)$ and an isobaric state $(\rho_P,T_P)$ with the same $\Gamma$, so $T_P/T_V = h(\rho_P)/h(\rho_V)$. Their raw times differ by
$$\frac{\tau_P}{\tau_V} = \Big(\frac{\rho_V}{\rho_P}\Big)^{p_\rho}\Big(\frac{h(\rho_V)}{h(\rho_P)}\Big)^{p_T}.$$
For an IPL system with $p = (1/3,1/2)$ this is $(\rho_V/\rho_P)^{1/3+n/6}$, a factor of order one.

*Proof.* Immediate from (DS). $\square$

*Consequence.* The source paper says the isobaric crossover "may occur at temperatures that are more difficult to reach". Under DS that difficulty is not about relaxation time. The crossover needs the same simulated time, up to the factor of order one above. It may lie at a different temperature. Check C3 confirms the shared window on the toy model.

---

## 5. Proposition 4 and Lemma 5 — Quality of the isobaric plateau over a finite window

**Proposition 4.** Assume DS$_p$ and $(1-\delta)b \le L' \le (1+\delta)b$ on $W$. Then for each path state with $\Gamma\in W$:
$$(1-\delta)\,b\,c(T) + p_T T - p_\rho T a \;\le\; E_{\rm path}(T) \;\le\; (1+\delta)\,b\,c(T) + p_T T - p_\rho T a .$$
*Proof.* Use (1). $\square$

So the flatness of the isobaric plateau is the flatness of the isochoric slope, $\delta$, times the variation of the thermodynamic factor $c = d\Gamma/d\beta$ across the window. The correction terms are $O(T)$.

**Lemma 5.** Take an isobar segment $T\in[T_{lo},T_{hi}]$ with $0 \le \gamma a \le \Lambda$ and $\gamma \ge 0$.
- (a) $\displaystyle \frac{\max c}{\min c} \le \Big(\frac{T_{hi}}{T_{lo}}\Big)^{\Lambda}(1+\Lambda)$.
- (b) If $h = \rho^\gamma$ with constant $\gamma$, and $\alpha_P$ is constant on the segment, then
  $$\frac{d\ln c}{d\ln T} = -\frac{(\gamma\alpha_P T)^2}{1+\gamma\alpha_P T}.$$
  The drift is second order in $\gamma\alpha_P T$, and $c$ increases on cooling.

*Proof.* (a) $d\ln h/d\ln T = \gamma\, d\ln\rho/d\ln T = -\gamma a\in[-\Lambda,0]$. So $\ln h$ changes by at most $\Lambda\ln(T_{hi}/T_{lo})$. Also $\ln(1+\gamma a)\in[0,\ln(1+\Lambda)]$. Multiply the two bounds.
(b) $\ln c = \gamma\ln\rho + \ln(1+\gamma\alpha_P T)$ and $d\ln\rho/dT = -\alpha_P$. So
$$\frac{d\ln c}{d\ln T} = T\Big(-\gamma\alpha_P + \frac{\gamma\alpha_P}{1+\gamma\alpha_P T}\Big) = -\frac{(\gamma\alpha_P T)^2}{1+\gamma\alpha_P T}. \qquad\square$$

*Interpretation.* Under isobaric cooling, $h(\rho)$ grows and $1+\gamma\alpha_P T$ shrinks. In case (b) their first-order changes cancel exactly. An isochoric Arrhenius plateau therefore appears on the isobar as a plateau with a slow, second-order, upward drift on cooling. Fitting such data alone can misread it as "still super-Arrhenius". Corollary 6 removes this ambiguity.

*Verifier.* C4 uses rigorous interval arithmetic with rational endpoints and 400 sub-intervals. On the toy isobar, over the window $\Gamma\in[5,25]$ (with $\delta = 1/20$), $E_P\in[1.0162, 1.0335]$ and $\max E_P/\min E_P \le 1.0170$. D3 checks Lemma 5(b) exactly.

---

## 6. Proposition 5 — Isobaric versus isochoric fragility

Define the steepness index $m = d\log_{10}\tau/d(T_g/T)$ at $T_g$, so $m = E(T_g)/(T_g\ln 10)$. Theorem 1 at $T_g$ gives
$$m_P = \Big(m_V - \frac{p_T}{\ln 10}\Big)(1+\gamma a_g) + \frac{p_T - p_\rho a_g}{\ln 10},\qquad a_g = \alpha_P T_g .$$
For $p = (0,0)$ this is $m_V/m_P = E_V/E_P = (1+\gamma\alpha_P T_g)^{-1}$, which is Eqs. (3)–(4) of Casalini & Roland, cond-mat/0503489.

*Consequence.* Under DS, the larger isobaric fragility is a bounded thermodynamic factor $(1+\gamma a)$. It cannot change the asymptotic class (Theorem 2). This matches the explanation given by Simon, Barrat & Berthier (arXiv:2506.21290, PRX 16, 011035 (2026), Sec. IV.2). They write that glass fragilities are larger in isobaric conditions "because the density of the system increases as temperature decreases when pressure is imposed".

*Verifier.* D1 checks the identity exactly, with $1/\ln 10$ kept as a free rational symbol. The identity is linear in it.

---

## 7. Corollary 6 — Recovering the isochoric slope from isobaric data

**Corollary 6.** Under DS$_p$, at every isobaric state:
$$L'(\Gamma) = \frac{E_P - p_T T + p_\rho T\,\alpha_P T}{h(\rho)\,(1+\gamma\,\alpha_P T)},\qquad \Gamma = h(\rho)/T .$$
For experimental power-law scaling, $p = 0$: $L'(\Gamma) = E_P/[\rho^\gamma(1+\gamma\alpha_P T)]$.

*Protocol (fragile liquids and isobaric simulations).*
1. Measure $\tau(T)$ along an isobar. Measure $\rho(T)$ on the same isobar; this gives $\alpha_P$.
2. Get $\gamma$, or $h$, from the collapse of $\tau$ measured at several pressures.
3. Plot $L'$ against $\Gamma$. The crossover exists if and only if $L'$ saturates.

This test does not depend on the path. It also separates the dynamical question (the shape of $L$) from the thermodynamic factor $c$. Check C6 recovers $L'$ exactly for crossover, parabolic and generic laws. Mutation M13 shows that dropping $(1+\gamma a)$ breaks the recovery.

---

## 8. What this settles and what stays open

**Settled, conditional on DS on the relevant states:**
- (Isobaric half.) The low-temperature super-Arrhenius-to-Arrhenius crossover persists under isobaric cooling **if and only if** it is present on isochores (Theorem 2).
- It shows up over the same window of reduced relaxation time (Corollary 3).
- The isobaric activation energy equals the isochoric slope times the thermodynamic factor $c = d\Gamma/d\beta$. This factor has only a bounded drift, which is second order under the conditions of Lemma 5(b) (Proposition 4, Lemma 5).
- Path dependence of the crossover is possible only where DS breaks down (Corollary 2′).

**Settled unconditionally:**
- For pure IPL polydisperse or non-additive mixtures with Newtonian dynamics, DS is exact (Lemma 0). For these systems the isobaric question reduces exactly to the isochoric one.

**Open gaps, stated honestly:**
1. **DS at the deepest supercooling is not established** for the two systems of the source paper. The Guiselin et al. model is IPL-12 with a smoothing polynomial at $1.25\sigma_{ij}$, and Lemma 0 fails for it (B2). KA follows DS only approximately. If DS fails at the plateau states, the isobaric answer is not fixed by this work. Corollary 6 gives a direct test: compare $L'(\Gamma)$ recovered from isochoric and from isobaric data.
2. **Fragile molecular liquids are not decided.** Under DS the question reduces to whether $L'$ saturates. That is the isochoric fragility class. Isobaric fragility only adds the factor $(1+\gamma a)$. We do not know whether $L'$ saturates for highly fragile van der Waals liquids. Bøhling et al. (arXiv:1112.1602) report the consensus that "van der Waals liquids and most polymers conform to the scaling, whereas hydrogen-bonding liquids disobey it". So the reduction should apply to the first class and not to the second.
3. The asymptotic statements (Theorem 2) refer to the equilibrium metastable branch as $T \to 0$. The finite-window statements (Corollary 3, Proposition 4, Lemma 5) are the ones that matter for data.
4. Finite-difference estimates of $E_{\rm app}$ from noisy data are not treated here.
5. No new simulation of an isobaric deeply supercooled model was performed. Simon et al. (Sec. IV.2) say that a faithful comparison would need extended-dynamic-range studies along an isobaric path, and that "No such data set is available". This work fixes what such a data set must show if DS holds.
