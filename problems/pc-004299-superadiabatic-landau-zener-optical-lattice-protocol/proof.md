# PC-4299 (PC-004299) — Proofs and computer-assisted results

**Superadiabatic-basis readout for time-resolved Landau–Zener tunnelling of a BEC in an accelerated optical lattice**

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

Status: **Partial Result.** This is a theoretical and numerical construction with rigorous verification. It contains no experimental data. The card asks for an experiment, so the card stays open.

Every numbered statement below is one of three types.

* **[T] Theorem.** Proved here for all parameters stated.
* **[CA] Computer-assisted.** Proved for the stated parameter values by exact rational arithmetic or interval arithmetic in `verify_all.py`. The check label (for example `C4`) is given.
* **[D] Design.** Numbers chosen with floating point. The property claimed for the resulting exact rational design is then checked as [CA].

Heuristic statements and open gaps are marked as such.

*Revision 2 (reply to pc-intake:revision-1).* Theorem 4(a), the depth-only no-go at the crossing, now states its hypothesis: the reference sweep is halted at the zone edge. Without that hypothesis the claim is false. Theorem 4(c) gives depth-only readouts at the crossing with the sweep running. The reviewer pointed out this route. New checks: `E3`, `G5`, `H4`; new negative controls: `N11`, `N12`.

---

## 0. Model, units and notation

**Lattice.** The lattice potential is $V(x)=V_0\sin^2(k_Lx)$. Energies are in $E_{\rm rec}=\hbar^2k_L^2/2m$. Times are in $\hbar/E_{\rm rec}$. The force is $F_0=Fd/E_{\rm rec}$ with $d=\pi/k_L$. In the frame of the accelerated lattice, the quasimomentum is $\kappa(t)=1+F_0t/\pi$ in units of $k_L$. The zone edge $\kappa=1$ is reached at $t=0$.

**Plane-wave model.** Write the state as $\sum_j c_j|\kappa+2j\rangle$. After a global phase is removed, the Hamiltonian is

$$H(t)=\sum_j\big(4j\kappa(t)+4j^2\big)|j\rangle\langle j|-\frac{V}{4}\sum_j\big(e^{i\chi}|j+1\rangle\langle j|+{\rm h.c.}\big).\tag{0.1}$$

Here $\chi$ is the lattice phase relative to the phase at the end of the sweep. A jump of $\chi$ is a lattice translation by $\Delta x=\chi/(2k_L)$. A jump of the lattice velocity is a jump of $\kappa$. In the lab, that jump is a step of the two-beam frequency difference. Its size is $4\Delta\kappa\,E_{\rm rec}/h$.

**Two-level reduction.** The pair $j=0$ ($|\kappa\rangle$) and $j=-1$ ($|\kappa-2\rangle$) crosses at $\kappa=1$. Use the gauge basis $(|\kappa\rangle,-|\kappa-2\rangle)$. Then

$$H_2=\tfrac12\,\mathbf B\cdot\boldsymbol\sigma,\qquad \mathbf B=\big(\tfrac{V}{2}\cos\chi,\,-\tfrac V2\sin\chi,\,4(\kappa-1)\big).\tag{0.2}$$

During the reference sweep, $\chi=0$ and $V=V_0$. Then $B_z=\alpha t$ with $\alpha=4F_0/\pi$. Put $u=\sqrt\alpha\,t$ and $g=(V_0/2)/\sqrt\alpha=(V_0/4)\sqrt{\pi/F_0}$. The result is the standard LZ problem

$$i\,\partial_u\psi=\tfrac12(g\sigma_x+u\sigma_z)\psi,\qquad P_{\rm LZ}=e^{-\pi g^2/2}=e^{-\pi^2V_0^2/(32F_0)}.\tag{0.3}$$

The Bloch vector $\mathbf m=\langle\boldsymbol\sigma\rangle$ obeys $\dot{\mathbf m}=\mathbf B\times\mathbf m$. A constant $\mathbf B$ applied for time $T$ rotates the Bloch sphere about $\hat{\mathbf B}$ by $+|\mathbf B|T$ (right hand).

**Design point** used for all lab numbers: $^{87}$Rb, $\lambda_L=842$ nm, $E_{\rm rec}/h=3238.08$ Hz, $\hbar/E_{\rm rec}=49.151\,\mu$s. $V_0=1$, $F_0=\pi/36$. The lattice acceleration is 3.08 m/s². Then $g=3/2$, $\sqrt\alpha=1/3$, $t=3u$ (one unit of $u$ is 147.45 µs), $P_f=e^{-9\pi/8}=0.029179$, and $\tau_i=9\pi/16$.

---

## 1. The superadiabatic (SA) basis of the LZ problem

**Definition 1.1.** The SA Bloch series is the formal solution $\mathbf m=\sum_{k\ge0}\mathbf m_k$ of $\dot{\mathbf m}=\mathbf B\times\mathbf m$ with $|\mathbf m|=1$ and $\mathbf m_0=\hat{\mathbf B}$. The adiabatic parameter is carried by $g^{-2}$, as shown below. The order-$n$ SA Bloch vector is $\hat{\mathbf M}_n=\mathbf M_n/|\mathbf M_n|$ with $\mathbf M_n=\sum_{k\le n}\mathbf m_k$. The order-$n$ SA states $\phi_\pm^{(n)}$ have Bloch vectors $\pm\hat{\mathbf M}_n$.

For a two-level system, $\Pi=(1+\mathbf m\cdot\boldsymbol\sigma)/2$ is the formal dynamically invariant projector. It satisfies $\Pi^2=\Pi$ and $i\dot\Pi=[H,\Pi]$ order by order. $\hat{\mathbf M}_n$ gives the spectral projector of its truncation. This is the superadiabatic projection used by Nenciu and by Betz–Teufel. Berry (1990) defined his SA bases by iteration. That definition agrees with this one to order $n$. It can differ at order $n+1$. The readout protocol of §3 accepts any target Bloch vector, so it does not depend on this choice.

**Lemma 1.2 (recursion) [T].** Write $u=g\tan\theta$, $c=\cos\theta$, $s=\sin\theta$, $\hat{\mathbf B}=(c,0,s)$, and $\mathbf m_k=g^{-2k}\mathbf f_k(\theta)$. Then $\mathbf f_0=\hat{\mathbf B}$ and, for $k\ge1$,

$$\mathbf f_k=c^3\big(\mathbf f_{k-1}'\times\hat{\mathbf B}\big)+a_k\hat{\mathbf B},\qquad a_k=-\tfrac12\sum_{j=1}^{k-1}\mathbf f_j\cdot\mathbf f_{k-j},\tag{1.1}$$

with $'=d/d\theta$. The series is unique. The functions $\mathbf f_k$ do not depend on $g$.

*Proof.* At order $k$ the equation is $\dot{\mathbf m}_{k-1}=\mathbf B\times\mathbf m_k$. Use $d/du=(c^2/g)\,d/d\theta$ and $\mathbf B=(g/c)\hat{\mathbf B}$. The equation becomes $c^3\mathbf f'_{k-1}=\hat{\mathbf B}\times\mathbf f_k$. This fixes the part of $\mathbf f_k$ perpendicular to $\hat{\mathbf B}$. It requires $\hat{\mathbf B}\cdot\mathbf f'_{k-1}=0$. The normalisation $|\mathbf m|^2=1$ at order $k$ gives $2\mathbf f_0\cdot\mathbf f_k+\sum_{j=1}^{k-1}\mathbf f_j\cdot\mathbf f_{k-j}=0$, which fixes the parallel part. The solvability condition holds automatically. Differentiate the order-$k$ normalisation and insert $\mathbf f'_{j}$ from the lower orders. The terms cancel in pairs by antisymmetry of $\hat{\mathbf B}\cdot(\mathbf f_l\times\mathbf f_{k+1-l})$. What remains is $\hat{\mathbf B}\cdot\mathbf f'_k=0$. $\square$

[CA] `A1`–`A3`: the defining relation, the solvability condition and the normalisation hold as exact polynomial identities for $k\le40$. The algebra uses $s^2=1-c^2$.

**Theorem 1 (universal structure) [T].** For every $k\ge1$:

* if $k$ is odd, $\mathbf f_k=(0,\,Y_k,\,0)$ with $Y_k\in c^{2k+1}\mathbb Q[c^2]$;
* if $k$ is even, $\mathbf f_k=(X_k,\,0,\,s\,Z_k)$ with $X_k\in c^{2k+1}\mathbb Q[c^2]$ and $Z_k\in c^{2k+2}\mathbb Q[c^2]$.

*Proof.* Induction on $k$. Base cases: $\mathbf f_0=(c,0,s)$ and $\mathbf f_1=c^3\hat{\mathbf y}$.

*Step to even $k$.* Here $Y_{k-1}$ is a sum of odd powers $c^i$ with $i\ge2k-1$. So $Y'_{k-1}=s\,c^{2k-2}Q_1(c^2)$. Then $(0,Y',0)\times\hat{\mathbf B}=(Y's,\,0,\,-Y'c)$. Multiply by $c^3$ and use $s^2=1-c^2$. The $x$-part lies in $c^{2k+1}\mathbb Q[c^2]$. The $z$-part is $s\times c^{2k+2}\mathbb Q[c^2]$. In $a_k$, only pairs of equal parity contribute; mixed pairs are orthogonal. Each contributing pair lies in $c^{2k+2}\mathbb Q[c^2]$. Hence $a_k\hat{\mathbf B}$ respects the stated form.

*Step to odd $k$.* Here $X'_{k-1}=s\,c^{2k-2}\mathbb Q[c^2]$. Also $(sZ_{k-1})'\in c^{2k-1}\mathbb Q[c^2]$. Then $(X',0,W)\times\hat{\mathbf B}=(0,\,Wc-X's,\,0)$. Its $y$-part lies in $c^{2k-2}\mathbb Q[c^2]$. Multiplying by $c^3$ gives $c^{2k+1}\mathbb Q[c^2]$. In $a_k$ all pairs have mixed parity, so $a_k=0$. $\square$

**Corollary 1.3 [T].**

1. Symmetry: $\mathbf M_n(-u)={\rm diag}(1,1,-1)\,\mathbf M_n(u)$.
2. Decay: $|\mathbf m_k(u)|\le C_k\,g\,r^{-2k-1}$ with $r=\sqrt{g^2+u^2}$. $C_k$ is the sum of the absolute values of the coefficients of $\mathbf f_k$.
3. Odd orders tilt the SA vector out of the $x$–$z$ plane. Even orders rotate it inside the plane.

[CA] `A4`–`A6`: the structure holds, and the exact power windows hold: largest power $3k$ for odd $k$, $3k+1$ for even $k$, checked for $k\le40$. The upper ends of the windows are verified only for $k\le40$. They are not proved here. Closed forms:

$$\mathbf f_1=c^3\hat{\mathbf y},\quad \mathbf f_2=\big(-3c^5+\tfrac52c^7,\ 0,\ \tfrac52c^6s\big),\quad \mathbf f_3=\big(0,\ -15c^7+\tfrac{35}2c^9,\ 0\big).$$

**Observation 1.4 (late terms, Dingle law) [CA, `A7`].** At the crossing, $|\mathbf f_k(0)|=1,\tfrac12,\tfrac52,\tfrac{21}8,\tfrac{399}8,\tfrac{869}{16},\dots$. For $20\le k\le38$,

$$\frac{\mathbf f_{k+2}(0)}{\mathbf f_k(0)}=\Big(\frac4\pi\Big)^2k^2(1+e_k),\qquad 0.9\le k|e_k|\le1.1 .$$

This is the factorial-over-power growth expected from the singulant $|F|=\pi g^2/4=\tau_i$ at the crossing. Here $\tau_i={\rm Im}\int_0^{ig}\sqrt{g^2+u^2}\,du$. The least term therefore sits near $k\approx\tau_i$. We use the optimal order $n^*={\rm nint}(\tau_i)$. A time-dependent rule $n^*(u)={\rm nint}|\tau(u)-\tau_c|$ is also used in §2. Here $\tau_c=\tau(ig)=i\tau_i$ is the complex crossing time, so $|\tau(u)-\tau_c|=\sqrt{\tau(u)^2+\tau_i^2}$. The growth law is a numerical statement for $k\le40$. It is not a theorem.

**Proposition 1.5 (residual and transitionless field) [T].**

$$\dot{\mathbf M}_n-\mathbf B\times\mathbf M_n=\dot{\mathbf m}_n .\tag{1.2}$$

With $\delta\mathbf B_n=\mathbf M_n\times\dot{\mathbf m}_n/|\mathbf M_n|^2$, the field $\mathbf B+\delta\mathbf B_n$ transports $\hat{\mathbf M}_n$ exactly:

$$\frac{d\hat{\mathbf M}_n}{du}=(\mathbf B+\delta\mathbf B_n)\times\hat{\mathbf M}_n .$$

*Proof.* From Lemma 1.2, $\mathbf B\times\mathbf m_k=\dot{\mathbf m}_{k-1}$ for $k\ge1$, and $\mathbf B\times\mathbf m_0=0$. Summing over $k\le n$ gives (1.2). Next, $d\hat{\mathbf M}/du=(\dot{\mathbf M}-\hat{\mathbf M}(\hat{\mathbf M}\cdot\dot{\mathbf M}))/|\mathbf M|$. Insert (1.2) and use $(\mathbf M\times\dot{\mathbf m}_n)\times\mathbf M=|\mathbf M|^2\dot{\mathbf m}_n-\mathbf M(\mathbf M\cdot\dot{\mathbf m}_n)$. $\square$

[CA] `I1`: both identities hold exactly at six rational points for $n=1,\dots,6$. For $n=2$ and $g=3/2$, $\max_u|\delta\mathbf B|/|\mathbf B|=0.218$ (float, design information). So the transitionless reference sweep of §4 needs only a modulation of about 22 % in depth, lattice phase and detuning. This is the same type of modulation that Bason et al. (2012) demonstrated.

---

## 2. Rigorous LZ histories in the SA basis

The physical problem starts at $u\to-\infty$ in the adiabatic ground state. The transition history in order $n$ is $P_n(u)=|\langle\phi_+^{(n)}(u)|\psi(u)\rangle|^2$.

**Lemma 2.1 (Taylor step with tail bound) [T].** Let $i\psi'=(H_0+sH_1)\psi$ on $[0,h]$, and let $q_k=\psi_kh^k$ be the scaled Taylor coefficients. Then $(k+1)q_{k+1}=-i(hH_0q_k+h^2H_1q_{k-1})$. Set $e_k=\|q_k\|$ and $c=(h\|H_0\|+h^2\|H_1\|)/(N+1)<1$. Then

$$\sum_{k>N}e_k\le\frac{2c}{1-c}\max(e_N,e_{N-1}).$$

*Proof.* $e_{k+1}\le c\max(e_k,e_{k-1})$ for $k\ge N$. So the running maximum decays by the factor $c$ every two steps. Sum the two geometric series. $\square$

**Lemma 2.2 (ball transport) [T].** Let the exact propagator $U$ be unitary. If $\|\psi(t_a)-z_a\|\le\rho_a$, then $\|\psi(t_b)-z_b\|\le\rho_a+\tau+\varepsilon$. Here $z_b$ is the rounded truncated Taylor sum, $\tau$ is the tail bound and $\varepsilon$ is the rounding error.

**Lemma 2.3 (far-past bound) [T].** For a vector polynomial $\mathbf p=\sum_{i,j}\mathbf v_{ij}c^is^j$ ($j\in\{0,1\}$) put $N_{c_0}(\mathbf p)=\sum_{i,j}\|\mathbf v_{ij}\|_1c_0^{\,i}$. Fix $u_0<0$ and $n_0$. Let $c_0=g/\sqrt{g^2+u_0^2}$ and $\mu=1-\sum_{k=1}^{n_0}g^{-2k}N_{c_0}(\mathbf f_k)$. Assume $\mu>0$. Then the true LZ state at $u_0$ (adiabatic ground state at $u\to-\infty$) lies within

$$\beta=\frac{1}{2\mu}\,g^{-2n_0}\,N_{c_0}(\mathbf f'_{n_0})\,\frac\pi2c_0$$

of the ray of $\phi_-^{(n_0)}(u_0)$.

*Proof.* Compare with the transitionless (TD) dynamics of Proposition 1.5. Its solution is exactly $\phi_-^{(n_0)}(u)$ up to phase. Both solutions tend to the same ray as $u\to-\infty$, because $\hat{\mathbf M}_{n_0}-\hat{\mathbf B}=O(r^{-3})$. Duhamel's formula and unitarity give

$${\rm dist}\le\int_{-\infty}^{u_0}\frac{|\delta\mathbf B|}{2}du\le\frac{1}{2\mu}\int|\dot{\mathbf m}_{n_0}|du=\frac{g^{-2n_0}}{2\mu}\int_{-\pi/2}^{\theta_0}|\mathbf f'_{n_0}|d\theta .$$

On $\theta\in(-\pi/2,\theta_0]$ we have $0<c\le c_0$ and $|s|\le1$, so $|\mathbf f'_{n_0}|\le N_{c_0}(\mathbf f'_{n_0})$ and $|\mathbf M_{n_0}|\ge\mu$. The interval length is $\theta_0+\pi/2=\arcsin c_0\le\frac\pi2c_0$, because $\arcsin$ is convex on $[0,1]$. The code uses $\pi/2\le1571/1000$. $\square$

**Theorem 2 (histories) [CA, `B1`, `B2`, `C1`–`C6`].** Start at $u_0=-24$ with $n_0=12$ and step $1/16$, using fixed-point intervals of $2^{-128}$. For $g\in\{3/2,2\}$ the enclosure radius of $\psi(u)$ is below $10^{-20}$ for all $u\le6$. The far-past bound is $3.1\times10^{-22}$ for $g=3/2$ and $4.2\times10^{-22}$ for $g=2$. Further:

* `B2` $P_8(6)/e^{-\pi g^2/2}\in[0.9999,1.0001]$, an independent check of the LZ formula.
* `C1` Compare with Berry's universal history $P_B(u)=\tfrac14e^{-2\tau_i}[1+{\rm erf}(\tau(u)/\sqrt{2\tau_i})]^2$, where $\tau(u)=\int_0^u\sqrt{g^2+u'^2}du'$ and $\tau_i=\pi g^2/4$. On the grid $u\in[-3,6]$ with step $1/4$, the order $n^*={\rm nint}(\tau_i)$ gives the smallest sup deviation $\sup_u|\sqrt{P_n}-\sqrt{P_B}|/\sqrt{P_f}$ among $n=0,\dots,6$. For $g=3/2$, $n^*=2$ gives 0.1079; $n=1$ gives 0.207 and $n=3$ gives 0.256. For $g=2$, $n^*=3$ gives 0.0940; $n=2$ gives 0.137 and $n=4$ gives 0.159.
* `C2`, `C3` These sup deviations lie in $[0.10,0.14]$ and $[0.08,0.11]$. Float runs give about $0.18/\sqrt{\tau_i}$ for $g$ from 1.25 to 3. That is consistent with $O(\tau_i^{-1/2})$ corrections to Berry's leading-order law, but it is not proved.
* `C4` **Finite-τ_i non-universality.** At $g=3/2$, $P_2(1/2)/P_f=0.6779$ and $P_B(1/2)/P_f=0.5143$. The difference is at least $0.15\,P_f$.
* `C5` $P_2(0)/P_f\in[0.25,0.26]$. Berry's law gives exactly $1/4$.
* `C6` At $u\in\{-1,0,\tfrac12,1\}$, $|\tau(u)-\tau_c|\in(1.5,2.5)$; the values are 2.387, 1.767, 1.925, 2.387. So the time-dependent optimal-order rule also selects $n=2$ there, and `C4` does not depend on which optimal-order rule is used.

The table of $P_0/P_f$, $P_2/P_f$ and $P_B/P_f$ for $u=-2,\dots,4$ is in `verification_output.txt`, section C.

---

## 3. Readout: mapping the SA pair onto momentum peaks

**Theorem 3 (one zone-edge Bragg pulse) [T].** Let $\mathbf m=\hat{\mathbf M}_n(u_s)$ with $\mathbf m\ne\pm\hat{\mathbf z}$. Let $\Theta=\arccos m_z$ and $\varphi={\rm atan2}(m_y,m_x)$. Define the design:

* If $m_z\ge0$: $\chi=\pi/2-\varphi$, $A=\Theta$, and the readout peak is $e=|\kappa_s\rangle$.
* If $m_z<0$: $\chi=-\pi/2-\varphi$, $A=\pi-\Theta$, and the readout peak is $e=|\kappa_s-2\rangle$.

At the stop time $t_s$, do the following:

1. End the acceleration. Step the lattice velocity so that $\kappa'=1$ in the lattice frame. In the lab this is a two-beam frequency step of $|4(\kappa_s-1)|E_{\rm rec}/h$.
2. Step the lattice phase by $\chi$.
3. Hold the depth at $V_p$ for $T_p=2A/V_p$.
4. Switch the lattice off suddenly and image after time of flight.

Then, in the two-level model and for every state $\psi$, the population of peak $e$ equals $|\langle\phi_+^{(n)}(u_s)|\psi\rangle|^2$. The population of the other pair peak equals $|\langle\phi_-^{(n)}(u_s)|\psi\rangle|^2$.

*Proof.* By (0.2) at $\kappa'=1$, $U=e^{-iH_2T_p}$ is the rotation $R$ about $\mathbf n=(\cos\chi,-\sin\chi,0)$ by the angle $V_pT_p/2=A$. Take $m_z\ge0$. Then $\mathbf n=(\sin\varphi,-\cos\varphi,0)=\mathbf m\times\hat{\mathbf z}/|\mathbf m\times\hat{\mathbf z}|$, and Rodrigues' formula gives $R\mathbf m=\mathbf m\cos\Theta+(\mathbf n\times\mathbf m)\sin\Theta=\hat{\mathbf z}$. So $U\phi_+=e^{i\gamma}|\kappa_s\rangle$. Hence $|\langle\kappa_s|U\psi\rangle|=|\langle U\phi_+|U\psi\rangle|=|\langle\phi_+|\psi\rangle|$. The case $m_z<0$ is the same with target $-\hat{\mathbf z}$. $\square$

The stop is sudden, so the readout duration does not limit the time resolution in the two-level model. The relevant number is the AOM switching time, about 0.1–1 µs. That is much shorter than the 147 µs that one unit of $u$ takes.

[D+CA] `D1`: designs for 12 stop times, $u_s\in\{-2,\dots,4\}$, at $V_p=1$, with exact rational phases $e^{i\chi}=((1-t^2)+2it)/(1+t^2)$, $t\in\mathbb Q$, and rational $T_p$. The rigorous crosstalk $|\langle e|U\phi_-\rangle|$ is below $10^{-12}$. The rigorous readout of the true state equals $P_2(u_s)$ to within $10^{-9}$. Lab numbers are in README Table 1.

**Theorem 4 (depth-only readout) [T + CA `E1`–`E3`, `G5`, `H4`].** In this theorem "depth-only" means that only $V(t)\ge0$ is controlled. There is no lattice phase step ($\chi=0$) and no frequency step.

(a) *No-go at the crossing, when the reference sweep is halted at the zone edge.* Hypothesis: at $u_s=0$ the reference sweep is halted at the zone edge, so $\delta_s=0$ and $\dot\delta=0$ during the readout. Then every reachable unitary is a rotation about $\hat{\mathbf x}$, and it keeps $m_x$ fixed. A map of the SA pair onto the momentum pair needs $m_x=0$. Any such readout has crosstalk population at least $\big(1-\sqrt{1-m_x^2}\big)/2$. For $n=2$, $m_x=0.8969$ and the bound is 0.2789 (CA; check `E1` asserts at least 0.25). So, **when the reference sweep is halted at the zone edge**, depth control alone cannot do the readout at the crossing; a phase step or a further detuning control is then needed. The same argument holds for any other $n\le6$, because $m_x\ne0$ there. The bound uses the hypothesis. It is false for a running sweep; see (c).

(b) *Away from the crossing, sweep halted.* With the sweep halted at $\delta_s\ne0$, a two-segment depth-only sequence exists. First turn the lattice off for $T_1\in[0,2\pi/|\delta_s|)$; this is a $z$-rotation. Then apply depth $V_2$ for $T_2$; this is a rotation about $(V_2/2,0,\delta_s)$. A solution exists whenever $\tan\theta_2\ge\tan(\Theta'/2)$. Here $\theta_2$ is the polar angle of the second axis and $\Theta'$ is the angle from $\mathbf m$ to the chosen pole. The total time is bounded by $2\pi/|\delta_s|+2\pi/\sqrt{V_2^2/4+\delta_s^2}$, so it grows like $1/|u_s|$ near the crossing. [CA] For $u_s=-1,1,2,3$ at $V_2=2$ the crosstalk is below $10^{-10}$. The free times are 258, 159, 88 and 61 µs.

(c) *At the crossing, sweep running (depth-only readout exists).* The reviewer (pc-intake:revision-1) pointed out this route, and the designs below follow it. Keep the force on, so $B_z=u$ keeps growing after $u_s=0$. At $u_s$, switch the lattice off for $\Delta u_1$. Then set the depth to $V_2$ for $\Delta u_2$. Then switch the lattice off suddenly and image. In $u$-units the readout field is $(g(V),\,0,\,u)$ with $g(V)=3V/2$ at the design point. There is no phase step and no frequency step. [D+CA] Two exact rational designs, both with readout peak $|\kappa\rangle$:

| design | $V_2$ ($E_{\rm rec}$) | $\Delta u_1$ (dark) | $\Delta u_2$ (at $V_2$) | dark (µs) | at $V_2$ (µs) | total (µs) | $\kappa$ at switch-off |
|---|---:|---:|---:|---:|---:|---:|---:|
| R1 (reviewer's depth) | 13/5 = 2.60 | 1.2260634873 | 0.4106387175 | 180.79 | 60.55 | 241.34 | 1.1364 |
| R2 (on/off at $V_0$) | 1 | 0.6725110076 | 1.2120788161 | 99.16 | 178.72 | 277.89 | 1.1570 |

R1 reproduces the reviewer's numbers: $V\approx2.60\,E_{\rm rec}$, $\Delta u_1\approx1.226$, $\Delta u_2\approx0.41$. R2 is our addition. It only switches the sweep lattice off and back on at the sweep depth $V_0$.

* `E3` (two-level, rigorous): for R1 and R2, $|\langle\kappa|U\phi_-^{(2)}(0)\rangle|\le8.7\times10^{-15}$, so the crosstalk population is below $10^{-28}$; $|\langle\kappa|U\phi_+^{(2)}(0)\rangle|>1-10^{-12}$; and the readout of the true LZ state equals $P_2(0)$ to within $10^{-9}$. With the reviewer's rounded values $(1.226,\,0.41)$ the rigorous crosstalk population is $1.595\times10^{-6}$ ($|\eta|=1.26\times10^{-3}$). By Lemma 4.1 that is an error of about $0.0075\,P_f$ at $u_s=0$, so the durations need more than three digits. Float sensitivities are $|\partial\eta/\partial\Delta u_{1,2}|\le1.95$. A timing error of 0.1 µs then gives at most about $0.008\,P_f$ (R1) or $0.003\,P_f$ (R2).
* `G5` (10 plane waves $j=-5,\dots,4$, Duhamel bound, same sweep as Theorem 5): R2 gives $|P_{\rm meas}-P_2(0)|=0.0191\,P_f$, inside the $0.035\,P_f$ tolerance of `G3`; its side peaks hold $6.8\times10^{-3}$ of the atoms. R1 gives $0.0554\,P_f$ (rigorous lower bound $0.05\,P_f$), outside that tolerance; its side peaks hold $2.8\times10^{-2}$. The plain Bragg pulse at $u_s=0$ gives $0.0116\,P_f$. Interpretation (not proved): during the running readout $\kappa$ moves away from 1, so the symmetry of Lemma 5.1 is lost, and a deeper $V_2$ couples more strongly to higher bands. A float scan at $V_2=1,\,1.5,\,2,\,2.6$ gives $0.019,\,0.025,\,0.030,\,0.055\,P_f$.
* `H4` (quasimomentum spread, exact binomial kernels): an offset $\delta u$ shifts the whole running readout in $u$. At $u_s=0$ the bias is $0.103$ (R1) and $0.083$ (R2) $P_f$ at $\sigma_\kappa=0.0052$, and $0.409$ and $0.329\,P_f$ at $\sigma_\kappa=0.0104$. That is at least twice the plain Bragg bias ($0.036$, $0.143\,P_f$) and much larger than the composite bias ($0.006$, $0.027\,P_f$).

So depth-only readout at the crossing is possible with a running sweep. It is exact in the two-level model. In the 10-plane-wave model the on/off design R2 meets the same tolerance as the Bragg readout. It is more sensitive to quasimomentum spread than the phase-controlled readouts of §3 and §6. These remain the recommended readouts for the test at $u_s=1/2$.

*Proof of (a).* With $\chi=0$ and $\delta=0$, $\mathbf B=(V/2,0,0)$. The Lie algebra generated is one-dimensional. Under a rotation about $\hat{\mathbf x}$, the image of $-\mathbf m$ has $|z|\le\sqrt{1-m_x^2}$. The crosstalk population $(1+z)/2$ for target $+\hat{\mathbf z}$ is therefore at least $(1-\sqrt{1-m_x^2})/2$. The same bound holds for target $-\hat{\mathbf z}$. $\square$

*Why (c) escapes (a).* With the sweep running, $\mathbf B(u)=(g(V(u)),0,u)$. The dark segment is a $z$-rotation by $\int u\,du=\big((u_s+\Delta u_1)^2-u_s^2\big)/2$. This is not zero for $\Delta u_1>0$, so $\sigma_x$ and $\sigma_z$ both appear and $m_x$ is no longer conserved. The hypothesis of (a) is exactly what removes the $z$-rotation. Negative control `N11` applies the R1 schedule with the sweep halted; its crosstalk population stays above 0.25 (float value 0.279), as (a) requires. Negative control `N12` reverses the sweep direction in R2 ($B_z=-u$); its crosstalk population becomes about 0.80 (float).

---

## 4. Amplitude-level error law and calibration

**Lemma 4.1 [T].** Let $U$ be unitary, $e$ a unit vector, $\phi_\pm$ orthonormal, and $\psi=c_+\phi_++c_-\phi_-$. Put $a=\langle e|U\phi_+\rangle$ and $\eta=\langle e|U\phi_-\rangle$. Then

$$\big|\sqrt{P_{\rm meas}}-|a|\sqrt{P_{\rm SA}}\big|\le|\eta|\sqrt{1-P_{\rm SA}} .$$

*Proof.* $\langle e|U\psi\rangle=c_+a+c_-\eta$. Apply the triangle inequality. $\square$

**Consequence.** The relative population error is about $2|\eta|/\sqrt{P_{\rm SA}}$. The SA signal is small, $P_{\rm SA}\le P_f\approx0.03$. A crosstalk of $10^{-4}$ in *population* ($|\eta|=10^{-2}$) can therefore cause a 12 % error at $P=P_f$. Readout errors must be budgeted in amplitude, not in population. Every tolerance in this work follows that rule.

**Theorem 4.2 (calibration with the transitionless reference) [T].** Run the TD sweep $\mathbf B+\delta\mathbf B_n$ of Proposition 1.5 up to $t_s$, then apply the same readout. In the two-level model the state is $\phi_-^{(n)}(u_s)$ exactly, so the baseline signal is $P_{\rm base}=|\eta|^2$. For a $2\times2$ unitary, $|a|=\sqrt{1-|\eta|^2}$. Therefore

$$\sqrt{P_{\rm meas}}-\sqrt{P_{\rm base}}\ \le\ \sqrt{P_{\rm SA}}\ \le\ \frac{\sqrt{P_{\rm meas}}+\sqrt{P_{\rm base}}}{\sqrt{1-P_{\rm base}}} .$$

*Proof.* Use Lemma 4.1. For a $2\times2$ unitary the moduli of the diagonal entries are equal, and so are the moduli of the off-diagonal entries. $\square$

[CA] `I2` is a sanity check of Lemma 4.1 on exact instances. *Limitation:* in the multi-band lattice the TD sweep is not exactly transitionless. Its residual is of the same order as the multi-band corrections in §5.

---

## 5. Higher bands

**Lemma 5.1 (zone-edge symmetry) [T, `F1`].** At $\kappa'=1$ the energies $4j+4j^2$ are invariant under $j\mapsto-1-j$. The gauge $G_\chi:|j\rangle\mapsto e^{ij\chi}|j\rangle$ gives $H(\chi)=G_\chi H(0)G_\chi^\dagger$, and $H(0)$ commutes with the reflection $R:|j\rangle\mapsto|-1-j\rangle$. Hence the pair block of every zone-edge pulse is

$$P\,U\,P=G_\chi(a\mathbb 1+b\,X)G_\chi^\dagger,\qquad a=\tfrac{\lambda_++\lambda_-}2,\quad b=\tfrac{\lambda_+-\lambda_-}2,$$

where $\lambda_\pm=\langle\pm,0|e^{-iH_\pm T}|\pm,0\rangle$. Each $\lambda_\pm$ is computed on a half-chain with diagonal $(\mp V/4,8,24,48,\dots)$ and hopping $-V/4$. Consequence: the light shifts of $|\kappa\rangle$ and $|\kappa-2\rangle$ from all higher bands are equal *to all orders*. The higher bands therefore only (i) rescale the rotation angle by $\arg(\lambda_+\bar\lambda_-)$ and (ii) remove norm $1-|\lambda_\pm|^2$. They never tilt the rotation axis out of the equator. This is why the readout is resonant at the zone edge.

**Lemma 5.2 (truncation) [T].** Truncate to $j\in[J_1,J_2]$. Then $\|\psi_{\rm full}(T)-\psi_{\rm tr}(T)\|\le\frac V4\int_0^T\sqrt{|c_{J_1}|^2+|c_{J_2}|^2}\,ds$. This is Duhamel's formula with unitarity. The boundary amplitudes are bounded step by step from the Taylor coefficients.

**Lemma 5.3 (dressed input) [T].** Let the input be (pair part) $+\,w$ with $w$ outside the pair. Then its contribution to the target amplitude is at most $\max_\pm\sqrt{1-|\lambda_\pm|^2}\,\|w\|$. This holds because each parity sector is unitary.

[CA] `F2`, `F3`, for a π/2 pulse at the zone edge:

| $V_p$ | $1-\lvert\lambda_+\rvert^2$ | $1-\lvert\lambda_-\rvert^2$ | effective angle / nominal |
|---|---|---|---|
| 1 | $5.83\times10^{-4}$ | $5.52\times10^{-4}$ | 0.99815 |
| 2 | $2.34\times10^{-3}$ | $2.09\times10^{-3}$ | 0.99265 |
| 4 | $9.17\times10^{-3}$ | $6.97\times10^{-3}$ | 0.97144 |

**Theorem 5 (full plane-wave protocol) [CA, `G1`–`G5`].** Take plane waves $j=-5,\dots,4$ with the Duhamel bound. The total enclosure radius is $1.29\times10^{-7}$, almost all of it from the truncation bound (check `G1` asserts below $10^{-6}$). Use $V_0=1$, $F_0=\pi/36$, the start state the lowest Bloch state at $\kappa=0$ (eigen-residual $5\times10^{-17}$), and a sudden force onset. Then:

* the population outside the pair during the sweep is at most $1.37\times10^{-3}$ (`G2` asserts at most $2\times10^{-3}$);
* with the plain readout ($V_p=1$), the pair-normalised readout satisfies $|P_{\rm meas}-P_2|\le0.035\,P_f$ at all 12 stop times (`G3`); the computed maximum is $0.0254\,P_f$;
* with the composite readout of §6 the same bound holds (`G4`); the computed maximum is $0.0245\,P_f$;
* the side peaks ($\kappa+2$, $\kappa-4$) after readout hold at most $5.3\times10^{-3}$ (plain) and $1.3\times10^{-2}$ (composite) of the atoms. They are spatially separate in time of flight, so they are counted directly. This is the leakage calibration.
* `G5` the running-sweep depth-only readouts of Theorem 4(c) at $u_s=0$: R2 ($V_2=V_0$) deviates by $0.0191\,P_f$, inside the same $0.035\,P_f$ tolerance; R1 ($V_2=2.6$) deviates by $0.0554\,P_f$, outside it.

The residual is mostly a small positive shift of the whole history. It is consistent with a renormalised $g_{\rm eff}$. Float runs suggest it scales as $V_0^2$: about 0.5 % of $P_f$ at $V_0=0.5$, 2.5 % at $V_0=1$ and 10 % at $V_0=2$. That scaling is not proved.

---

## 6. Finite resolution: quasimomentum spread

**Lemma 6.1 (time-shift covariance) [T].** An atom with quasimomentum offset $\delta\kappa$ follows the same LZ problem with $u\mapsto u+\delta u$, where $\delta u=4\delta\kappa/\sqrt\alpha$. For the design point, $\delta u=12\,\delta\kappa$. During the zone-edge (halted-sweep) readout the atom sees the extra detuning $\delta=4\delta\kappa=\sqrt\alpha\,\delta u$. During a running-sweep readout (Theorem 4(c)) the offset shifts the whole readout in $u$: the atom sees $B_z=u+\delta u$ for the full readout.

*Proof.* $B_z=4(\kappa_s+\delta\kappa-1)+\alpha t=\sqrt\alpha(u+\delta u)$. The frequency step at $t_s$ is the same for all atoms. $\square$

The effective time resolution is $\sigma_t=(\pi/F_0)\sigma_\kappa\,\hbar/E_{\rm rec}=1769\,\mu{\rm s}\times\sigma_\kappa$. For example, $\sigma_\kappa=0.005$ gives $\sigma_t=9\,\mu$s.

**Lemma 6.2 (bias expansion) [T].** Write $\eta(\delta)=\langle e|U(\delta)|\phi_-(u_s+\delta u)\rangle$ with $\eta(0)=0$. In the two-level model $|a|^2=1-|\eta|^2$. Then

$$P_{\rm meas}-|c_+|^2=|\eta|^2(1-2|c_+|^2)+2{\rm Re}\big(a\,c_+\bar c_-\bar\eta\big).$$

For a symmetric kernel the odd orders cancel. The bias is then
$\sigma_\delta^2\big[|\eta_1|^2(1-2P)+2{\rm Re}(\partial_\delta(ac_+\bar c_-)\bar\eta_1)+2{\rm Re}(a_0c_+\bar c_-\bar\eta_2)\big]+O(\sigma^4)$, where $\eta(\delta)=\eta_1\delta+\eta_2\delta^2+\dots$ and $|a_0|=|a(0)|=1$. The phase convention of $\phi_\pm$ does not matter here, because $\eta(0)=0$.
A readout with $\eta_1=\eta'(0)=0$ removes the first two terms. Only the term proportional to $\sqrt{P}\,|\eta_2|$ remains.

**Composite readout [D].** Use two resonant pulses at $V_p=1$ with phases $\chi_A$, $\chi_B$ and durations $T_A$, $T_B$. Pulse B is the minimal rotation of the A-rotated SA vector onto the nearest pole. Choose $(\chi_A,T_A)$ by Newton's method so that $\eta'(0)=0$; that is two real equations in two unknowns. Among several starting points, keep the shortest solution. A dark period was allowed in the search, but the shortest solutions do not need one. Total durations are 92–366 µs (README Table 2).

[CA] `D2`: for every design, $|\eta'(0)|<10^{-9}$ (float), and rigorously the crosstalk is below $10^{-12}$ and the readout equals $P_2$ to within $10^{-9}$.

**Theorem 6 (finite resolution) [CA, `H1`–`H4`].** Use exact binomial kernels on the $u$-grid with step $1/16$. They give $\sigma_\kappa=0.0052$ for $B(4)$ and $\sigma_\kappa=0.0104$ for $B(16)$. Evaluate at $u_s=0,\tfrac12,1$:

* plain readout bias $\ge0.0211\,P_f$ ($\sigma_\kappa=0.0052$) and $\ge0.0834\,P_f$ ($\sigma_\kappa=0.0104$); check `H1` asserts $\ge0.015$ and $\ge0.06$;
* composite bias $\le0.0061\,P_f$ and $\le0.027\,P_f$ respectively, at least 3 times smaller at every point;
* after smoothing with $\sigma_\kappa=0.0104$, the SA history at $u_s=1/2$ still exceeds Berry's smoothed erf by at least $0.12\,P_f$. That is more than 6 times the composite bias there.
* `H4` the running-sweep depth-only readouts of Theorem 4(c) at $u_s=0$ have bias $0.083$–$0.103\,P_f$ ($\sigma_\kappa=0.0052$) and $0.329$–$0.409\,P_f$ ($\sigma_\kappa=0.0104$). That is at least twice the plain bias.

The finite-τ_i structure of the SA history is therefore resolvable at realistic momentum widths with the phase-controlled readouts.

**Depth calibration [CA, `J1`].** Apply the nominal designs ($g=3/2$) at $g_{\rm true}=g(1\pm1\%)$. The result differs from $P_2(u;g_{\rm true})/P_f(g_{\rm true})$ by at most $0.0166$ at $u_s=0,\tfrac12,1$ (check `J1` asserts at most 0.02). Calibrate $V_0$ to about 1 %, or fit $g$ from the measured plateau $P_f$.

---

## 7. Reconstruction from repeated sweeps

For each stop time $t_s$, do the following.

1. Run $N_{\rm rep}$ reference sweeps followed by the readout of Table 1 or Table 2. Record $\hat P_{\rm meas}=N_e/(N_\kappa+N_{\kappa-2})$, and record the side peaks.
2. Run $N_{\rm rep}$ TD reference sweeps (Proposition 1.5) with the same readout. Record $\hat P_{\rm base}$.
3. Report $\sqrt{P_{\rm SA}}$ in the interval of Theorem 4.2. Then compare it with $P_{n^*}(u_s)$ and with Berry's $P_B$, both smoothed with the measured quasimomentum kernel (§6).

With a per-shot noise $\sigma_1$ on $\hat P$, resolving a difference $\Delta P$ at $z$ standard deviations needs $N_{\rm rep}\ge(z\sigma_1/\Delta P)^2$. Example: $\Delta P=0.12P_f=3.5\times10^{-3}$, $z=3$, and $\sigma_1=3\times10^{-3}$ (technical noise) give $N_{\rm rep}\ge7$. Atom shot noise alone with $5\times10^4$ atoms and $P\approx0.02$ gives $\sigma_1=\sqrt{P/N}\approx6\times10^{-4}$.

---

## 8. Open gaps (honest list)

1. **No data.** The card is a construction that needs an experiment. This work gives the protocol, the calibration scheme, the error budget and rigorous predictions. It does not give the measurement.
2. **Interactions.** The mean-field nonlinearity of the BEC is not modelled. It is known to change LZ rates in lattices, and it would also change the definition of the SA basis. A dilute or expanded condensate is advised, but the needed level is not quantified.
3. **Multi-band SA basis.** The SA basis is defined for the two-plane-wave LZ model. The plane-wave protocol reproduces it to $0.025P_f$ at $V_0=1$ (proved). No SA basis is constructed for the full lattice.
4. **Composite × multi-band × momentum spread** is not computed jointly. Each pair of these effects is computed.
5. **Berry's original basis.** Berry's iterative definition can give different $O(\varepsilon^{n+1})$ finite-τ_i structure. Statement `C4` applies to the projector-series definition of §1.
6. **Not modelled:** transverse motion, depth noise, AOM switching transients, and imaging resolution. The peaks are separated by $2\hbar k_L/m=10.9$ mm/s, so they are well resolved after a few ms of time of flight.
7. **Growth law.** The late-term law (Observation 1.4) and the $\tau_i^{-1/2}$ scaling of the deviation from Berry's law are numerical. They are not proved.
8. **Running-sweep depth-only readout.** It is designed and certified only at $u_s=0$ (Theorem 4(c)). Designs at other stop times were not made. No running-sweep design with $\partial\eta/\partial\delta=0$ (the analogue of the composite readout) was made, so its quasimomentum bias (`H4`) is not reduced. The cause of its larger higher-band error (`G5`, R1) is interpreted, not proved.
