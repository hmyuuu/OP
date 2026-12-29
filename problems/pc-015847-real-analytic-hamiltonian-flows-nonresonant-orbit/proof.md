# Uniform statistical approach to an irrational elliptic equilibrium and a Lagrangian torus

**PC-15847 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

We construct a real-analytic autonomous Hamiltonian in two degrees of freedom for which a nonresonant elliptic point belongs to arbitrarily small nontrivial compact connected invariant sets. On each set every orbit spends asymptotically full time near the point, uniformly in the initial condition and the placement of the time interval. There are also common times of return arbitrarily close to the identity. Thus individual nonconstant complete trajectories accumulate at the point in both time directions and keep returning to positive distance. The Birkhoff normal form is quadratic. An analytic extension in signed actions gives the corresponding uniform time estimate and recurrent excursions at a nonresonant Lagrangian two-torus.

We prove that no other orbit in these examples gives pointwise approach locally. Section 7 also gives a nonresonant elliptic periodic orbit and an analytic symplectic map with the same statistical behavior.

## 1. Statement and strategy

Write $\Phi^t$ for the flow, $Z$ for the target and $|\cdot|$ for Lebesgue length when applied to a time set. We will use the following estimate for a compact invariant set $K$ containing $Z$. For every $\epsilon>0$,

$$
 \lim_{T\to\infty}\ \sup_{x\in K,\ a\in\mathbb R}
 \frac{1}{T}\left|\{t\in[a,a+T]:d(\Phi^t x,Z)\ge\epsilon\}\right|=0.       \tag{1}
$$

Thus the exceptional times have upper Banach density zero. Any metric inducing the topology on the compact set gives the same condition.

**Theorem.** There exists a Liouville number $\alpha\in(1,2)$ with the following two realizations, both with frequency vector $(-\alpha,1)$.

1. In canonical coordinates on $\mathbb R^4$, with $I_i=(q_i^2+p_i^2)/2$, there is a real-analytic Hamiltonian

   $$
       H=I_2-\alpha I_1+O(\|(q,p)\|^4)
   $$

   formally symplectically conjugate to its quadratic part. For $Z=\{0\}$ every neighborhood of $Z$ contains a compact connected invariant $K\supsetneq Z$ satisfying (1). There are times $T_n\to\infty$ for which $\Phi^{T_n}\to\mathrm{id}$ uniformly on each such constructed $K$.
2. On a neighborhood of the zero section $Z$ in $\mathbb T^2\times\mathbb R^2$, $\mathbb T=\mathbb R/(2\pi\mathbb Z)$, there is a real-analytic Hamiltonian

   $$
       \mathcal H(\theta,I)=I_2-\alpha I_1+O(|I|^2).
   $$

   Every neighborhood of $Z$ contains a compact invariant $K\supsetneq Z$ satisfying (1). Every $x\in K\setminus Z$ has both actions positive and $\Phi^{T_n}x\to x$.

For either target and each $x\in K\setminus Z$ we have

$$
  \liminf_{t\to+\infty}d(\Phi^t x,Z)=0,\qquad
  \limsup_{t\to+\infty}d(\Phi^t x,Z)\ge d(x,Z)>0.                            \tag{2}
$$

The same holds in negative time. In fact the **only invariant probability on $K$** is the point mass at zero or normalized Haar measure on the torus, respectively. To see this, integrate the time averages in (1) against an invariant probability. It must be supported on $Z$, where irrational translation in the second case has only Haar probability, by its Fourier coefficients. Consequently all continuous observables have uniformly converging time averages on $K$, by taking weak limits of empirical measures on long intervals. The whole target belongs to the forward and backward limit sets of each such orbit.

**Relation to the question.** [Question 19 in the original survey](https://webusers.imj-prg.fr/~bassam.fayad/ICM_FayadKrikorian-cor.pdf#page=7) asks for ordinary forward convergence. The remark after [Theorem A on analytic instability](https://webusers.imj-prg.fr/~bassam.fayad/F_unstable.pdf#page=4) singles out even accumulation by one orbit as missing from that construction. Here a continuum of starting points stays in the analytic domain for all time. For any fixed one off the target, (1) and (2) apply on the same trajectory. Forward Lyapunov instability follows by starting at its arbitrarily late near visits and following it to later returns. The [literature note](sources.md) details other comparisons.

**Method and provenance.** The analytic realization uses the change of complex structure in [*Analytic pseudo-rotations II*](https://arxiv.org/abs/2402.15303), the oscillator application in [the public proof claim for PC-4683](https://github.com/OpenRSI-Foundation/physics-commons/issues/2898), and specifically the inverse-path cutoff of [*Weak mixing on every small energy surface near a real analytic Liouville elliptic minimum*, §2](https://hexagonmath.org/pdf/2612.09036v1#page=4). We give the required two-variable argument below, using a single directional primitive along a positive resonance. We do not assume the conclusions of those constructions. The dynamical step here is to **nest whole inverse images of shrinking action boxes** while retaining one marked point at each of infinitely many scales. A narrow angular support then controls the time outside a small ball for *all* points of each box over a full period. Full-period estimates and inclusions survive separate limiting arguments. Using infinitely many scales avoids having to know the size of a final analytic chart.

## 2. A resonant contraction

Use $\iota_{X_F}\Omega=dF$ with $\Omega=\sum dq_i\wedge dp_i$. Write $q_i-ip_i=\sqrt{2I_i}\,e^{i\theta_i}$ on the real regular locus. We work modulo the two independent changes of sign of oscillator pairs, in coordinates

$$
 \phi_i=2\theta_i,\qquad (r,s)=(I_1/2,I_2/2)=J,\qquad
 \sigma=\sum d\phi_i\wedge dJ_i,\qquad L_b=2(s-br).
$$

Put $B(u)=\{0\le r\le u,\ 0\le s\le 2u\}$ in real Cartesian space, allowing all phases and including the coordinate planes. Then $\|x\|^2=4(r+s)\le12u$ on $B(u)$.

Let $b=P/Q\in(1,2)$ be rational in lowest terms and $\psi=Q\phi_1+P\phi_2$. Given $0<\lambda<1$ and an angular width $0<w<1$, choose a smooth odd periodic $f$ supported in $|\psi|<w$ modulo $2\pi$, equal to $\psi$ near zero and satisfying $f'\le1$. Multiply $\psi$ on $(-\pi,\pi)$ by a smooth even cutoff in $[0,1]$ decreasing on the positive side. Put $a=-\log\lambda$. For finitely many positive $m$ choose $0\le\chi\le1$ smooth with compact support in the open positive quadrant, identically one near all segments

$$
             (r,s)=(v,bv),\qquad \lambda m\le v\le m.
$$

Let $g$ be the time-one map of

$$
                F(\phi,J)= (a/Q)\, f(\psi) r\chi(r,s).                    \tag{3}
$$

Lift the path from the identity and extend by the identity near the coordinate planes. It commutes with both signs. The action equations are

$$
        \dot r=-a f'(\psi)r\chi,\qquad \dot s=b\dot r.                      \tag{4}
$$

They give the following properties.

* $L_b$ is preserved. At $\theta=0$, $s=br$, the angles stay zero since $f(0)=0$. With $y(m,b)$ denoting that Cartesian point at $r=m$, we have $g\,y(m,b)=y(\lambda m,b)$ for every marked $m$.
* For the inverse flow, $\dot r\le ar$, so at time one $r'\le r/\lambda$. If $x\in B(u)$ then $s'=s+b(r'-r)\le 2u+2u(1/\lambda-1)$. Thus

  $$
                       g^{-1}B(u)\subset B(u/\lambda).                    \tag{5}
  $$

* Outside $|\psi|<w$ the inverse is the identity. This is also true on the coordinate planes.

Exact preservation of $L_b$ and arbitrarily accurate real approximation to the other properties are sufficient. We next explain why that combination is available with analytic control.

## 3. Realization on a fixed complex ball

Let $D$ be the closed unit ball of the complexification of the four Cartesian variables. Work with germs on neighborhoods of $D$ at every finite step. In the complexification set $z_i=q_i-ip_i$, $\zeta_i=q_i+ip_i$, now independent. On $D^\times$ where all $z_i\zeta_i\ne0$, the initial map $U_0$ to the complex cylinder $(\mathbb C/2\pi\mathbb Z)^2\times\mathbb C^2$ is given by

$$
           J_i=z_i\zeta_i/4,\qquad e^{i\phi_i}=z_i/\zeta_i.                \tag{6}
$$

Locally $d\phi_i=(dz_i/z_i-d\zeta_i/\zeta_i)/i$. Hence $U_0^*\sigma=\Omega_0=\sum dq_i\wedge dp_i$. Conjugation of the Cartesian variables induces ordinary conjugation on the cylinder. The map is invariant under each sign change.

Maintain a smooth local diffeomorphism $U$ of underlying real manifolds from $D^\times$ into that complex cylinder. It agrees with $U_0$ near the original divisor $D\setminus D^\times$, respects conjugation and is sign-invariant. On the real regular locus it equals $U_0 h$ for a smooth global real symplectic diffeomorphism $h$ commuting with signs and identical near the planes. Write

$$
        \mathcal J=U^*i,\qquad \Omega_U=U^*\sigma.
$$

These tensors and the output actions extend smoothly across the divisor using the initial formulas. We keep $\Re\Omega_U=\Re\Omega_0$ as real two-forms on the eight-real-dimensional ball. Initially $h=\mathrm{id}$.

**Step lemma.** Given (3), any finite differentiability order and any positive tolerance, one can update $U,h$ to $U',h'=\widetilde g h$ with all these properties, such that

* $\widetilde g$ and its inverse approximate $g$ and its inverse on prescribed real compact sets to the requested accuracy, and $\widetilde g$ preserves $L_b$ exactly,
* $2(s-br)(U')=2(s-br)(U)$ on $D$,
* both tensor changes on $D$ are smaller than the tolerance in the requested norm.

Tensor norms use the original Cartesian coordinates. No bound on the new actions uniform over steps is required.

### 3.1. An entire approximation with control near small products

Write $u=rs$. Take $L$ large enough that the output actions of $U$ on $D$ have Euclidean norm below $L/4$ and the support of (3) is inside $|J|<L/4$. Choose $\delta>0$ so small that the support lies in $u>20\delta$ and away from both axes. For any fixed finite bound $M$ on $|\Im\phi|$, we will approximate the time-$t$ path of (3), $0\le t\le1$, on the whole real box $|J|\le L$ by entire symplectic automorphisms $A_t$ preserving $s-br$. Simultaneously the paths will be close to the identity on the complex set

$$
              |J|\le L,\quad |u|\le4\delta,\quad |\Im\phi|\le M.           \tag{7}
$$

Both estimates hold for inverse paths too. The Hamiltonians generating $A_t^{-1}$ can be taken close to $-F$ on the real box and small on (7), in every prescribed finite spatial norm. All accuracies are arbitrary for fixed $L,\delta,M$.

Write $F=f(\psi)A(J)$ and $k=(Q,P)$. The function

$$
                G(J)=\int_0^\infty A(J-tk)\,dt
$$

is smooth on real boxes, since locally only bounded times contribute. It satisfies $k\cdot\nabla G=A$. Both entries of $k$ are positive, so $G=0$ if either action is below the respective minimum on the support of $A$. In particular $G=0$ on $u\le 12\delta$. In fact a point with a contributing time dominates a support point in both coordinates.

We can approximate $G$ by a real polynomial $R(J)$ in arbitrarily high finite real norms on $|J|\le L+1$, with $R$ arbitrarily small in the corresponding complex norms on $|J|\le L+1,\ |u|\le5\delta$. To verify this, first approximate $G$ on the real box by a polynomial $R_0$. Such approximation with derivatives follows by cutting off on a larger box, smoothing with a Gaussian, then truncating the entire Taylor series. Take a smooth compactly supported real function $\eta$ supported in $(9\delta,\infty)$ and equal to one on $[12\delta,(L+1)^2+12\delta]$. Its convolution

$$
         E_m(v)=\sqrt{m/\pi}\int_{\mathbb R}\eta(t)e^{-m(v-t)^2}\,dt
$$

converges to $\eta$ in each real finite norm. For $|v|\le5\delta$ and $t\ge9\delta$ one has

$$
 \Re\big((v-t)^2\big)=(t-\Re v)^2-(\Im v)^2
 \ \ge\ t^2-2t\Re v+2(\Re v)^2-25\delta^2
 \ \ge\ t^2/2-25\delta^2\ \ge\ 31\delta^2/2 .
$$

Consequently all fixed derivatives are exponentially small there up to polynomial factors in $m$. Since $\eta(u)G=G$, first fixing a sufficiently accurate $R_0$, then taking $m$ large and truncating $E_m$ on a sufficiently large disk proves the assertion for $R_0(J)E_m(rs)$ with $E_m$ replaced by that truncation.

Approximate $f$ in a sufficiently high finite norm by a real zero-mean trigonometric polynomial $f_*$, using oddness and Fourier truncation. Choose a periodic primitive $C$ with $C'=f_*$. Use

$$
 F_*=\frac{C(k\cdot(\phi+\tau\nabla R(J)))-C(k\cdot\phi)}{\tau}
      =F_1+F_2 .                                                          \tag{8}
$$

First fix the trigonometric approximation, then $R$, then take $\tau\ne0$ sufficiently small. The limit as $\tau\to0$ is $f_*(\psi)\,k\cdot\nabla R$, with derivatives on the indicated compacts. Thus $F_*$ approximates $F$ on the real box and zero on the complex collar, with room in the bounds of (7) and the real box. In taking $R$ small we can absorb any finite growth of the chosen Fourier polynomial on $|\Im\phi|\le M+1$.

Each term in (8) has complete entire flow. An angle Hamiltonian translates actions, and the first term is its conjugate by the symplectic twist $(\phi,J)\mapsto(\phi+\tau\nabla R,J)$. Both terms are invariant under complex angle translations along $(-b,1)$ and their flows preserve $s-br$. Set

$$
         A_t=\big(\Phi_{F_2}^{t/N}\circ\Phi_{F_1}^{t/N}\big)^N .
$$

For clarity, the approximation statements concern the summed motion. We include the estimates since the two terms can be large separately.

The $F_*$ trajectories for times in $[-1,1]$ starting in the real box or (7) stay in the enlarged boxes by finite-time continuous dependence, using compact support of the real target and smallness on the enlarged complex collar. For fixed $F_1,F_2$, one cycle of either the word or its inverse differs from the corresponding $\pm F_*$ step by $O(N^{-2})$ in any fixed spatial derivative order on compact neighborhoods of these paths, by Taylor expansion in $t/N$. The step has first derivative of norm at most $1+c/N$ and higher derivatives $O(N^{-1})$. Iterating gives a uniform $O(N^{-1})$ error for every partial number of full cycles. Indeed for values the error obeys $e_{j+1}\le(1+c/N)e_j+c/N^2$ up to the first exit from the buffers, which this estimate excludes for large $N$. For derivatives, the chain rule gives the same inequality with additional $O(1/N)$ times the sum of lower-order errors, whose bounds follow inductively. The same recursion first bounds all derivatives of the partial maps, and half cycles move them by $O(1/N)$.

For the generator of the inverse path, use the composition rule $H_{B_t C_t}=H_{B_t}+H_{C_t}\circ B_t^{-1}$. Each inverse cycle contributes $-F_1/N$ and $-F_2/N$ evaluated after inverse prefixes. Within a cycle the two arguments differ by $O(1/N)$ with derivatives, so the grouped contribution is $-F_*/N$ evaluated along the corresponding forward $F_*$ flow, up to $O(N^{-2})$. Conservation of $F_*$ gives a sum $-F_*+O(1/N)$. This fixes the additive constants as well. All these generators are invariant under the stated complex translations. This proves the approximation assertions.

### 3.2. Gluing and the tensor bounds

On the compact subset of $D$ where $|u(U)|\ge\delta/2$, the original divisor is absent, so $U$ is smooth there and its imaginary angles have a finite bound. Use that bound with a margin for $M$ in (7). This choice precedes all approximations.

Let $G_t$ denote the holomorphic inverse-path generator just constructed. Choose a conjugation-invariant smooth real cutoff $\rho(J)$ between zero and one equal to one if $|u|\le 3\delta/2$ or $|J|\ge3L/4$, and zero if $|u|\ge2\delta$ and $|J|\le L/2$. In the complex cylinder viewed as a real manifold take the flow $W_t$ of $\rho\,\Re G_t$ for the nondegenerate real form $\Re\sigma$. Where $\rho=1$ on an open set the vector field is precisely that of the holomorphic inverse path, by taking real parts of its Hamiltonian equation. Conjugation preserves the cutoff system. Both parts of $s-br$ are first integrals since their real Hamiltonian fields generate real and imaginary angle translations parallel to $(-b,1)$ up to sign.

Use the update $V_t=A_t\circ W_t$ at complex inputs from $U$ with $|u|\ge\delta$ and at real inputs with $|u|\ge\delta,\ |J|\le7L/8$. Use the identity on the remaining inputs. The following details ensure these prescriptions define smooth germs.

* For complex inputs with $\delta\le |u|\le5\delta/2$, the cutoff vector field is arbitrarily small in all required finite norms by (7), including on a buffer. At inputs with $|u|>5\delta/2,\ |J|<L/4$ it vanishes locally. For real inputs in the specified box it is small since $\rho$ vanishes on a neighborhood of the support of $F$ and $G_t$ approximates $-F$. Hence $W_t$ exists on the needed ranges through time one and is arbitrarily close to the identity with derivatives, by differentiating the finite-time flow equation.
* Near the inner seam $|u|=\delta$ the inverse path stays where $\rho=1$, by the collar bound. The analogous statement at the real outer seam follows from the real approximation to the identity there. Hence $W_t=A_t^{-1}$ near the seams, by uniqueness. The prescriptions coincide on open overlaps. No estimate is needed at unbounded imaginary angles approaching an original divisor.
* On the real cylinder the resulting path is symplectic and approximates the path of (3). For the approximation, the derivatives of $A_t$ on the enlarged real box are bounded by the real approximation there, and $W_t$ is close to the identity. Restrict first to the positive quadrant. On the possible region of change both initial positive actions are bounded away from zero, and so are the target outputs by compactness. Thus the path stays in the positive cylinder. It consists of global diffeomorphisms there, since a proper local diffeomorphism equal to the identity off a compact set is a covering with one sheet (use a value outside the compact set and its image). Lift the isotopy starting at the identity through the sign cover. It extends by the identity near the planes. Approximation on the compact region of change persists under lifting and inversion, by smooth local inverses and the compact path. Outside it both paths are the identity. Denote the lifted time-one map by $\widetilde g$.

Set $U'=V_1 U$. It agrees with $U_0$ near the original divisor and is a local diffeomorphism on the complement. The cylinder itself allows output action zero, so an intermediate complex zero calls for no inverse polar chart. The real symplectic form $\Re\sigma$ is preserved by both factors. In the region of change, writing $B=W_1$, we have exactly

$$
          \Omega_{U'}-\Omega_U=U^*(B^*\sigma-\sigma)                     \tag{9}
$$

where $B^*$ denotes pullback. This follows because $A_1$ preserves the full complex form. The right hand side is arbitrarily small in $C^\ell$ by requesting $\ell+2$ or more derivatives on the inverse generator. Indeed only the fixed derivatives of $U$ on the compact set above and derivatives through order $\ell+1$ of the near-identity map $B$ occur. The difference is zero near the divisor. Finally

$$
    (\Re\Omega_0)(\mathcal J v,w)=-\Im\Omega_U(v,w)
$$

and $\Re\Omega_0$ is nondegenerate. This controls the change of $\mathcal J$ as well. Both factors preserve $s-br$ exactly, proving the step lemma.

## 4. Nesting the action boxes

Take $b_1=P_1/Q_1=3/2$, $h_0=\mathrm{id}$, and $U_0$ from (6). The model before step $n$ is $H_{n-1}=L_{b_n}\circ h_{n-1}$. Its extension on $D$ is $\widehat H_{n-1}=2(s-b_n r)(U_{n-1})$. At each finite stage the extension is the smooth complex-valued function holomorphic in the **current** complex structure. It agrees on real points with the real model.

Use the constants

$$
     \beta_n=2+2^{-n}\quad(n\ge0),\qquad
     w_n=2^{-n},\qquad \epsilon_n=2^{-n-5}\quad(n\ge1).
$$

The index $j$ labels scales. At step $n$ add scale $j=n$ by choosing $m_{n-1,n}>0$ so small that $h_{n-1}$ is the identity on $B(\beta_{n-1}m_{n-1,n})$ and that box is contained in $\{\|x\|<2^{-n-3}\}$. This is possible at a finite stage. For $j\le n$ let

$$
 m_{n,j}=\lambda_n m_{n-1,j},\quad u_{n,j}=\beta_n m_{n,j},\quad
 K_{n,j}=h_n^{-1}B(u_{n,j}),\qquad
 x_{n,j}=h_n^{-1}y(m_{n,j},b_{n+1}).                                    \tag{10}
$$

Use the same definitions of $u,K,x$ at the entry level $j-1$, and put $d_j=\|x_{j-1,j}\|>0$. The scalars $\lambda_n$ can be arbitrarily small. Choose $0<\lambda_n<1/4$ so that all $B(u_{n,j})$, $j\le n$, lie in the identity region of $h_{n-1}$ and in $\{\|x\|<\epsilon_n/4\}$.

Apply (3) with $b=b_n$, width $w_n$, factor $\lambda_n$ and the marks $m_{n-1,j}$, $1\le j\le n$. For the exact target we have, by (5),

$$
    g^{-1} B(u_{n,j})\subset B(\beta_n m_{n-1,j})
                         \subset \operatorname{int} B(u_{n-1,j}).        \tag{11}
$$

The last inclusion is in Cartesian space, where the only boundary conditions are the upper bounds. The strict margin in the first action is $2^{-n}m_{n-1,j}$, and in the second it is twice that. Also

$$
   h_{n-1}^{-1} g^{-1}y(m_{n,j},b_n)=x_{n-1,j}.
$$

On $B(u_{n,j})$ outside the phase interval $|\psi_n|<w_n$, $\psi_n=Q_n\phi_1+P_n\phi_2$, the map $h_{n-1}^{-1}g^{-1}$ is the identity, with the same conclusion on both planes.

Use the step lemma to choose $h_n=\widetilde g_n h_{n-1}$ and $U_n$. Require the two tensor changes to be less than $2^{-n}$ in $C^{n+2}(D)$. By compactness, the strict margins and finite number of marks, choose the real approximation so accurate that

$$
 \begin{split}
  &K_{n,j}\subset K_{n-1,j},\\
  &\|h_n^{-1} y(m_{n,j},b_n)-x_{n-1,j}\|<2^{-n-4}d_j,\\
  &\|h_n^{-1}z\|<\epsilon_n/2\quad
       (z\in B(u_{n,j}),\ |\psi_n(z)|\ge w_n\ \text{or on a plane}).
 \end{split}                                                             \tag{12}
$$

In the last line the box restriction applies in both cases. Uniform approximation on the entire box suffices even at the polar singularities.

### 4.1. Detuning and the error budgets

After this choice of maps, take

$$
    b_{n+1}=b_n+1/Q_{n+1},\qquad
    Q_{n+1}=Q_n M_n,\qquad P_{n+1}=P_n M_n+1,                             \tag{13}
$$

where $M_n$ is a positive multiple of $Q_n$ as large as needed. The fraction $P_{n+1}/Q_{n+1}$ is reduced since its numerator is coprime to both $M_n$ and $Q_n$. Require $Q_{n+1}> 8 Q_n^{n+2}$. Thus the limit $\alpha$ is in $(1,2)$ and
$0<\alpha-b_n<2/Q_{n+1}$. Rationality with denominator $D_0$ would instead imply a gap of at least $1/(D_0 Q_n)$. Since $2/Q_{n+1}<Q_n^{-n-2}$, these estimates also give the Liouville property.

Set $H_n=L_{b_{n+1}}\circ h_n$ and $\widehat H_n=2(s-b_{n+1}r)(U_n)$. Exact preservation at $b_n$ gives

$$
       \widehat H_n-\widehat H_{n-1}=-2r(U_n)/Q_{n+1}.                    \tag{14}
$$

The right hand side has a fixed smooth numerator before $M_n$ is chosen. Require its $C^{n+2}(D)$ norm after division to be less than $2^{-n}$. By continuity in $b_{n+1}$ also require the extra motion of each mark caused by replacing $b_n$ with $b_{n+1}$ in (12) to be less than $2^{-n-4}d_j$. Thus

$$
                 \|x_{n,j}-x_{n-1,j}\|<2^{-n-3}d_j .                     \tag{15}
$$

We specify one further finite list of smallness requirements in (14). After $H_i$ has been chosen, put

$$
    T_i=2\pi Q_{i+1},\qquad
    C_i=1+\sup_{\|x\|\le1}\|DX_{H_i}(x)\|,\qquad
    \gamma_i=\frac{\epsilon_i}{4 T_i e^{C_i T_i}} .
$$

At stage $n$ require for every $1\le i<n$

$$
    \sup_{\|x\|\le1}\|X_{H_n}-X_{H_{n-1}}\|
                               <2^{-(n-i)}\gamma_i.                       \tag{16}
$$

Require the same inequalities on all four real slices described in §6.3, with $C_i$ defined using the largest of the four suprema. Only previous periods enter this choice. Equation (14) ensures feasibility regardless of the sizes of the previous maps or periods. This ends the induction.

### 4.2. A nontrivial continuum at every scale

The extensions converge in $C^\infty(D)$, with restriction $H_\infty$ to the real ball. Define

$$
                    K_j=\bigcap_{n\ge j-1}K_{n,j}.
$$

Each $K_j$ is a compact connected set, being a decreasing intersection of nonempty compact connected sets. It contains zero. By (15) the marks form a Cauchy sequence, and its limit belongs to each earlier closed box image by nesting. Its distance from $x_{j-1,j}$ is at most $d_j/8$, so $K_j$ is nontrivial. Its radius about zero is at most $2^{-j-3}$. As every $h_n$ is the identity on the planes and $u_{n,j}\to0$, it meets either plane only at the origin.

For $x\in K_j$ and $n\ge j$, the complete $H_n$ trajectory from $x$ stays in $K_{n,j}$, by conjugacy to the rotation of frequencies $(-b_{n+1},1)$. In particular it stays inside the ball of radius $1/4$. By summing (16) the limit vector field differs from $X_{H_n}$ by at most $\gamma_n$ on the unit ball. Gronwall's inequality gives

$$
 \|\Phi_\infty^t x-\Phi_n^t x\|\le\gamma_n |t|e^{C_n |t|}
                         \le\epsilon_n/4\qquad (|t|\le T_n).             \tag{17}
$$

The estimate before a first exit precludes exit, so it supplies existence on the entire interval. As $T_n\to\infty$ the limit orbit is complete. For each fixed $t$ and $m\ge j-1$ the approximating images for $n\ge\max(m,j)$ lie in $K_{m,j}$, so the limit does too. This proves invariance. Periodicity of $\Phi_n$ at $T_n$ gives uniform return on $K_j$ in both directions. Also $H_\infty|_{K_j}=0$, since $|H_n|\le 8u_{n,j}$ there.

## 5. The time estimate

Fix $n\ge j$ and $x\in K_j$. In the conjugated coordinates $h_n x$ the two actions are constant for the $H_n$ model. If both are positive, the phase in (12) has constant nonzero velocity

$$
            2(P_n-Q_n b_{n+1})=-2Q_n/Q_{n+1}.
$$

During $T_n$ it makes exactly $2Q_n$ turns. For any starting phase it spends precisely a fraction $w_n/\pi$ of this time in the exceptional interval. If an action vanishes, the last bound of (12) applies all the time. Therefore (12) and (17) give

$$
 \sup_{x\in K_j}\frac{1}{T_n}
     |\{0\le t\le T_n:\|\Phi_\infty^t x\|\ge\epsilon_n\}|
                                              \le w_n/\pi .               \tag{18}
$$

The comparison only used one whole period of the model. Invariance of $K_j$ now permits restarting this estimate from the true orbit at every block boundary. For every $a\in\mathbb R$, $T>0$ and $\epsilon\ge\epsilon_n$, the fraction in (1) is bounded by

$$
                            w_n/\pi+T_n/T.                                \tag{19}
$$

First take $T\to\infty$ for fixed $n$, then $n\to\infty$. This proves (1) in the smooth coordinates.

There is a useful stronger check on what the construction cannot do. For *any* true forward orbit confined to the ball of radius $1/4$, estimate (17) holds on $[0,T_n]$ even without membership in $K_j$. Use the same integral inequality up to a possible exit of the model trajectory from the unit ball, now using confinement of the true trajectory to exclude that exit. The model is periodic at $T_n$ everywhere. Hence every such true orbit returns to its initial point along $T_n$ in the limit. A trajectory converging to zero would have a tail of this kind and must be identically zero by uniqueness.

## 6. Analytic coordinates and the two targets

### 6.1. The equilibrium

By the summable tolerances in §4 the tensors converge in $C^\infty$ on the fixed ball to $\mathcal J_\infty,\Omega_\infty$. The finite structures are integrable since they are pulled back by local diffeomorphisms, with the standard structure near the divisor. The equations $\mathcal J^2=-1$ and vanishing of the Nijenhuis tensor pass to the limit by $C^1$ convergence. The smooth [Newlander–Nirenberg theorem](https://arxiv.org/abs/0710.2310) gives complex coordinates near zero. The identity $d\widehat H_n\circ\mathcal J_n=i\,d\widehat H_n$ passes to the limit, so $\widehat H_\infty$ is holomorphic there. The limiting form is closed and of type $(2,0)$, hence holomorphic. Its real part is still $\Re\Omega_0$. At zero the structures and forms have their standard values. On real tangent vectors to the real locus the form is the usual real symplectic form by the finite-stage real symplectic identities.

Conjugation is antiholomorphic, the two signs act holomorphically, and the form is real under conjugation and invariant under the signs. These statements follow by the corresponding finite tensor equations. Choose holomorphic coordinates centered at zero with differential the identity. Average them with their complex conjugates composed with the involution, then average over the sign group by $|G|^{-1}\sum_{\nu\in G}\nu^{-1}f(\nu x)$. The differential remains the identity. Thus conjugation and the signs are standard in the new chart. Straighten the holomorphic form there by the equivariant Darboux argument. Specifically the difference from the constant form has a primitive obtained by radial homotopy, vanishing to second order. Along the straight-line path from the constant to the given form, contract the time-dependent vector field with the form to give the negative of this primitive. Nondegeneracy holds in a common small neighborhood since the values agree at zero. Its time-one map pulls the given form to the constant one by differentiation, is tangent to the identity and respects all symmetries. This yields a chart $\Xi$ from the original ball near zero to standard complex symplectic space with $\Xi^*\Omega_0=\Omega_\infty$.

The real restriction of $\Xi$ is smooth and symplectic. The function $H=\widehat H_\infty\circ\Xi^{-1}$ in the new chart is holomorphic and real on the real locus. Here $L_b=I_2-bI_1$ in Cartesian notation. On the old real locus each $H_n$ is exactly $L_{b_{n+1}}$ near zero, with no need for a common radius. Thus the jet of $H_\infty$ at zero is precisely $I_2-\alpha I_1$ to every order. The Taylor series of the smooth symplectic change gives the claimed formal conjugacy. Since $H$ is even in each oscillator pair, its cubic terms vanish. Irrationality of $\alpha$ gives nonresonance and the quadratic part gives ellipticity.

For all sufficiently large $j$, the whole of $K_j$ lies in the chart. Its image has the required properties by compactness and conjugacy, including uniform return and (1). The local obstruction in §5 transfers as well.

### 6.2. The torus

In the new Cartesian chart make the ordinary polar substitution

$$
      q_i=\sqrt{2I_i}\cos\theta_i,\qquad
      p_i=-\sqrt{2I_i}\sin\theta_i .                                      \tag{20}
$$

In the Taylor expansion of $H$, every monomial has even total degree in each pair separately. Thus the substituted series involves only nonnegative integral powers of each $I_i$. It converges normally for all sufficiently small complex actions and a fixed strip of angles, by bounding both trigonometric factors on the strip and using absolute convergence on a smaller Cartesian polydisk. It defines a real-analytic $\mathcal H$ for signed real actions with the expansion in the theorem. For $\sum d\theta_i\wedge dI_i$ the zero section is Lagrangian and the motion on it is exactly the claimed translation.

The map $\Xi$ respects each coordinate plane because it respects the sign fixing that plane. Thus every nonzero point of $\Xi K_j$ has positive actions. Take its full inverse image under (20) in the nonnegative action region, including the entire torus over zero. This is compact and invariant, by symplecticity off the planes, uniqueness and the explicit motion on the zero section. Its size transverse to the torus tends to zero with $j$. Since $I_1+I_2=\|x\|^2/2$ for Cartesian $x$, (1) transfers uniformly. At each point off the torus, inverse polar coordinates are continuous as torus-valued angles and actions, so both forward and backward returns transfer. This proves the stated torus result.

### 6.3. Why signed actions do not hide a pointwise example here

We include the following detail to cover the entire signed neighborhood. For $\nu=(\nu_1,\nu_2)\in\{1,-1\}^2$ take the real slice fixed by $x\mapsto\nu\bar x$ in the old complex ball. Write its pairs as $(q_i,p_i)=c_i(Q_i',P_i')$ with real primed variables, $c_i=1$ if $\nu_i=1$ and $c_i=\sqrt{-1}$ otherwise. The form $\Re\Omega_0$ restricts to $\sum\nu_i\,dQ_i'\wedge dP_i'$. On this slice (6) gives real angles and signed $J_i=\nu_i((Q_i')^2+(P_i')^2)/4$. The pullback formula for $\sigma$ still holds.

The real cylinder paths in §3.2 are defined on the whole signed real cylinder. They are the identity near the axes and outside a compact set, and preserve each open quadrant by the same proper local diffeomorphism argument, or by continuity of the isotopy of diffeomorphisms fixing the axes. They lift from the identity on each slice just as on the positive one. Consequently the restrictions of $\widehat H_n$ to each slice on the unit ball are restrictions of global smooth models conjugate to the signed quadratic oscillator of period $T_n$. With the signed form the two signs in each Hamilton equation cancel. The claim follows inductively from $U'=V_1U$ and the real cylinder formulas. The simultaneous estimates imposed in (16) therefore compare the signed models to their limits on each unit ball. Hence the last argument of §5 applies on each slice.

The chart $\Xi$ maps these slices to the corresponding standard slices since it respects signs and conjugation. The form $\Omega_\infty$ is real on their real tangent vectors by the same symmetries, so its restriction equals that of $\Re\Omega_0$. The chart is symplectic there. Now (20) with an imaginary square root for each negative action parametrizes the appropriate slice and pulls its signed form back to the canonical one where the actions are nonzero. Each equation for $\dot I_i$ is divisible by $I_i$ in the analytic series, since terms of degree zero in $I_i$ are independent of $\theta_i$. Thus signs persist and each zero action stays zero. With an action identically zero, the remaining pair evolves by the restriction obtained by setting the missing Cartesian pair to zero, an invariant plane by sign symmetry. Its polar projection therefore still solves the slice equations. Any orbit approaching the zero section would project on a tail to a slice orbit tending to zero, which forces that projection to be identically zero. Both actions would vanish.

This proves (2) and the claimed limitation. Whether another analytic Hamiltonian admits ordinary convergence to either target remains unresolved by this construction.

## 7. A periodic orbit and a return map

For the related formulation involving a periodic orbit, adjoin a canonical pair $(\vartheta,A)\in\mathbb T\times\mathbb R$ and use

$$
                   H_{\rm per}=\kappa A+H(q,p).
$$

Choose $\kappa>0$ outside the rational span of $1,\alpha$ with $\operatorname{dist}(\kappa Q_{n+1},\mathbb Z)\to0$. Indeed all numbers

$$
        1+\sum_{i\ge2} e_i/Q_i,\qquad e_i\in\{0,1\},
$$

have the latter property by divisibility in (13) and the tail bound $2Q_{n+1}/Q_{n+2}$. The first differing digit dominates the remaining tail, so these numbers form an uncountable set.

The orbit $A=0,\ (q,p)=0$ has period $\tau=2\pi/\kappa$. On the energy surface through it the section $\vartheta=0$ has standard transverse form and return map $\Phi_H^\tau$. The two rotation numbers $-\alpha/\kappa,1/\kappa$ together with $1$ are rationally independent. This is a nonresonant elliptic periodic orbit. Taking the product of an equilibrium continuum with the clock circle at $A=0$ gives (1), on the same energy, with uniform returns along $T_n$. No orbit starting off the periodic orbit can approach it, by constancy of $A$ and §5.

The analytic symplectic return map itself has the discrete version of (1) on each such transverse continuum. For fixed $\epsilon>0$, compactness and continuity give $0<\eta<\tau$ such that a sample at distance at least $\epsilon$ from zero stays at distance at least $\epsilon/2$ over the next $\eta$ units of flow time. These intervals are disjoint for different samples. The fraction of exceptional samples in any $N$ consecutive iterates is therefore bounded by $\tau/\eta$ times the exceptional time fraction at threshold $\epsilon/2$ in the corresponding interval of length $N\tau$. Rounding $\kappa Q_{n+1}$ to the nearest integer gives iterates returning uniformly to the identity since the time rounding errors tend to zero. This also illustrates the distinction between statistical approach here and ordinary convergence in [the Gevrey map example](https://arxiv.org/pdf/1712.03001).
