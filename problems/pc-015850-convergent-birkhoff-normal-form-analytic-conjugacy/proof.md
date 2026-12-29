# A polynomial Birkhoff normal form without analytic normalization at a Diophantine elliptic equilibrium

**PC-15850 (PC-015850) · Proposed Full Solution · Negative answer**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement

Write $I_j=(q_j^2+p_j^2)/2$ and $s=I_3$.

**Theorem.** There is a real analytic Hamiltonian germ $H$ in three degrees of freedom with positive definite quadratic part $I_1+\sqrt3 I_2+\sqrt2 I_3$ and polynomial Birkhoff normal form

$$
 B=(1+s^2) I_1+\sqrt3(1-s^2) I_2+\sqrt2 s.                     \tag{1}
$$

Its analytic first integrals at the origin are exactly the analytic functions of $H$ and $s$. In particular there is no real analytic symplectic change of variables to (1) on any neighborhood of the origin.

The frequency vector is Diophantine. For $k\in\mathbb Z^3\setminus\{0\}$ the product of the four numbers $k_1\pm\sqrt3 k_2\pm\sqrt2 k_3$ is a nonzero integer. Indeed the radicals have independent sign changes in the biquadratic field, and $1,\sqrt3,\sqrt2$ are rationally independent (also seen by squaring a putative relation). The product is
$(k_1^2+3k_2^2-2k_3^2)^2-12k_1^2k_2^2$.
Each factor has modulus at most $2|k|_1$, so

$$
 |k\cdot (1,\sqrt3,\sqrt2)|\ge \tfrac18 |k|_1^{-3}.
$$

**Idea.** Regard the third action as a complex parameter. At a sequence of nonreal values tending to zero the first two frequencies become resonant. We construct symplectic maps rational in that parameter, with a shear at each pole and its conjugate shear at the reflected pole. The residues are coupled so that each shear can be removed locally on its own. The energy loses all its poles. Individual actions retain poles in successively higher transverse degrees. To test an arbitrary analytic first integral we undo the preceding finite map and read one odd degree at the next pole.

## 2. Coordinates and resonances

Use $z_j=(q_j+i p_j)/\sqrt2$, $w_j=(q_j-i p_j)/\sqrt2$. They are independent variables in the complexification. Thus $I_j=z_jw_j$ and the symplectic form is $i\sum_j dz_j\wedge dw_j$. Put

$$
 u=(z_1,w_2),\qquad v=(w_1,z_2),\qquad x=(u,v),\qquad
 \lambda=-i s,\qquad Y=(u_1v_1,u_2v_2).
$$

The transverse form and transverse part of (1) are

$$
 \Omega_x=i(du_1\wedge dv_1-du_2\wedge dv_2),\qquad
 Q_\lambda(Y)=(1-\lambda^2)Y_1+\sqrt3(1+\lambda^2)Y_2 .
$$

Reality interchanges $u,v$ with complex conjugation and takes $\lambda$ to $-\bar\lambda$. We work with an independent parameter $\lambda$ until substituting $-i z_3w_3$. All transverse degrees below count just the four variables $x$.

For $n\ge1$ define positive integers $a_n,b_n$ and positive real $t_n$ by

$$
 a_n+\sqrt3 b_n=(2+\sqrt3)^n,\qquad
 t_n=a_n-\sqrt3 b_n=(2-\sqrt3)^n.
$$

Then $a_n^2-3b_n^2=1$, and $L_n=a_n+b_n$ is odd by reduction modulo two. The sequence $L_n$ increases strictly from $3$, while $t_n$ decreases to zero. Set $m_n=L_n-1$, $\delta_n=L_n-2$. The divisor factors as

$$
 D_n(\lambda)=a_n(1-\lambda^2)-\sqrt3 b_n(1+\lambda^2)
             =t_n-\lambda^2/t_n .                                \tag{2}
$$

For a pair $y$ put

$$
 M_n(y)=y_1^{a_n}y_2^{b_n},\qquad
 f_n(y)=(\partial_1 M_n(y),-\partial_2 M_n(y)),\qquad
 \rho_n=\frac{t_n}{2^{n+4}L_n^2}.
$$

Write $\epsilon=(1,-1)$. For any constant $c$, the shear $(u,v)\mapsto(u,v+c f_n(u))$ preserves $\Omega_x$ since $\sum_j\epsilon_j\,du_j\wedge d f_{n,j}(u)=0$ by symmetry of second derivatives. Interchanging $u,v$ gives another symplectic shear. In the first shear the energy $Q_\lambda$ changes by $cD_n(\lambda)M_n(u)$. This follows from $y_j f_{n,j}(y)=(a_n,-b_n)_j M_n(y)$.

## 3. The coupled residues

For a finite cutoff $N$ use the map $F_N(\lambda,x)=(U,V)$ given by

$$
 U=u-\sum_{j=1}^N\frac{S_j(x)}{\lambda+t_j},\qquad
 V=v+\sum_{j=1}^N\frac{R_j(x)}{\lambda-t_j}.                     \tag{3}
$$

Here $R_j,S_j$ are two-component functions, determined simultaneously at this cutoff. Require

$$
 \begin{aligned}
 R_n&=\rho_n f_n\left(u-\sum_{j=1}^N\frac{S_j}{t_n+t_j}\right)
     =\rho_n f_n(U(t_n,x)),\\
 S_n&=\rho_n f_n\left(v-\sum_{j=1}^N\frac{R_j}{t_n+t_j}\right)
     =\rho_n f_n(V(-t_n,x)).
 \end{aligned}                                                   \tag{4}
$$

Only the regular half of (3) is evaluated at each pole. We use $F_0=\mathrm{id}$.

**Uniform solvability.** On the open polydisc $|x|_\infty<1/4$ take bounded holomorphic pairs vanishing to order at least two with the sup norm, using the maximum of the two component norms. For sequences of such pairs use the Banach space norm

$$
 \|(R,S)\|_*=\sum_{j\ge1}\frac{\|R_j\|+\|S_j\|}{t_j}.
$$

Consider the operator in (4) using all input indices and setting output indices above $N$ to zero. At its fixed point this is (4) padded by zeros. Also allow $N=\infty$. In the closed ball of radius $1/4$ each argument of $f_n$ has norm at most $1/2$, since $1/(t_n+t_j)\le1/t_j$. Each argument changes by at most the norm of the change of input. On the unit polydisc $\|f_n\|_\infty\le L_n$ and its derivative has maximum absolute row sum at most $L_n^2$ by the monomial formula. The outputs vanish to order at least $m_n\ge2$. Both the operator's output norm and its Lipschitz constant on this ball are bounded by

$$
 2\sum_{n\ge1}\rho_n L_n^2/t_n=1/8.
$$

Thus the contraction principle gives a unique fixed point in the ball. The finite fixed points converge in this norm to the infinite one. Indeed the operators differ from the infinite one uniformly by at most $2\sum_{n>N}2^{-n-4}$, and the fixed point error is at most this bound divided by $1-1/8$.

Uniqueness and (4) give $S_n(u,v)=\overline{R_n(\bar v,\bar u)}$. Therefore (3) respects the stated reality involution. For finite $N$ the map fixes $x=0$ and is tangent to the identity in $x$ away from the poles.

## 4. Two cancellations for finite cutoffs

All pullbacks in this section hold $\lambda$ fixed. Near $t_n$, $U$ is regular and

$$
 V^\circ=V-\frac{\rho_n}{\lambda-t_n} f_n(U)
$$

is holomorphic across $t_n$ by (4). The difference of the two numerators at that pole vanishes identically in $x$. Thus $F_N$ there is a regular map followed by a symplectic shear. Near $-t_n$ the same conclusion follows using the regular pair

$$
 \left(U+\frac{\rho_n}{\lambda+t_n} f_n(V),V\right).
$$

First, $F_N^*\Omega_x$ has removable singularities at all finite poles by the shear identities. Its coefficients are rational in $\lambda$ and tend to those of $\Omega_x$ at infinity. Consequently $F_N^*\Omega_x=\Omega_x$.

Second, put

$$
 E_N(\lambda,x)=Q_\lambda(U_1V_1,U_2V_2).
$$

Near $t_n$ this equals $Q_\lambda(U_1V_1^\circ,U_2V_2^\circ)$ plus
$\rho_n D_n(\lambda)M_n(U)/(\lambda-t_n)$, regular by (2). Near $-t_n$ the correction to the regular expression is $-\rho_n D_n(\lambda)M_n(V)/(\lambda+t_n)$, also regular. At infinity $F_N=x+O(1/\lambda)$, so $E_N$ is a **polynomial of degree at most two in $\lambda$** with holomorphic coefficients in $x$.

On $|\lambda|=1$ all denominators have modulus at least $1-t_1>0$. The norm convergence in Section 3 gives uniform convergence of $F_N$ and hence $E_N$ there, uniformly in the transverse polydisc. By Cauchy's coefficient formula the three polynomial coefficients converge uniformly to holomorphic functions there. Denote the resulting polynomial by $E(\lambda,x)$. Define the actual Hamiltonian by

$$
 \boxed{\ H=\sqrt2\,s+E(-i s,x),\qquad s=z_3w_3.\ }               \tag{5}
$$

It is holomorphic near zero in the complexification and real on the real locus, by the involution for each cutoff. Its transverse quadratic term is $Q_\lambda(Y)$ and it has no lower transverse terms. Thus the origin is an elliptic equilibrium with the claimed quadratic part. Also $\{H,s\}=0$. No convergence of the maps on a common complex neighborhood of $\lambda=0$ was used.

For a direct formula, take (3) with the infinite fixed point at each of $\lambda=0,1,-1$, where the sums converge by the weighted norm. Write $e_\ell(x)$ for $Q_\ell(U_1 V_1,U_2 V_2)$ so obtained at $\ell$. Then

$$
 E(\lambda,x)=e_0(x)+\frac{\lambda}{2}(e_1(x)-e_{-1}(x))
                   +\lambda^2(-Y_1+\sqrt3 Y_2).
$$

Indeed the quadratic coefficient follows at infinity for every finite cutoff, and the other two follow by evaluation and passing to the limit. Formula (5) thus uses only the fixed point and three nonsingular evaluations.

## 5. Formal limit and symplectic lift

Write $O_x(d)$ for transverse order at least $d$. A fixed transverse jet of (3) stabilizes **as a rational function of $\lambda$**. In fact the degree $d$ parts of (4) depend only on input degrees below $d$, since every $f_n$ has degree $m_n\ge2$ and the arguments have no constant term. Only indices with $m_n\le d$ can contribute. Induction on $d$ proves stabilization, with possible poles only at $\pm t_j$ for these finitely many indices. Denote the resulting formal map by $F=(U,V)$. Every coefficient can be expanded at $\lambda=0$. This gives a well-defined formal power series in $(x,\lambda)$.

We will use the precise first difference

$$
 F-F_{n-1}=
 \rho_n\left(-\frac{f_n(v)}{\lambda+t_n},
               \frac{f_n(u)}{\lambda-t_n}\right)+O_x(m_n+1).     \tag{6}
$$

Indeed at degree $m_n$ the old residues are unchanged by the lower-degree dependence, and the new residue uses only linear arguments. Later residues start in higher degree.

The stabilized identities give

$$
 F^*\Omega_x=\Omega_x\quad(\lambda\text{ fixed}),\qquad
 E(\lambda,x)=Q_\lambda(J_1,J_2),\qquad J_j=U_j V_j             \tag{7}
$$

formally. For the second identity each fixed transverse coefficient of $E_N$ stabilizes by (3), and it equals the coefficient of the analytic limit by Section 4. In particular (7) does not interchange an infinite sum of pole expansions with a limit at $\lambda=0$.

**Lifting the parameter.** Regard $F(-i s,x)$ first as a formal map of $(x,s)$ to the transverse space, with $s$ independent. Its full pullback of $\Omega_x$ is

$$
 \Omega_x+ds\wedge\eta,\qquad
 \eta=\left.\sum_{j=1}^2\epsilon_j
        \big((\partial_\lambda U_j)d_x V_j
           -(\partial_\lambda V_j)d_x U_j\big)\right|_{\lambda=-i s}.
$$

This uses $i\,d\lambda=ds$. Closedness implies $d_x\eta=0$. There is a real formal primitive $A$ with $d_x A=\eta$ and $A(0,s)=0$, obtained by integrating $\eta(\tau x,s)[x]$ from $\tau=0$ to $1$ termwise. Reality follows from that of the pullback and $s$. Since the transverse linear part is independent of $s$, $A=O_x(3)$.

Now set $s=z_3 w_3$ and use the full formal map $\Phi$ with transverse components $F(-i s,x)$ and third pair

$$
 Z_3=z_3 e^{iA},\qquad W_3=w_3 e^{-iA}.
$$

Their product is $s$, and direct differentiation gives
$i\,dZ_3\wedge dW_3=i\,dz_3\wedge dw_3-ds\wedge dA$.
This cancels the extra term. Hence $\Phi$ is real formal symplectic, tangent to the identity, and $H=B\circ\Phi$ by (5) and (7).

This identifies the Birkhoff normal form. For clarity, uniqueness among action series under tangent-to-identity formal canonical maps follows degree by degree. The first nonlinear homogeneous term of a symplectic map is a Hamiltonian vector field, since contraction with the constant form is closed at that degree and has a homogeneous primitive. At the first affected Hamiltonian degree the change is a bracket with the quadratic part. On $z^\mu w^\nu$ this bracket multiplies by $\pm i(\mu-\nu)\cdot\omega$. Its image has no action monomials, so the difference of two action series at that degree must vanish. The generator is then itself an action polynomial by nonresonance. Its flow preserves both series and can be composed off to raise the map order. Iteration proves uniqueness.

## 6. The obstruction at each new pole

Let $G$ be any analytic first integral, complexified near zero. The formal series $G\circ\Phi^{-1}$ commutes with $B$. Group monomials by weight $k=\mu-\nu$ in $z^\mu w^\nu$. On weight $k$ the bracket with $B$ is multiplication by $\pm i\,k\cdot\nabla B$, a unit for $k\ne0$ because of its nonzero constant term. Therefore only weight zero occurs. Equivalently, with $P_j$ homogeneous of degree $j$ in its two displayed action arguments and with formal coefficients in $\lambda$, we have

$$
 G=\sum_{j\ge0}P_j(J_1,J_2;\lambda).                              \tag{8}
$$

In particular $z_3,w_3$ occur in $G$ only through $s$. Its **analytic** series can be regrouped as $\mathcal G(x,\lambda)$ by replacing $z_3^k w_3^k$ by $(i\lambda)^k$. This converges on a product neighborhood, since absolute convergence for $|z_3|,|w_3|<r_0$ gives convergence for $|\lambda|<r_0^2$. Each transverse coefficient is thus analytic on one common disc. No such assertion is needed for all the $P_j$.

Subtract the analytic constant-in-$x$ part $P_0(\lambda)$. First suppose in (8) that all $P_j$ with $j<r$ vanish, where $r\ge1$. Then the transverse degree $2r$ term of $\mathcal G$ is precisely $P_r(Y;\lambda)$ by tangency. Its coefficients are analytic on a disc $|\lambda|<c$ with $0<c<1$.

For each sufficiently large $n$, $t_n<c$. Make the **finite** substitution

$$
 x\longmapsto F_{n-1}^{-1}(\lambda,x)
$$

on both sides of (8), taking the inverse in transverse series. Its coefficients are rational with poles possible only at $\pm t_j$ for $j<n$, by recursive inversion with identity linear part. Consequently every fixed transverse coefficient of the substituted left side is holomorphic on
$|\lambda|<\min(c,t_{n-1})$ for $n\ge2$ (shrink $c$ beforehand to a common disc for $\mathcal G$). This disc contains $t_n$. The assertion requires no uniform radius for the inverse in $x$.

On the right side the transverse map becomes $F\circ F_{n-1}^{-1}$. By (6) it equals the identity plus the same displayed terms of degree $m_n$ in (6), followed by $O_x(m_n+1)$. Substituting a map tangent to the identity into that leading difference preserves it. The two actions therefore become

$$
 Y+\rho_n(a_n,-b_n)
   \left(\frac{M_n(u)}{\lambda-t_n}
                -\frac{M_n(v)}{\lambda+t_n}\right)+O_x(L_n+1).   \tag{9}
$$

The product of the two coordinate corrections has order $2m_n\ge L_n+1$.

Read degree $2r+\delta_n$ in (8) after this substitution. It is odd. Every uncorrected $P_j(Y;\lambda)$ has even transverse degree. Each replacement of a quadratic action by its correction raises degree by at least $\delta_n\ge1$. Thus only the first variation of $P_r$ occurs, giving exactly

$$
 \rho_n\left(\frac{M_n(u)}{\lambda-t_n}
               -\frac{M_n(v)}{\lambda+t_n}\right)
       (a_n\partial_{Y_1}-b_n\partial_{Y_2})P_r(Y;\lambda).         \tag{10}
$$

In particular no higher formal coefficient of an unknown integral can cancel this pole.

The equality initially holds in Taylor series at $\lambda=0$. Multiply by $\lambda^2-t_n^2$ and apply the identity theorem on the disc above. Evaluation at $t_n$ forces

$$
 (a_n\partial_{Y_1}-b_n\partial_{Y_2})P_r(Y;t_n)=0,              \tag{11}
$$

since $\rho_n\ne0$, $t_n\ne0$, $M_n(u)$ is a nonzero polynomial and substitution $Y_j=u_jv_j$ is injective on polynomials.

At $\lambda=t_n$, the nonzero linear form $Q_{t_n}$ annihilates $(a_n,-b_n)$ by (2). In two variables a degree $r$ homogeneous polynomial killed by differentiation along this vector is a multiple of $Q_{t_n}^r$, as is seen by using $Q_{t_n}$ as one linear coordinate. Define

$$
 g_r(\lambda)=\frac{P_r(1,0;\lambda)}{(1-\lambda^2)^r}.
$$

This is analytic on $|\lambda|<c$. The coefficients of $P_r(Y;\lambda)-g_r(\lambda)Q_\lambda(Y)^r$ vanish at all sufficiently late $t_n$. These points accumulate at zero, so

$$
 P_r(Y;\lambda)=g_r(\lambda)Q_\lambda(Y)^r.                       \tag{12}
$$

Already $r=1$ rules out analytic normalization. After removing the constant-in-$x$ part, the quadratic transverse term is proportional at $\lambda=0$ to $I_1+\sqrt3 I_2$. Restoring that part adds only a multiple of $s$ to the homogeneous quadratic term. Thus all first integrals here have quadratic parts in a space of dimension two.

A symplectic conjugacy would send zero to zero. Indeed it must preserve the nondegeneracy of the critical point, and any nonzero real critical point of an action series lies on a circle of critical points by rotational symmetry. The three coordinate actions pulled back by an analytic conjugacy would be analytic first integrals. Their quadratic parts would be the three independent quadratic forms $I_j$ precomposed with the same invertible linear map, so would remain independent. This contradicts the dimension bound.

## 7. All analytic first integrals

Equation (12) allows subtraction of the analytic integral $g_r(\lambda)E(\lambda,x)^r$ by (7). This removes exactly $P_r$ from (8). Repeating the argument for each finite $r$, including zero polynomials, yields formally

$$
 \mathcal G(x,\lambda)=\sum_{r\ge0}g_r(\lambda)E(\lambda,x)^r,
 \qquad g_0=P_0.                                                  \tag{13}
$$

One can use the same disc of radius $c<1$ throughout, since the denominator defining $g_r$ has no zeros there.

For joint convergence restrict to $u_1=v_1=h$, $u_2=v_2=0$. On this line $E=h^2 e(h,\lambda)$ with $e$ analytic and $e(0,\lambda)=1-\lambda^2$. Choose the local square root with value one at the origin. The change $(h,\lambda)\mapsto(y,\lambda)=(h\sqrt{e(h,\lambda)},\lambda)$ is analytically invertible there. The restricted $\mathcal G$ in these variables is analytic and has formal series $\sum_r g_r(\lambda)y^{2r}$. Absolute convergence on a smaller bidisc implies convergence of $\sum_r g_r(\lambda)T^r$ for $|\lambda|$ small and $|T|$ smaller than the square of the $y$ radius. Hence (13) is an identity of analytic germs. Returning to $s$ gives $G$ as an analytic function of $H-\sqrt2 s$ and $s$. For a real integral the representing series in the real arguments may be replaced by its coefficientwise real part. Conversely every analytic function of $H,s$ is a first integral since they commute. This proves the theorem.

## 8. Regularity on the real locus

There is even a $C^\infty$ symplectic normalization on a real neighborhood. This fact is independent of the analytic obstruction. In (3) set $\lambda=-i s$ with $s$ real. The absolute values of both denominators are at least $t_j$. By the argument bound in Section 3 each of $\|R_j\|,\|S_j\|$ is at most
$\rho_j L_j 2^{-m_j}$, uniformly over finite and infinite cutoffs. Thus the $k$-th real $s$ derivative of either summand is bounded by

$$
 \frac{k!\,\rho_j L_j\,2^{-m_j}}{t_j^{k+1}} .
$$

For every fixed $k$ the series of these bounds converges, since $t_j^{-1}=(2+\sqrt3)^j$ and $m_j\ge (2+\sqrt3)^j/2-1$. Cauchy estimates give the same summability for any fixed transverse derivatives on a smaller polydisc. The fixed points converge componentwise, so the finite maps converge with all these derivatives. The real limit on this parameter line is fiberwise symplectic and satisfies the energy identity by Section 4. The radial primitive and third-pair rotation in Section 5 now work with smooth functions. The full map has identity differential at zero, so the inverse function theorem gives the asserted smooth normalization.

## 9. Scope and context

The example answers the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015850/) and [Question 29 in the ICM survey](https://webusers.imj-prg.fr/~bassam.fayad/ICM_FayadKrikorian-cor.pdf) as stated. The action Hessian of (1) vanishes at the origin. Its frequency vectors nevertheless span three dimensions near zero, since the constant vector, the coefficient of $s^2$ and the coefficient of $s I_1$ in $\nabla B$ are independent. The construction leaves open the versions requiring an invertible action Hessian at zero or only two degrees of freedom. Positive definiteness makes this equilibrium Lyapunov stable by energy conservation.

[On the divergence of Birkhoff Normal Forms, Question C](https://arxiv.org/pdf/1906.01096#page=8) asks a related question with an extra nondegeneracy qualification. The [special convergence theorem for zero-frequency tori](https://arxiv.org/abs/2103.13535) has different hypotheses. [Zero KAM measure near a Diophantine torus, Sections 1.1 and 1.5](https://arxiv.org/pdf/2612.20770) discusses nonreal poles and the obstruction to collapsing angle variables at an equilibrium. Here every residue uses Cartesian monomials, the poles cancel in the energy by two coupled families of symplectic shears, and the obstruction concerns analytic first integrals. None of the results in those sources is needed as a lemma.

The accompanying exact calculations check finite instances of the identities. The contraction, stabilization, formal lifting, common disc argument and conclusions for infinitely many resonances are proved above.
