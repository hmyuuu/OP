# A simultaneous kinetic and zero-length limit for BLTP point charges

**PC-8110 (PC-008110) · Proposed Full Solution**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement

Use Gaussian units with $c=1$ on $\mathbb R^{1+3}$, write
$\Box=\partial_t^2-\Delta$, and take a finite number of species. Fix

* $m_a>0,\ e_a\ne0,\ \theta_a>0,\ \sum_a\theta_a=1$, with either sign of charge allowed,
* probability densities $f_{a0}\ge0$ in $C_c^\infty(\mathbb R^6)$,
* a free Maxwell solution $R$ with smooth compactly supported divergence-free electric and magnetic data.

Write $v_a(p)=p/\sqrt{m_a^2+|p|^2}$. The electromagnetic field acting on matter is denoted by $F=(E,B)$, and $G=(D,H)$ is the auxiliary field. For a four-potential $A=(\phi,\mathbf A)$ put

$$
 {\mathcal F}(A)=(-\nabla\phi-\partial_t\mathbf A,\nabla\times\mathbf A),
 \qquad L_v(F)=E+v\times B .
$$

For $J=(\rho,j)$, "Maxwell with $J$" means

$$
 \nabla\cdot D=4\pi\rho,\quad \partial_tD=\nabla\times H-4\pi j,\quad
 \nabla\cdot H=0,\quad \partial_tH=-\nabla\times D .
$$

Below $G$ solves these equations, $F$ satisfies Faraday's law and zero magnetic divergence, and $G=(1+\kappa^{-2}\Box)F$. The Bopp length is $1/\kappa$, in fixed units.

**Data and normalization.** Use $N_a=\theta_aN+O(1)$ particles of species $a$, totaling $N$. Draw their phase points independently with the indicated species densities. The physical charges are $e_a/\sqrt N$, the bare masses are $m_a$, and every microscopic field and potential below is divided by $\sqrt N$. Thus

$$
 J_N=\frac1N\sum_i e_{a_i}(1,V_i)\delta_{X_i},\quad V_i=v_{a_i}(P_i).
$$

Use inertial auxiliary paths for $t\le0$, determined by the initial positions and velocities. Take the fields of these paths plus $R$ in the scaled variables. More explicitly, for $y=x-X_i(0)-ut,\ u=V_i(0)$, put

$$
 \gamma=(1-|u|^2)^{-1/2},\qquad b=\sqrt{(u\cdot y)^2+(1-|u|^2)|y|^2},\qquad
 U_*=(1,u)/b,\quad W_*=(1,u)e^{-\kappa\gamma b}/b. \tag{1}
$$

Use (1) and its time derivative at zero for each source, with weights $e_{a_i}/N$. Evolve $U,W$ by

$$
 \Box U=4\pi J,\qquad (\Box+\kappa^2)W=4\pi J,\qquad
 G=R+{\mathcal F}(U),\quad F=G-{\mathcal F}(W). \tag{2}
$$

This specifies in particular the BLTP Cauchy data $B,D,E,\partial_t E$. The past only prepares the data. No equations of particle motion are imposed at negative times. The physical free field is $\sqrt N R$.

For the continuum replace the discrete weights in the data by $e_a\theta_a f_{a0}\,dx\,dp$ and use

$$
 J[f]=\sum_a e_a\theta_a\int (1,v_a)f_a\,dp,\qquad
 \partial_tf_a+v_a\cdot\nabla_x f_a+e_a L_{v_a}(F)\cdot\nabla_p f_a=0. \tag{3}
$$

Denote (2)–(3) by $(f^\kappa,G^\kappa,F^\kappa,W^\kappa)$. Omit $W$ and take $F=G$ to get the target relativistic Vlasov–Maxwell solution $(f^\infty,G^\infty)$. Its initial Maxwell field is independent of $\kappa$. The microscopic law is distributional local conservation of total four-momentum with BLTP stress, specified in §3. The solution class has separated paths with locally Lipschitz velocities, the stated momentum-velocity relation, and distributional fields from the given Cauchy data. Write $W_1$ for the infimum of the expected distance over couplings, using Euclidean distance on phase space. We identify probability densities with their measures.

**Theorem.** There is $T>0$, depending only on the fixed data, with the following properties.

**1. Continuum limit.** The continuum solutions are classical on $[0,T]$, uniformly for $\kappa\ge1$, and

$$
 \sup_{t\le T}\bigg(\sum_a\|f_a^\kappa-f_a^\infty\|_{H^6}
 +\|G^\kappa-G^\infty\|_{H^6}+\|F^\kappa-G^\infty\|_{H^6}\bigg)
 \le C\kappa^{-2}. \tag{4}
$$

**2. Particle limit.** Fix any deterministic sequence $\kappa=\kappa_N\ge1$ with $\kappa_N^6=o(\log N)$. For all sufficiently large $N$ there is a success event of probability at least $1-CN^{-3/2}$. On this event the joint point evolution exists uniquely in the prepared class on $[0,T]$, with interparticle distances greater than $N^{-2}$. Write $Z_i=(X_i,P_i)$ for the microscopic phase trajectory and $\bar Z_i=(\bar X_i,\bar P_i)$ for the continuum BLTP characteristic from the same initial point. Then

$$
 \max_i\|Z_i-\bar Z_i\|_{C^1[0,T]}
 +\sup_{t\le T,\ x\in K}|F_N-F^\kappa|(t,x)
 \le C_K N^{-9/20+o(1)} \tag{5}
$$

for a fixed ball $K$ containing the particles and all future light balls of their starting points up to $T$. Values on the lines in (5) use the momentum-balance prescription. For every species,

$$
 \sup_{t\le T} W_1\left(\frac1{N_a}\sum_{i:a_i=a}\delta_{Z_i(t)},f_a^\kappa(t)\right)
 \le C N^{-1/10}. \tag{6}
$$

**3. Joint limit.** Suppose the sequence in part 2 also satisfies $\kappa_N\to\infty$, e.g. $\kappa_N=(\log N)^{1/8}$ for $N\ge3$. The empirical distributions converge to (3) with the Maxwell field, uniformly in time in $W_1$, with error $O(N^{-1/10}+\kappa_N^{-2})$. The fields $F_N$ converge to $G^\infty$ uniformly in space and time and in $L^\infty_t L^2_x$. Their first spacetime derivatives converge in $L^\infty_t L^q_{\mathrm{loc}}$ for $1\le q<3$. The fields $G_N$ converge to the same Maxwell field uniformly in time in $L^q_{\mathrm{loc}}$ for $1\le q<3/2$. The field stress per particle converges in $L^\infty_t L^1_{\mathrm{loc}}$ to Maxwell stress-energy. For fixed $\kappa$ the corresponding field and stress statements hold with the continuum BLTP targets.

The failure probabilities are summable, so these assertions hold eventually almost surely for the prescribed sequence under any coupling across sizes. Only independence within each size is used. This also provides deterministic admissible sequences. The result is local in time and does not concern fixed physical charges or arbitrary independent massive radiation. It allows overlapping species with full six-dimensional densities. For example, a single positive species with radial spatial density positive in a ball, an isotropic momentum bump and $R=0$ has a radial initial Maxwell electric field with positive flux through spheres within the ball, by Gauss's law. The limiting force acts on a positive fraction of the distribution.

**Main difficulty.** A bounded point field still has a directional jump. Moving a unit source by a small amount can change its field by order one at sufficiently close points. A comparison up to the first collision would leave the time interval uncontrolled. We stop instead on an integrated inverse-distance bound and a much smaller distance threshold. Before stopping, varying one initial phase point admits a quantitative inverse estimate on relative final phase space. This lets us estimate slow encounters without assuming that the interacting particles are independent. For fast encounters the dependence on the minimum separation is only logarithmic within each short time window. All resulting stability factors fit within $\exp(C\kappa^6)$ up to fixed powers, which is why both limits can be taken together.

## 2. Retarded kernels including the diagonal

Write $X$ for one path of unit charge, $V=\dot X$, with inertial past and Lipschitz velocity on the finite interval. Work with a speed bound $\beta<1$. Formula (1) follows by Fourier transformation of a translating source, with denominators $|\xi|^2-(u\cdot\xi)^2$ and $\kappa^2+|\xi|^2-(u\cdot\xi)^2$. Inverting uses the Coulomb and Yukawa kernels after stretching the coordinate parallel to $u$ by $\gamma$, giving distance $\gamma b$ and Jacobian $\gamma$. For each potential, the Lorenz constraint $\partial_t\phi+\nabla\cdot\mathbf A$ solves a homogeneous wave or massive wave equation by current conservation. Its initial value and first derivative vanish because the data and the current at zero match inertial motion. Moreover $\Box(U-W)=\kappa^2 W$ and $\Box R=0$, giving the BLTP law. Uniqueness for the chosen linear data follows from the wave and massive wave Cauchy problems. Equivalently, in the homogeneous difference of two BLTP fields with zero $B,D,E,\dot E$ data, $\dot B=-\nabla\times E$ and $\ddot B=-\nabla\times\dot E$ give zero initial $H$. Maxwell uniqueness gives zero $G$, then massive wave uniqueness gives zero $F$.

For $x\ne X(t)$ define $s=s(t,x)$ by $t-s=|x-X(s)|$. The left side minus the right side decreases at rate at least $1-\beta$. With $r=|x-X(t)|,\ l=t-s,\ n=(x-X(s))/l$,

$$
  r/(1+\beta)\le l\le r/(1-\beta),\qquad U=(1,V(s))/(l(1-n\cdot V(s))). \tag{7}
$$

The potential formula in (7) follows by subtracting the straight source in the wave equation from time zero. For a positive root the wave delta integral contributes the reciprocal Jacobian $1/(1-n\cdot V(s))$, and the straight term cancels its own wave integral. For a negative root the source difference contributes zero and (1) equals (7). The expressions agree at the joining cone. At $x=X(t)$ set $s=t$. For $A=U-W$ the scalar integration kernel, after cancellation of the wave front, is

$$
 h(y)=\kappa J_1(\kappa\sqrt y)/\sqrt y,\quad h(0)=\kappa^2/2,\quad
 2h'(y)=-\kappa^2 J_2(\kappa\sqrt y)/y .
$$

Here and below formulas at zero use continuous limits. The retarded Green functions and the Bessel identity are standard, see [arXiv:1902.06386, (8)–(12)](https://arxiv.org/pdf/1902.06386). In our convention the wave kernel for $4\pi J$ is $\delta(t-|x|)/|x|$, and the massive one subtracts ${\mathbf{1}}_{t>|x|}h(t^2-|x|^2)$. Only their **finite-time** difference is needed.

For an integration time $\sigma$, let $d=x-X(\sigma)$, $\lambda=t-\sigma,\ y=\lambda^2-|d|^2,\ w=V(\sigma)$. Define

$$
 I_X=\int_0^{s_+}h(y)(1,w)\,d\sigma,\qquad
 Q_X=\int_0^{s_+}2h'(y)(d-\lambda w,w\times d)\,d\sigma,\qquad
 s_+=\max(s,0).
$$

A star on a path quantity denotes the straight continuation for all times. Subtracting the straight source starting at time zero gives exactly

$$
 A=U_*-W_*+I_X-I_* .
$$

This follows by Duhamel with zero difference data. The two upper endpoints become positive on the same region $t>|x-X(0)|$. Differentiating there gives the respective boundary fields

$$
 C_X=\frac{\kappa^2}{2}\left(\frac{n-w_s}{1-n\cdot w_s},
 \frac{w_s\times n}{1-n\cdot w_s}\right),\qquad w_s=V(s).
$$

Outside, $C_X=C_*$, and the jump in the derivative of the two integrals cancels on the initial light cone. Consequently the one-source field is

$$
 K_X=C_X+S_X,\qquad
 S_X=({\mathcal F}(U_*-W_*)-C_*)+Q_X-Q_* . \tag{8}
$$

The parenthesis has electric component (using $y_0=x-X(0)-ut$ and $b$ of (1))

$$
 \frac{\kappa^2 y_0}{b}\int_0^1 z\left(e^{-\kappa\gamma bz}-1\right)\,dz, \tag{9}
$$

and magnetic component $u$ crossed into this. Indeed $l(1-n\cdot u)=b$ for the straight path and $1-(1+z)e^{-z}=z^2\int_0^1 a e^{-za}\,da$. Extend (9) by zero. Thus even at a point on the straight continuation the subtraction is unambiguous. Define $K_X(t,X(t))=S_X(t,X(t))$ for now. Section 3 proves this prescription.

**Bounds.** All following kernel constants on fixed spacetime balls may depend on $\beta$, the balls and a bound for initial positions. For $y\ge0$,

$$
 |h^{(j)}(y)|\le C_j\kappa^{2+2j}\quad(0\le j\le3).
$$

This follows by Bessel differentiation and boundedness of $J_\nu(z)/z^\nu$ for $\nu=1,2,3,4$. Alternatively use its integral against $(1-s^2)^{\nu-1/2}$ on $[-1,1]$. Hence

$$
 |K_X|\le C\kappa^4,\quad |A|\le C\kappa^2 .
$$

Compare two paths up to time $t$ with
$d_t=\sup_{[0,t]}(|X-X'|+|V-V'|)$, and observers $x,x'$ with $\epsilon=d_t+|x-x'|$. Then

$$
 |S_X(t,x)-S_{X'}(t,x')|\le C\kappa^6\epsilon,\qquad
 |A(t,x)-A'(t,x')|\le C\kappa^4\epsilon . \tag{10}
$$

Indeed all negative retarded times in a fixed ball are bounded by (7), and past paths differ by at most a constant times $d_t$ there. Root stability gives $|s-s'|\le C\epsilon$. On the common integration interval compare the integrands by the derivative bounds, and on the excess interval use its length. In (9), $b\asymp |y_0|$ and $b$ is Lipschitz in the inputs on compact sets. Differences of $y_0/b$ are bounded by $C\epsilon/|y_0|$ for $y_0\ne0$, while the integral is $O(\kappa |y_0|)$. The straight potential difference uses $(1-e^{-\kappa\gamma b})/b=\kappa\gamma\int_0^1 e^{-\kappa\gamma bz}dz$. These proofs also allow changes of observation time along a single path, adding $|t-t'|$ to $\epsilon$.

If the velocity of the first path is Lipschitz with constant $M$, then for $r>0$

$$
 |K_X(t,x)-K_{X'}(t,x')|
 \le C\left(\kappa^6+\kappa^2 M+\frac{\kappa^2}{r}\right)\epsilon. \tag{11}
$$

Use $|n-n'|\le C\epsilon/r$ and compare the velocities first on the first path at the two retarded times, then at the same time. If $x'$ is on the second line, $r\le\epsilon$ absorbs the missing cone term. For two diagonal evaluations use only (10). The time variant of (11) for a single path follows identically. No derivative of the second path's acceleration occurs.

## 3. Momentum balance and continuation

Here is a derivation valid even when acceleration jumps at zero. For any pair $Y=(E',B')$ the symmetric Maxwell stress-energy $M(Y)$ has blocks $00,0i,ij$ in the following order, with a common factor $1/(4\pi)$ suppressed.

$$
 u_Y=(|E'|^2+|B'|^2)/2,\quad E'\times B',\quad
 u_Y I-E'\otimes E'-B'\otimes B' .
$$

With the same factor suppressed, write $P(W)$, $W=(\psi,\mathbf w)$, for the blocks

$$
 (\psi^2+|\mathbf w|^2)/2,\qquad \psi\mathbf w,\qquad
 \mathbf w\otimes\mathbf w+(\psi^2-|\mathbf w|^2)I/2 .
$$

The BLTP stress-energy in scaled variables is

$$
 {\mathcal T}=M(G)-M(G-F)-\kappa^2P(W)
         =2M(G,F)-M(F)-\kappa^2P(W), \tag{12}
$$

where $M(\cdot,\cdot)$ is symmetric polarization. **Only the second expression is used for singular fields.** This is the Maxwell minus Proca representation of BLTP stress. In particular

$$
 \kappa^2 W=(\nabla\cdot E,\nabla\times B-\partial_t E)
$$

by (2), so (12) is intrinsic. For example its momentum density times $4\pi$ is $D\times B+E\times H-E\times B-\kappa^{-2}(\nabla\cdot E)(\nabla\times B-\partial_t E)$. Compare the [microscopic formulation, §2](https://arxiv.org/pdf/1910.11951) and [the covariant stress and world-line balance, (18)–(23)](https://arxiv.org/pdf/1902.06386).

For smooth sources, divergence of $M(G)$ is $-(D\cdot j,\rho D+j\times H)$. The field ${\mathcal F}(W)$ has effective current $J-\kappa^2 W/(4\pi)$. Direct differentiation using $\partial_t\psi=-\nabla\cdot\mathbf w$ gives
$4\pi\,\operatorname{div}_{t,x}P(W)=-(\mathbf w\cdot E_W,\psi E_W+\mathbf w\times B_W)$ for $(E_W,B_W)={\mathcal F}(W)$. Thus

$$
 \operatorname{div}_{t,x}{\mathcal T}=-(E\cdot j,\rho E+j\times B). \tag{13}
$$

Consider finitely many separated paths on a compact time interval. By (7) and differentiation, $G$ is locally $O(1+\sum_i r_i^{-2})$, $r_i=|x-X_i(t)|$, while $W$ is $O(1+\sum_i r_i^{-1})$ by (7) and the potential bound. The constants here may depend on the paths. For the derivative of $U$, one uses

$$
 \partial_t s=(1-n\cdot V(s))^{-1},\qquad \nabla s=-n/(1-n\cdot V(s)).
$$

There is no surface delta in a first derivative of $U$, by continuity across the initial cone off the line and the vanishing tube boundary bound $O(r^2/r)$. These observations also justify the weak differentiations giving (8). In particular $G\in L^1_{\mathrm{loc}}, W\in L^2_{\mathrm{loc}}, F\in L^\infty_{\mathrm{loc}}$.

Convolve the potentials, fields, and current in **space only** with one smooth compactly supported nonnegative unit mollifier of width $\varepsilon$. For these convolved fields (13) holds, by the smooth calculation, or additional time smoothing on interior intervals followed by its removal for fixed $\varepsilon$. In (12), $W_\varepsilon\to W$ in local $L^2$, $G_\varepsilon\to G$ in local $L^1$, and $F_\varepsilon$ is locally uniformly bounded and converges almost everywhere. Thus the stresses converge in local $L^1$.

In the source term a test function may be evaluated at the line with $O(\varepsilon)$ error for fixed $N,\kappa$. The field at the line is now averaged against the autocorrelation of the mollifier, which is even. The only discontinuous contribution at line $i$ comes from $C_{X_i}$. At fixed time, for $z=x-X_i(t)\ne0$ small, (7) and the Lipschitz velocity give

$$
 C_{X_i}(t,x)=\frac{\kappa^2}{2}\frac{(z,V_i(t)\times z)}
 {\sqrt{(V_i(t)\cdot z)^2+(1-|V_i(t)|^2)|z|^2}}+O(|z|).
$$

Indeed replacing the path by its tangent on the retarded segment changes the position by $O(|z|^2)$, hence the retarded time by the same order and the direction by $O(|z|)$. The leading term is odd. The averaged limit of the full field is exactly

$$
 F_N(t,X_i)=R(t,X_i)+\frac1N
 \left(e_{a_i} S_{X_i}(t,X_i)+\sum_{j\ne i}e_{a_j} K_{X_j}(t,X_i)\right). \tag{14}
$$

Bounded convergence in time proves (13) in distributions with these line evaluations. This use of mollifiers proves an identity for the original point fields. The trajectories have no spatial regularization.

The mechanical stress-energy per particle is $N^{-1}\sum_i {\mathcal E}_i(1,V_i)^{\otimes2}\delta_{X_i}$ with ${\mathcal E}_i=\sqrt{m_{a_i}^2+|P_i|^2}$. Its divergence has coefficients $N^{-1}(\dot{\mathcal E}_i,\dot P_i)$. Since the lines are disjoint, total conservation is equivalent to

$$
 \dot X_i=V_i,\qquad \dot P_i=e_{a_i} L_{V_i}(F_N(t,X_i)), \tag{15}
$$

using the kinematic relation and $\dot{\mathcal E}_i=V_i\cdot\dot P_i$. In particular the diagonal force in (14) is retained, with its actual coefficient $e_{a_i}^2/N$. At spatial infinity on a finite interval the fields are the inertial ones with $O(|x|^{-2})$ decay, plus compactly supported radiation, and $W$ decays exponentially there. Thus the stress has integrable tails and spatial cutoffs also give total integrated momentum balance.

One can also isolate the self term in the integrated formulation. Apply (13) to a single prescribed unit source without $R$ and subtract its straight continuation. If $\Pi_X$ denotes the field momentum density of that source, the two stresses agree outside the future initial cone and the straight field has constant total momentum. Spatial integration gives

$$
 -\frac{d}{dt}\int_{|x-X(0)|<t}
       (\Pi_X(t,x)-\Pi_*(t,x))\,dx=L_{V(t)}(S_X(t,X(t))).
$$

The derivative holds first in distributions. Along solutions of (15) acceleration is continuous for positive times since its right hand side is continuous. The integrated momentum is then continuous by uniform local tube bounds, continuity off the lines and initial cone, and decay at infinity. The identity thus holds classically along the solutions. Here $\Pi_*(t,x)=\Pi_*(0,x-V(0)t)$. This identifies the diagonal in (15) directly with change of self-field momentum for the prepared data.

**Local evolution.** For fixed $N,\kappa$, distinct starting positions give a unique solution until loss of separation or unbounded momentum on finite intervals. To see this, iterate the time integral of (15) on continuous momenta with fixed initial values in a closed bounded ball of Lipschitz functions (sup metric), defining positions by integrating $v$. Choose a momentum range slightly larger than the initial one, hence $\beta<1$. Speed bounds maintain half the initial gap for sufficiently short time. The bound in §2 gives an invariant Lipschitz constant for the momenta, then (10)–(11) give contraction after reducing the time. The right side is continuous, including when the retarded time crosses zero. Restart with the entire past fixed. Bounded momenta and positive gap give bounded derivatives, limits at any finite endpoint, and the same continuation. The argument also gives continuous dependence on initial phase points up to any separated compact interval, by the same inequalities with inertial past differences included. Hence the stopped events below are measurable. The fields are determined by (2), giving uniqueness in this class.

## 4. A uniform regular continuum and the massive field error

We give details because the microscopic initial fields dictate the small-length preparation. Use the norm $H^s(\mathbb R^6)$ on densities, $H^s(\mathbb R^3)$ on fields, and sum over components and species. Write $\Omega=(\kappa^2-\Delta)^{1/2}$. For the averaged version of (1), with spatial Fourier convention $e^{-ix\cdot\xi}$,

$$
 \widehat W(0,\xi)=4\pi\sum_a e_a\theta_a\int
 \frac{(1,v_a)\widehat f_{a0}(\xi,p)}
 {\kappa^2+|\xi|^2-(v_a\cdot\xi)^2}\,dp . \tag{16}
$$

Insert $-i v_a\cdot\xi$ for the first derivative and $-(v_a\cdot\xi)^2$ for the second, the latter by the equation at time zero. Each of the three data is $O_s(\kappa^{-2})$ in every fixed $H^s$ by compact momentum support and rapid Fourier decay. For $G(0)$ the massless version has one spatial or temporal derivative, so at worst $O(|\xi|^{-1})$ at zero, square integrable in three dimensions. The Lorenz constraints hold by the inertial data and the matching value of $J(0)$.

Take $s=12$ and on a fixed enlarged momentum ball put

$$
 Y=\|G\|_{H^s}+\|\partial_t W\|_{H^s}+\|\Omega W\|_{H^s},\qquad
 X=\sum_a\|f_a\|_{H^s}.
$$

Maxwell and massive wave energies and Cauchy–Schwarz in momentum yield, with fixed constants,

$$
 Y(t)\le C+C\int_0^t X,\qquad
 X(t)\le X(0)+ C\int_0^t(1+Y)X . \tag{17}
$$

For the second estimate the transport vector field is divergence-free, since $v_a$ is a momentum gradient. In the differentiated equation the undifferentiated transport term integrates to zero. The commutator is bounded in $L^2$ by $C(1+Y)X$ by Leibniz and Sobolev multiplication. More explicitly, coefficients on a fixed enlarged phase box can be smoothly cut off outside it for these estimates. Derivatives through order $s-4$ there are bounded in supremum by the $H^s$ norm in six variables. In every commutator product with at least one derivative on each factor and total order at most $s+1$, one factor has order at most $s-4$ and the other at most $s$. The phase box suffices by finite speed and the momentum bound $|\dot p|\le C Y$.

Construct solutions by alternating linear transport in the preceding force field with the linear field solve for the resulting densities. Use $F^\kappa(0)$ held constant as the first trial force field. In each field solve evolve $G$ by Maxwell and $W$ by the massive equation in (2), with the same fixed initial data. The current of each transport iterate is conserved. The bounds (17) with the preceding $Y$ in the second inequality keep all iterates in fixed enlarged balls of norms and supports on a single small $T>0$. Indeed take the norm bounds more than twice their initial upper bounds plus one, then make both time integrals and the momentum excursion smaller than the available margins. At order $s-1$ the difference of two transport outputs from equal initial data is bounded by $CT$ times the supremum difference of the input fields in the corresponding $Y_{s-1}$ norm, using the product of the coefficient difference with one derivative of the bounded density. The linear field difference is bounded by $CT$ times that density difference. This gives convergence by contraction, with top bounds by weak compactness and classical regularity by embedding. The same estimates imply uniqueness and also apply with $W$ omitted. In particular the spatial probability densities of the characteristics are bounded uniformly, and speeds are bounded by a common $\beta_0<1$.

To obtain the rate, first differentiate the massive equation once. Since (3) gives $J_t=O(1)$ in $H^{11}$, the energy of $W_t$ with the data from (16) gives directly

$$
 \|W_{tt}\|_{H^{11}}+\|\Omega W_t\|_{H^{11}}\le C .
$$

This is the bound used for $W_{tt}$, with no assumption of a uniform $\kappa^2 W$ bound in (17). Now $F_t$ is bounded in $H^{11}$, so differentiating transport gives $J_{tt}=O(1)$ in $H^{10}$. Also $W_{ttt}(0)=4\pi J_t(0)-\Omega^2 W_t(0)$ is bounded in $H^{10}$ by (16). Energy for $W_{tt}$ gives $\|W_{ttt}\|_{H^{10}}\le C$. Hence

$$
 W=\Omega^{-2}(4\pi J-W_{tt}),\quad W_t=\Omega^{-2}(4\pi J_t-W_{ttt}),
 \qquad \|W\|_{H^{10}}+\|W_t\|_{H^{10}}\le C\kappa^{-2}. \tag{18}
$$

Subtract the massless equations from (3) and the Maxwell evolution of $G$ at order 6. The preparation gives zero initial difference for $f,G$. The difference in force fields is the difference in $G$ minus ${\mathcal F}(W^\kappa)$, with the latter $O(\kappa^{-2})$ by (18). Thus the same energy estimates give $D_6(t)\le C\int_0^t D_6(s)\,ds+CT\kappa^{-2}$ for the sum of the $H^6$ differences of $f,G$. Here the commutator uses the uniform higher norms of the transport coefficients and the source product uses the $H^7$ bound on the comparison density. Gronwall proves (4). The characteristic flows are uniformly Lipschitz in initial phase points on the supports, and BLTP and Maxwell characteristics from the same data differ by $O(\kappa^{-2})$ in $C^1$. Coordinate accelerations of the continuum paths are uniformly Lipschitz in positive time and in initial phase points by the bounds on $F,F_t$ and the flow. Negative-time accelerations vanish, with a possible jump at zero.

Finally $f_a^\kappa(t)$ is the pushforward by its characteristic flow. Averaging (7)–(8) on these paths therefore gives exactly the fields of (2) by linearity and uniqueness, first distributionally by the local kernel bounds. For $F^\kappa$ this holds pointwise by dominated convergence, since a path hitting any prescribed spacetime point has probability zero. The same representation for $G^\kappa$ and $W^\kappa$ holds as spatial functions at each time, using local integrability and continuity in time in local $L^1$ for individual kernels (also established in §8 by excision). This identifies the reference force for the sampling estimates.

## 5. Sampling and comparison before any loss of separation

In the rest of the proof $T\le1$ is fixed as above. Constants are independent of $N,\kappa$ unless indicated. We use the scales

$$
 h=N^{-2/5},\qquad \eta=N^{-9/20},\qquad
 b_N=N^{-3/4},\quad d_N=N^{-2},\quad \lambda_N=N^{-1/10}. \tag{19}
$$

Here $h$ is a scale, distinct from the function $h(y)$ in §2, and $b_N$ is a spatial threshold unrelated to $b$ in (1). Take $K$ centered at zero and sufficiently large that $K$ contains the initial spatial supports enlarged by $T+1$, with $|x-X_i(0)-ut|\asymp|x|$ outside $K$ for $|u|\le1$. Work on the product of the initial supports. Define ${\mathcal A}$ by the following finite tests of the independent continuum trajectories and the known continuum fields.

* On a space-time lattice of mesh $N^{-3}$ covering $[0,T]\times K$ (include boundary margins in space and time endpoints), count points in balls of dyadic radii starting at $h$ up to a constant larger than twice the diameter of $K$. Require counts $\le C(Nr^3+\log N)$ for radius $r$.
* On that lattice require

$$
 \left|R(t,x)+\frac1N\sum_i e_{a_i} K_{\bar X_i}(t,x)-F^\kappa(t,x)\right|
 \le C\eta .
$$

* For each species partition the initial phase box into cubes of side at most $N^{-1/10}$ using $O(N^{6/10})$ cubes. Require that the empirical and original probabilities of every union of cubes differ by at most $N^{-1/10}$.

The probability of ${\mathcal A}^c$ is $O(N^{-4})$ for suitable fixed constants. For a lattice count $S$, its mean is bounded by $C Nr^3$, and $\mathbb E e^S\le\exp((e-1)\mathbb E S)$ by independence. A large constant in front of $\log N$ pays for all polynomially many tests. For fields, the discrepancy in means from rounding species sizes is $O(\kappa^4/N)$. Apply Hoeffding’s inequality for bounded independent sums componentwise with bound $C\kappa^4$. The exponent is at least $cN\eta^2/\kappa^8$, which dominates $\log N$. For the last test the exponent is $cN^{4/5}$, enough for the $2^{O(N^{6/10})}$ subsets. Matching equal cell masses within each cell and moving the unmatched mass across the box gives initial $W_1$ error $O(N^{-1/10})$.

By speed and lattice covering, on ${\mathcal A}$ we have, for all $t,x$ in the observation region,

$$
 \#\{j:|\bar X_j(t)-x|\le r\}\le C(Nr^3+\log N)\quad (r\ge h),\quad
 \frac1N\sum_{|\bar X_j(t)-x|\ge h}\frac1{|\bar X_j(t)-x|}\le C. \tag{20}
$$

The last estimate sums the annuli $r$ to $2r$, with contributions $C(r^2+\log N/(Nr))$. Balls of any fixed multiple of $h$ contain at most $C\log N$ points. To extend the field test off the lattice, use (11) for distances at least $2h$, with cost at most $C\kappa^6 N^{-3}/h$, and $C\kappa^4\log N/N$ for the rest. Use the uniform $C^1$ bound for the continuum field and smoothness of $R$. This proves the field test with another constant everywhere, including the lines.

Follow the actual evolution from zero on any separated interval while $\max_i|Z_i-\bar Z_i|\le h$. This ensures a fixed enlarged momentum bound and speed $\beta<1$. Write $D(t)=\max_i\sup_{0\le\sigma\le t}|Z_i(\sigma)-\bar Z_i(\sigma)|$ in this comparison. Compare the actual and independent fields at the **same** $x$. Use (11) from the reference side with its bounded acceleration, (20) for reference distances $\ge h$, and the absolute bound for the rest. Thus

$$
 \sup_{x\in K}|F_N(t,x)-F^\kappa(t,x)|
 \le C(\eta+\kappa^4\log N/N+\kappa^6D(t)). \tag{21}
$$

At actual particle positions this includes the full prescription (14). The diagonal force itself has magnitude at most $C\kappa^4/N$ by (8)–(9). The continuum force is uniformly Lipschitz on the phase box. Equations (15), (21) and Gronwall imply

$$
 D(t)+\max_i|\dot Z_i(t)-\dot{\bar Z}_i(t)|
 \le C\eta \exp(C\kappa^6)=N^{-9/20+o(1)}=o(h). \tag{22}
$$

In particular the exit at $h$ cannot occur, and the actual accelerations, including $\dot V_i$, are bounded by a constant independent of the length and $N$. This argument applies all the way up to any positive gap threshold. It does not yet imply collision avoidance. Actual positions satisfy (20) as well, with a larger constant, by (22). For every $i$ this also gives

$$
 \frac1N\sum_{j\ne i:\ r_{ij}\ge b_N}\frac1{r_{ij}}\le C,\qquad
 r_{ij}=|X_i-X_j|, \tag{23}
$$

since the portion below $h$ costs at most $C\log N/(N b_N)$.

## 6. An inverse estimate for a single varied label

Write $u_{ij}=|V_i-V_j|$. In addition to the first gap $\min_{i\ne j}r_{ij}\le d_N$, stop at the first time a row reaches

$$
 B_i(t)=\frac1N\sum_{j\ne i}\int_0^t
   \frac{{\mathbf{1}}_{r_{ij}<b_N}}{r_{ij}}\,ds=\lambda_N . \tag{24}
$$

A starting gap $\le d_N$ is a stop at zero. On ${\mathcal A}$ with larger initial gaps the evolution continues uniquely through the first stop or to $T$ by §3 and (22). The row integrals are continuous up to a stop. For each $t$ let ${\mathcal D}_t$ be the set of samples in ${\mathcal A}$ whose paths exist and obey $r_{ij}\ge d_N,\ B_i\le\lambda_N$ throughout $[0,t]$. Include equality for estimates. These are measurable sets, also jointly in $t$, by continuous dependence away from contact and Borel integration. In particular every pre-stop segment belongs to these sets.

**Claim.** Fix any $i\ne j$, time $t$, and all starting points except that of $i$. On the section of ${\mathcal D}_t$ the map

$$
 z_i\longmapsto (X_i(t)-X_j(t),\,V_i(t)-V_j(t)) \tag{25}
$$

has an inverse on its image with Lipschitz constant $\le C\exp(C\kappa^6)$.

Take two good samples in that section, priming the second. Put
$a=|z_i-z'_i|,\ d_l(s)=|Z_l(s)-Z'_l(s)|,\ D_l(s)=\sup_{0\le u\le s}d_l(u)$,
$A(s)=\max_l D_l(s)$ and $B(s)=\max_{l\ne i}D_l(s)$. Use the first sample's distances and write

$$
 w_{lk}(s)=\frac{1+r_{lk}(s)^{-1}}{N}\ (k\ne l),\qquad w_{ll}=1/N .
$$

By (10)–(11), (14)–(15) and the uniform bounds,

$$
 |\dot Z_l-\dot Z'_l|(s)
 \le L\sum_k w_{lk}(s)\,[d_l(s)+D_k(s)],\qquad L=C\kappa^6\ge1 . \tag{26}
$$

The observer difference here is **instantaneous**. The history of the observer enters as a source in its diagonal summand. To see this explicitly, compare $K_{X_k}(s,X_l(s))$ with $K_{X'_k}(s,X'_l(s))$ using $r_{lk}$ and the bounded Lipschitz constant of $V_k$, then use (10) on the diagonal. The free field and the change of the velocity in $L_v$ cost $C d_l$, covered by $\sum w_{lk}\ge1$. The preparation for the varied label is already included in $D_i$. No assumption on interpolations between the two data sets is needed.

For each row split $w$ into a part with row sum $\le C$ pointwise by (23) and the remaining ${\mathbf{1}}_{r_{lk}<b_N}/(Nr_{lk})$ off the diagonal. The latter has row integral at most $\lambda_N$. Each **single entry** has integral at most

$$
 \epsilon_N=C\big(\lambda_N+(Nb_N)^{-1}+N^{-1}\big)=O(N^{-1/10}). \tag{27}
$$

Integrate (26) before taking the maximum over labels. On the whole interval $[0,t]$, for $s\le t$,

$$
 A(s)\le a+CL\int_0^s A(u)\,du+2L\lambda_N A(s),\qquad
 B(s)\le CL\int_0^s B(u)\,du+2L\lambda_N B(s)+L\epsilon_N A(s).
$$

The second inequality isolates the one changed source for a row other than $i$. Since $2L\lambda_N=o(1)$, absorption and Gronwall give

$$
 A(t)\le C e^{CL}a,\qquad B(t)\le C e^{CL}\epsilon_N a. \tag{28}
$$

In these estimates and below constants in exponentials can increase. For row $i$ integrate (26) **backwards only in the instantaneous difference**, treating all source histories by (28). The diagonal history has weight $1/N$. Thus for $s\le t$,

$$
 d_i(s)\le d_i(t)+ L\int_s^t \left(\sum_k w_{ik}(u)\right)d_i(u)\,du
              +CL(B(t)+A(t)/N).
$$

The integral of the row sum is bounded by (23)–(24). Backward Gronwall gives

$$
 a\le C e^{CL}\big(d_i(t)+B(t)+A(t)/N\big).
$$

On our momentum ball $p\mapsto v_a(p)$ has a uniformly Lipschitz inverse $v\mapsto m_a v/\sqrt{1-|v|^2}$ on the speed ball. Hence $d_i(t)$ is at most $C$ times the difference $o_*$ of the two outputs of (25) plus $CB(t)$, using the Lipschitz bound for $p\mapsto v_{a_j}(p)$ on label $j$.

Here is explicit bookkeeping for absorption. Take $2L\lambda_N\le 1/2$, $\epsilon_N\ge1/N$, and $g\ge1$ of size $C e^{CL}$ large enough to dominate the forward and backward Gronwall exponential factors, $L$, the coefficients of $B(t),A(t)/N$ before backward Gronwall, and the last velocity conversion constant. They depend only on the uniform row bounds and the fixed data besides $L$. Then

$$
 A(t)\le2ga,\quad B(t)\le2g^2\epsilon_N A(t),\qquad
 a\le g\left[g(o_*+B(t))+gB(t)+g\epsilon_N A(t)\right]
 \le g^2o_*+10g^5\epsilon_N a .
$$

Since $10g^5\epsilon_N=o(1)$, we get $a\le2g^2o_*$ for all large $N$, proving the claim. Only a scalar inequality was integrated backwards. The argument does not require reversibility of the retarded dynamics.

**Volume consequence.** For any nonnegative Borel $g$ on relative position and velocity space,

$$
 \mathbb E\big[{\mathbf{1}}_{{\mathcal D}_t}\,
   g(X_i-X_j,V_i-V_j)\big]\le C e^{C\kappa^6}
 \int_{|y|\le C,\ |w|\le2} g(y,w)\,dy\,dw . \tag{29}
$$

The left side means integration over ${\mathcal D}_t$ only. Indeed condition by integrating the original product density over $z_i$ with all others fixed. This density factor is bounded. The preimage within the section of a six-dimensional cube has diameter at most its diameter times the inverse Lipschitz bound. Cover a Borel output set by cubes of total volume arbitrarily close to its outer measure, and use the sixth power of the bound, absorbed into the exponential. Integrate the other labels and pass to nonnegative functions by simple approximation. No density of the full dynamical flow and no conditional independence after stopping is asserted.

## 7. Closing the stops

First dispose of the spatial gap. An initial violation has probability $O(N^2d_N^3)$ by the bounded independent spatial densities. For a first gap hit no later than the row stop, take the previous point of a deterministic time mesh of step at most $d_N$ with $O(d_N^{-1})$ nodes. The sample belongs to ${\mathcal D}_t$ there and the pair distance is $\le3d_N$ by speed. By (29), summing over mesh points and pairs costs at most

$$
 C e^{C\kappa^6}N^2 d_N^2=N^{-2+o(1)}. \tag{30}
$$

For (24) split into fast times $u_{ij}\ge h$ and slow times $u_{ij}<h$. The fast part has a deterministic bound on any segment up to the first stop. Partition it into intervals of length at most $c h$, with $O(h^{-1})$ intervals, where $c>0$ is sufficiently small in terms of the uniform acceleration bound in (22). For a fixed row $i$, at most $C\log N$ labels can come within $b_N$ on one interval. At its start they must be within $b_N+2ch$, so use (20) for actual positions. If such a label has any fast time of interest, take the unit vector in the direction of $V_i-V_j$ at that time. The projection $q$ of $X_i-X_j$ on that vector has derivative at least $h/2$ throughout the interval by the acceleration bound. During the relevant times $|q|\le b_N$ and $r_{ij}\ge\max(|q|,d_N)$. Thus the integral per such label on that interval is at most

$$
 \frac2h\int_{-b_N}^{b_N}\frac{dq}{\max(|q|,d_N)}
 =\frac4h(1+\log(b_N/d_N)).
$$

Consequently the fast part of every row is bounded by $C(\log N)^2/(Nh^2)=o(\lambda_N)$. There is no restriction on the number of returns between intervals.

If a row reaches $\lambda_N$ first, the sum of all slow parts up to the stop is at least $\lambda_N/2$ for large $N$. Bound this sum from above by integrating over $0\le t\le T$ with the indicator of ${\mathcal D}_t$. By (29) and Tonelli, its expectation is bounded by

$$
 \frac{C e^{C\kappa^6}}{N}\sum_{i\ne j}\int_{|y|<b_N,\ |w|<h}
 \frac{dy\,dw}{|y|}
 \le C e^{C\kappa^6} N b_N^2 h^3 .
$$

Markov's inequality bounds the row-stop probability by

$$
 C e^{C\kappa^6} N b_N^2 h^3/\lambda_N=N^{-8/5+o(1)}. \tag{31}
$$

This is where using both position and velocity in (25) matters. Ties are covered. Combining (30), (31), the initial bound and ${\mathcal A}^c$ proves the asserted $O(N^{-3/2})$ failure bound. In particular the proof of (29) needed only pre-stop estimates and did not assume a successful evolution through $T$.

Now (21)–(22) prove (5). Transporting the initial cell coupling along the uniformly Lipschitz reference flow and using (22) proves (6), also for $W_1$ on continuous paths with the supremum metric. The characteristic consequence of (4) proves the claimed Maxwell bound. For any fixed number of distinct labels within each species, sampling with replacement from the empirical paths differs from sampling without replacement with probability $O(1/N)$. Exchangeability within each species and the deterministic limit therefore also give convergence of fixed finite joint path laws to the independent laws, defining any permutation-equivariant fallback on failures. The same observation applies to distinct-label empirical products at different times. In the weak empirical transport equation, testing against a smooth function on the phase box, the force integral differs from that of the continuum by a quantity tending uniformly to zero. Indeed (21) controls the change of field at the particles, and (6) controls integration of the resulting uniformly Lipschitz test against the phase measures. Equation (4) then passes this integral to Maxwell in the joint limit.

## 8. Strong field limits and stress

Here are details for the auxiliary fields, which are singular even at fixed $\kappa$. All estimates in this section are uniform for $0\le t\le T$. Use the initial $W_1$ couplings species by species. In each matched pair let $z,z'$ be the two initial points and compare the actual path from $z$ to the continuum path from $z'$. Set

$$
 \Delta=C\big(|z-z'|+N^{-9/20+o(1)}\big)
$$

with deterministic constants chosen using (22). This bounds the differences in positions and velocities, and also the difference in accelerations at the same positive time since $\dot V=Dv(P)\dot P$. Continue both paths inertially before zero, with position differences $O_K(\Delta)$ down to the earliest relevant retarded time on any fixed ball. The average of $\Delta$ is $O(N^{-1/10})$. A coupling can be split over particle labels of equal starting points in the usual way, or these null events can be discarded.

Fix a spatial ball. From (7), the single-source $U$ and $G_X={\mathcal F}(U)$ have bounds $C/r$ and $C(r^{-2}+r^{-1})$, respectively. Differentiating (7) gives $l^{-2}$ times a smooth function of $n,V(s)$ plus $l^{-1}$ times a smooth function of those variables linear in $\dot V(s)$. The denominators involving $1-n\cdot V$ are bounded away from zero. For $0<\sigma<1$, remove the two balls of radius $\sigma$ around the current positions. On their union, the $L^2$ norm of each $U$ is $\le C\sigma^{1/2}$, and the $L^1$ norm of each $G_X$ is $\le C\sigma$, by integration of the radial majorants (on the other ball split again at distance $\sigma$). Outside them,

$$
 |U-U'|\le C\Delta\sigma^{-2}.
$$

For $G_X$, when both retarded times have the same strict sign, the reference acceleration is Lipschitz on that side and the same-time acceleration discrepancies are $O(\Delta)$. Thus by (7) and its differentiated form the difference is at most $C\Delta\sigma^{-3}$. When the signs differ, or one time is zero, the points lie in
$\big||x-X(0)|-t\big|\le |X(0)-X'(0)|$
up to the null cone surfaces. That shell has volume $O(\Delta)$ in the ball. Use the bound $C\sigma^{-2}$ there. These same exclusions prove continuity in time of the individual $U,G_X$ in local $L^2,L^1$ respectively, by dominated convergence off arbitrarily small balls and null cone surfaces. For the actual paths the acceleration is continuous on the positive interval by (15).

By Minkowski's inequality, averaging and (10), for $W=U-A$,

$$
 \begin{aligned}
 \|G_N-G^\kappa\|_{L^1_{\mathrm{loc}}}&\le C\big(\sigma+N^{-1/10}\sigma^{-3}+N^{-1}\big),\\
 \|W_N-W^\kappa\|_{L^2_{\mathrm{loc}}}&\le C\big(\sigma^{1/2}
       +N^{-1/10}(\sigma^{-2}+\kappa^4)+(1+\kappa^2)N^{-1}\big).
 \end{aligned} \tag{32}
$$

Here each local norm is on the chosen ball, and the last terms allow for rounding the species proportions. Taking $\sigma=N^{-1/50}$ makes both errors polynomially small even after multiplication by $\kappa$. Uniform local $L^{q'}$ bounds for $G_N,G^\kappa$ for any $q'<3/2,\ q'\ge1$ follow by integrating the same majorant and averaging. Interpolation gives convergence for all $1\le q<3/2$.

Outside $K$, chosen sufficiently large, all source fields are inertial. Explicitly the electric field for a single $F$ is $(1-|u|^2)y_0[1-(1+\kappa\gamma b)e^{-\kappa\gamma b}]/b^3$ and the magnetic field is $u$ crossed into this. For $G$ replace the bracket by one. They are bounded by $C|x|^{-2}$ there and Lipschitz in the initial data with the same majorant, since $z^2e^{-z}$ is bounded and $b\asymp|x|$ there. Thus the $F_N-F^\kappa$ discrepancy outside $K$ is $\le C |x|^{-2}N^{-1/10}$ by coupling and rounding. Together with (5) this proves global uniform and $L^2$ convergence to the corresponding continuum fields. Apply (4) and (18) in the simultaneous limit.

Equations (12), (32) and the local bounds give convergence of stresses for fixed length. For diverging $\kappa$, (18) and (32) imply $\kappa W_N\to0$ in local $L^2$. The other terms of (12) converge in local $L^1$ by uniform $F_N$ convergence and local $L^1$ convergence of $G_N$.

**First derivatives, including the additional electric datum.** Let $\partial$ denote any first spacetime derivative. Off the line and initial cone, (10)–(11) with time variation give

$$
 |\partial K_X|\le C\kappa^6(1+1/r).
$$

This controls the weak derivative as well. The field is continuous across the cone away from the line and bounded along shrinking tubes, so neither surface yields an additional measure. The bound integrates locally in every spatial $L^{q'}$ with $1\le q'<3$. We justify the comparison away from the singular sets explicitly. For the paired paths above, also excise radius $\sigma$ around both straight continuations at time $t$. Away from all four balls and the shell of different retarded signs,

$$
 |\partial K_X-\partial K_{X'}|\le C\kappa^8\Delta\sigma^{-2} . \tag{33}
$$

For the cone term, $s,n,V(s),\dot V(s)$ differ by at most $C\Delta,\ C\Delta/\sigma,\ C\Delta,\ C\Delta$, respectively, on matching sides. Differentiate $n=(x-X(s))/l$ using the derivatives of $s$ from §3. Thus $\partial s$ differs by at most $C\Delta/\sigma$ and $\partial n$ by $C\Delta/\sigma^2$, proving (33) for $C_X$. The derivative of (9) has the same bound for differences. Indeed rewrite (9) as

$$
 -\kappa^3\gamma y_0\int_0^1\!\int_0^1 z^2 e^{-\kappa\gamma b z a}\,da\,dz .
$$

Here $b$ is bounded below by $c\sigma$, its first derivatives are bounded and differ by $O(\Delta/\sigma)$ by differentiating its quadratic formula. Differentiation of the exponential and then comparison costs at most two additional powers of $\kappa$. For $Q_X$ the differentiated integrand contains at most $h''$, and comparison on the shared interval uses at most $h'''$. The excess interval has length $O(\Delta)$. When the upper endpoints are positive, the boundary term is the integrand evaluated at $s$ times $\partial s$, with discrepancy bounded by $C\kappa^6\Delta/\sigma$. When both are negative there is no integral. The same argument works for $Q_*$, since the initial cone is unchanged by straight continuation. This proves (33).

The four excised balls cost $C\kappa^6\sigma^2$ in local $L^1$ by the radial majorant. On the shell outside them use $C\kappa^6/\sigma$ times the shell volume. Averaging as in (32) gives

$$
 \|\partial F_N-\partial F^\kappa\|_{L^1_{\mathrm{loc}}}
 \le C\kappa^8\big(\sigma^2+N^{-1/10}\sigma^{-2}+N^{-1}\big).
$$

Weak differentiation commutes with the path average by local integrability. With the same $\sigma$ the error is $N^{-1/25+o(1)}$ or smaller. Interpolation with the $O(\kappa^6)$ bound at any fixed $q'<3$ larger than the desired $q$ proves convergence for that $q$. For the continuum, (4) gives spatial derivative convergence and the Maxwell equation gives $G_t^\kappa-G_t^\infty=O(\kappa^{-2})$ in $H^5$. Energy for $W_{tt}$ in §4 also gave $\|\Omega W_{tt}\|_{H^{10}}\le C$, hence $W_{tt}=O(\kappa^{-1})$ there. Together with (18) this gives the time derivative convergence for $F^\kappa$. This proves all claims. $\square$

