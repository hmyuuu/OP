# Local Plancherel law and bounded columns for quantum boundary reconstruction

**PC-13572 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Consider the **boundary** equations [M, (8.77)–(8.79)](https://arxiv.org/pdf/2611.06907v1#page=99), with all the hypotheses of Conjecture 8.29. We prove a local limit theorem for the three-point coefficients and boundedness of the product expansion on **each whole input summand**, with values in the **full** Hilbert sum. We allow multiplicities and complementary labels and assume neither a counting bound nor extra permutation symmetry.

Explicitly, $Q=b+b^{-1}>0$, the vacuum $0$ at $iQ/2$ is unique, and the other labels belong to $[0,\infty)\cup i(0,Q/2)$. There are only finitely many indices in any compact subset of this label space with the vacuum included. Assume
$$
 c_{ijk}=c_{jki}=c_{kij},\qquad \overline{c_{ijk}}=c_{kji},\qquad c_{0ij}=\delta_{ij}.
$$
For every external quadruple assume absolute convergence and equality of the continuous four-forms defined by the two channels on the completed projective tensor product. In the notation of §2 their elementary-tensor identity is
$$
 \sum_i C(h,f,m_i(g,l))=\sum_i C(h,m_i(f,g),l),
$$
where each component is included into its own copy. We need only this identity with absolute convergence.

Set $a=Q/2$, $S(z)=s_b(z)$, and use the normalization $\mathcal N(s,u,v)$ of [M, (7.41)]. For an ordered pair $A=(j,k)$ of nonvacuum **indices**, write $u=\nu_j,\ v=\nu_k,\ \beta=\Im u,\ \gamma=\Im v$. For every principal output $s=\nu_i\ge0$ define
$$
 \begin{aligned}
 P_s(u,v)&= e^{-2\pi a s}
   \exp\left\{\frac{i\pi}{2}\big[-3s^2-2s(u+v)+(u+v)^2+a^2\big]\right\},\\
 d_{iA}&=c_{ijk}\mathcal N(s,u,v)P_s(u,v).
 \end{aligned}                                                     \tag{1}
$$
The common phase depending only on $s,a$ could be omitted. In particular
$$
 |P_s|=\exp\{-\pi(2a-\beta-\gamma)s-\tfrac\pi2\Im((u+v)^2)\}.
$$

**Theorem 1 (local law).** For any finite family of distinct ordered pairs, as $R\to+\infty$,
$$
 \boxed{\displaystyle
 \sum_{i:\nu_i\ge0\ {\rm real}}\overline{d_{iA}}d_{iB}\,
             \delta_{\nu_i-R}\ \longrightarrow\ \delta_{AB}\,dx .} \tag{2}
$$
Convergence holds against continuous compactly supported functions and on every bounded interval of positive length, with any endpoint convention. In particular for individual pairs
$$
 D_A^2:=\sup_{n=0,1,\ldots}\sum_{\nu_i\in[n,n+1)} |d_{iA}|^2<\infty.
                                                                    \tag{3}
$$
Each copy contributes a separate row, even at repeated labels.

**Consequences.** Every nonvacuum pair couples in every sufficiently high window of any prescribed positive width. Its largest total squared normalized weight at a single label tends to zero, since the limsup is bounded by the limiting mass of an arbitrarily short window about that label. Thus the number of *distinct* coupled labels per such window tends to infinity. For each finite family, the matrix with rows $i$ in the window and columns $A$ has full column rank eventually. Its singular values tend to the square root of the width. In particular no nontrivial solution can have uniformly separated principal labels, or even a sequence of high gaps of length bounded below. The count of distinct principal labels below $R$, divided by $R$, tends to infinity for any nontrivial solution. These statements concern windows in $\nu$, not in conformal weight.

**Phase constraint.** For $j\ne k$ both nonvacuum, write $c_{ijk}=x_i+iy_i$ and $b_i=|\mathcal N(\nu_i,u,v)P_{\nu_i}(u,v)|$ for principal outputs. In each window $R+I$ with fixed bounded interval $I$,
$$
 \sum_{\nu_i\in R+I} b_i^2
   \begin{pmatrix}x_i^2&x_i y_i\\x_i y_i&y_i^2\end{pmatrix}
 \ \longrightarrow\ \frac{|I|}{2}\,1_2 .
$$
Indeed $c_{ikj}=\overline{c_{ijk}}$, while the factors in (1) are symmetric in $u,v$. Take the diagonal and the real and imaginary parts of the off-diagonal limit for $A=(j,k), B=(k,j)$. In particular no nontrivial solution has all coefficients real. Such a solution would have infinitely many nonvacuum indices by the first consequence, then violate the phase constraint on any two of them. Consequently the real-coefficient subclass has only the vacuum solution, realized by $\mathbb C$ with its unique state and trivial action.

**Theorem 2 (column estimate).** Let $K=\bigoplus_i H_{\nu_i}$, with copies identified by the isometries $\psi_i$. Use $T^s_{u,v}$ as in [M, (7.42), (7.46)]. For every $j,k$ there exists a continuous seminorm $p_{jk}$ on $E_{\nu_j}$ such that
$$
 \boxed{\displaystyle
 \sum_i |c_{ijk}|^2\|T^{\nu_i}_{\nu_j,\nu_k}(f,g)\|_{\nu_i}^2
       \ \le\ p_{jk}(f)^2\|g\|_{\nu_k}^2.}                       \tag{4}
$$
Here the maps initially act on tests and extend in $g$ by density. For fixed nontrivial input labels the large principal output part admits $p_{jk}=C_{u,v} D_A p$, for a test seminorm $p$ independent of the output list. In fact, for arbitrary coefficients on locally finite principal outputs the translation bound (3) is **necessary and sufficient** for (4) on the large principal outputs for every analytic $f$. Finitely many additional physical outputs do not affect the criterion. The transposed estimate, with $g$ analytic and $f$ in its Hilbert space, follows as well.

In particular the proposed left multipliers have a common dense domain containing the algebraic sum of the **Hilbert** spaces, have the prescribed adjoints on that domain and are closable. They obey weak associativity on this larger domain in the sense made precise in §7. The estimates permit infinitely many output irreducibles and arbitrary input frequencies simultaneously.

**Remaining problem.** We do not control coherent addition of the columns over all $k$ with a single bound on $K$. This is a partial solution of the boundedness problem. We do not deduce existence of the boundary von Neumann algebra from the card assumptions alone. All our conclusions are statements about the specified kernels and the equations. They apply also when the quantum group itself is taken as part of the setting.

### Relation to prior work

[M, §8.7] proposes the product formula. The [PC-13570 note, §§7–8](https://github.com/hmyuuu/OP/blob/673005f/problems/pc-013570-quantum-boundary-spaces-sl2r-virasoro/proof.md) uses modular translation to show escape from finite sets, proves a weighted divergence test and treats individual principal output maps. We recall the translation argument. The [PC-13574 principal packet calculation](https://github.com/bochencs/pc13574-quantum-bulk-bispace-reconstruction-slb2r/blob/14a788e53f964b8838311f9315bb70c1ae8b731e/modules/PRINCIPAL-13574.md) develops real-line phase localization for the braided bulk problem. We use this method, with the second Hilbert input at arbitrary momentum, and prove the two projection estimates needed for an $L^2$ bound in the boundary problem. The mixed-label weights and compact-output argument are given below. A key additional step is to identify the entire limiting matrix measure by a separated kernel and its residues. This uses no exchange of the two fields by a braid.

## 2. Tests, products and separation

Write [M](https://arxiv.org/abs/2611.06907v1) for the posing paper. Use its original position coordinates, Fourier transform with exponent $-2\pi ipx$, and inner products linear in the second variable. For $u\ne ia$,
$$
 \|f\|_u=\|S(p+u)\widehat f(p)\|_2,\qquad
 \Delta_u=e^{4\pi a p}.
$$
In the unitary momentum coordinate $S(p+u)\widehat f(p)$, the real structure $J$ sends $h(p)$ to $\overline{h(-p)}$. The test functions are entire and rapidly decreasing on each closed horizontal strip, equivalently their Fourier transforms and all derivatives decrease faster than every exponential. Either momentum coordinate gives the same test topology. At $ia$ use the scalar space with ordinary conjugation and modular operator one. On the algebraic test sum $\mathcal E$ let
$$
 \mathsf S=J\Delta^{1/2},\qquad \mathsf S^*=J\Delta^{-1/2}.
$$
Both preserve tests. These are direct sums. We distinguish $\mathsf S$ from the double sine $S$.

Put $m_i(f,g)=c_{ijk}T^{\nu_i}_{u,v}(f,g)$ for pure inputs and extend bilinearly on finite lists. Define $C(h,f,g)=\sum_i\langle \mathsf S h_i,m_i(f,g)\rangle$. This is a finite sum for $h\in\mathcal E$. The fixed-triple identities used below are those of [M, (7.48), (7.55)–(7.56)] and simultaneous translation,
$$
 \begin{aligned}
 C(h,f,g)&=C(\Delta^{-1}g,h,f),\\
 \overline{C(h,f,g)}&=C(\mathsf Sg,\mathsf Sf,\mathsf Sh),\\
 m_i(\Delta^{it}f,\Delta^{it}g)&=\Delta_i^{it}m_i(f,g).
 \end{aligned}                                                       \tag{5}
$$
The coefficient symmetries are included here. Section 3 and the appendix detail the single-vertex inputs. In particular these identities do not require any uniqueness assertion about invariant tensors. The last identity follows from difference kernels and extends to complex time on tests. By reality and nondegeneracy it also follows that $Jm_i(f,g)=m_i(Jg,Jf)$ with the indices on the right interchanged. Indeed reality first gives $\mathsf S m_i(f,g)=m_i(\mathsf Sg,\mathsf Sf)$ by cyclicity with the modular shift, or one may remove the common half powers inside the three-form to obtain the $J$ identity directly.

Apply the two channels to $(\mathsf S g_0,\mathsf S f_0,f_1,g_1)$. The first channel term with index $i$ is $\langle m_i(f_0,g_0),m_i(f_1,g_1)\rangle$ by reality. The diagonal case proves $m(f,g)\in K$. Moving the last slot in the other channel to the front via (5), and using $\mathsf S\mathsf S^*=\Delta^{-1}$, gives
$$
 \langle m(f_0,g_0),m(f_1,g_1)\rangle
   =\langle m(g_0,\mathsf S^*g_1),m(\mathsf S f_0,f_1)\rangle.       \tag{6}
$$
These computations use precisely the two contractions in [M, (7.58)–(7.59)] and absolute convergence on elementary tests. They do not multiply a general infinite product vector by another field.

Write $\tau_t f(x)=f(x-t)$, acting trivially on the vacuum. Translate both first inputs by $-R/2$, both second inputs by $R/2$. In (6) the two vectors on the right now undergo opposite translations since $\tau$ commutes with the real powers and conjugations in (5). A matrix coefficient of $\tau_R$ off the vacuum tends to zero by Fourier decay of $L^1$ products and Hilbert sum approximation. The vacuum coefficients give
$$
 \lim_{R\to\infty}\left\langle
 m(\tau_{-R/2}f_0,\tau_{R/2}g_0),
 m(\tau_{-R/2}f_1,\tau_{R/2}g_1)\right\rangle
 =\langle f_0,f_1\rangle\langle g_0,g_1\rangle.                     \tag{7}
$$
For example $m_0(g_0,\mathsf S^*g_1)=\langle g_1,g_0\rangle$. The left side before passage to the limit is uniformly bounded in $R$.

## 3. Fixed labels and the two ends of the momentum line

We give the estimates for bounded output sets first. In particular this will let us discard finite sets in (7) without a uniform estimate on the remaining labels.

### 3.1. Conventions for the kernels

For $b>0$ or $|b|=1,\ \Re b>0$, use
$$
 S(z)S(-z)=1,\quad \overline{S(z)}=S(-\bar z),\qquad
 S(z)=\exp\{\pm i\pi(z^2+\kappa)/2\}(1+O(e^{-c|\Re z|})),
 \quad \Re z\to\pm\infty,                                         \tag{8}
$$
where $\kappa=(b^2+b^{-2})/12$. The estimates hold in bounded strips at the ends with derivatives of the relative error. Poles are $ia+i(mb+n/b)$, $m,n\ge0$ integers, counted with multiplicity. In particular $2\pi i\,\mathrm{Res}_{ia}S=1$. See [M, (5.29)–(5.36)] and [H, §4.1, (4.2)](https://arxiv.org/pdf/math/0607250#page=9), where $G(z)=1/S(z)$, periods $b,1/b$. The conventions agree by pairing positive and negative halves of the log integral and taking the zero indentation term. For the derivative estimate, shift the line in (5.29) a small distance up at the negative end and down at the positive end. The crossed zero contributes $i\pi(z^2+\kappa)$ to $\log\phi_b$ at the latter end. The remaining integrals on closed substrips of $|\Im z|<a$ are exponentially small with derivatives by absolute integration. The shift relation $S(z+ib/2)/S(z-ib/2)=1/(2\cosh\pi b z)$ extends this to bounded strips by overlapping translates. The basic strip has width greater than $\Re b$. At either end the cosh has its single dominant exponential with exponentially small relative error. The shift relation and the pole-free basic strip give the stated multiplicities, including coinciding periods.

For $s,u,v$ nontrivial write $\alpha=\Im s$ and $\Sigma=s+u+v$. For clarity the scalar removed from the kernels is
$$
 \mathcal N(s,u,v)=
 \sqrt{\frac{\Gamma_b(Q)^3}{\Gamma_b(2Q)}}\,
 \frac{\sqrt{\prod_{\rho=s,u,v}\Gamma_b(Q+2i\rho)\Gamma_b(Q-2i\rho)}}
 {\Gamma_b(a-i\Sigma)\prod_{\rho=s,u,v}\Gamma_b(a-i\Sigma+2i\rho)} .
$$
Products here run over slots. Use the physical positive roots. All arguments in the denominator have positive real part for the labels used here.

Take positions $x_1,x_2,x_3$ in order $s,u,v$, set $x_{ij}=x_i-x_j$, and let
$$
 X=x_{12}-(s+u)/2+v,\qquad Y=x_{23}-(u+v)/2+s,\qquad Z=X+Y .
$$
The scalar-free three-form of [M, (7.51)] integrates the three tests against
$$
 \frac{S(X+ia)S(Y+ia)}{S(Z+ia)}
 \frac{S(Z+u-s-v+2ia)}
      {S(X+s+u-v)S(Y+u+v-s)}.                                    \tag{9}
$$
Put
$$
 A=a+\alpha+\beta-\gamma,\quad B=a+\gamma+\beta-\alpha,\quad
 T=\alpha+\gamma-\beta-a,\quad L=-a-\beta .
$$
One may start on
$$
 -A<\Im X<0,\quad -B<\Im Y<0,\quad -2a<\Im Z<T.
                                                                    \tag{10}
$$
Indeed these keep all direct arguments below height $a$ and the denominator arguments above height $-a$. We can take $\Im Z$ just below $L$, since $-A-B=2L<L\le T$. Straight lines of allowed heights form a convex set containing the source contours at real labels. On them (8) bounds the kernel up to a constant by
$$
 e^{-\pi[(a-\alpha-\beta+\gamma)|\Re X|
          +(a-\beta-\gamma+\alpha)|\Re Y|
          +(a-\alpha-\gamma+\beta)|\Re Z|]}.                       \tag{11}
$$
Each pair sum of rates is positive. Hence the exponent cost controls $|\Re X|+|\Re Y|$ by a positive multiple, as seen along the three lines $X=0,Y=0,X+Y=0$ in the real plane. This proves integrability with all moments, justifies local contour changes and gives analytic continuation by overlap along the segment from the real labels. It also proves continuity of the test output. Indeed integration against two test inputs gives a rapidly decreasing entire function of the third position on every bounded strip by simultaneous contour shifts and (11). Solving for the output via the nondegenerate pairing
$$
 D_s(h,F)=\int e^{2\pi a p}\frac{S(p+s)}{S(p-s)}\widehat h(p)\widehat F(-p)\,dp
$$
only costs a smooth multiplier of at most exponential growth with all derivatives. This justifies the test-space operations even at exceptional complementary triples.

### 3.2. A bounded map for every fixed triple

**Lemma.** For fixed physical nontrivial $s,u,v$, $T^s_{u,v}(f,\cdot):H_v\to H_s$ is bounded for $f\in E_u$, with norm bounded by a continuous test seminorm.

Here the negative frequency end requires attention when $\alpha+\gamma\ge a+\beta$. Moving three horizontal contours independently up to that end can cross poles.

Use unitary momentum variables for the output and the second input. Test at output momentum $r$ and input momentum $q$, and put $l=r-q$. By (9) with first test $\mathsf S h$, the operator kernel is
$$
 \mathcal N\,\widehat f(l)
 \frac{e^{2\pi a r}}{S(-r+s)S(q+v)}
 \iint (9)\,e^{-2\pi i(l x_{12}+q x_{13})}\,dX\,dZ .              \tag{12}
$$
Here $(9)$ denotes just the displayed ratio. The formula follows first on smooth compact momentum supports by integrating the common translation, or by Fourier inversion of the two differences. After factoring out the exponential of the contour heights, we claim a bound $C e^{C|l|}$ on the integral at the following heights of $x_{13}$,
$$
 \Im x_{13}=-a-(\alpha+\gamma)/2\quad(q\ge0),\qquad
 \Im x_{13}=-a+(\alpha+\gamma)/2\quad(q<0).                         \tag{13}
$$
Precisely, the integral costs at most $C e^{C|l|+2\pi q\Im x_{13}}$. These choices correspond to $\Im Z=L,T$, respectively.

At $L<T$ the first choice is interior by (10), giving the estimate immediately. At $T<0$ we may split $T$ strictly between the allowed $X,Y$ heights. The only boundary singularity is then the first pole of $S(Z+u-s-v+2ia)$, approached from below. It contributes a translated $(t-i0)^{-1}$ times a smooth cutoff and amplitude. Such a distribution has bounded Fourier transform against a smooth compact amplitude, with bound controlled by finitely many derivatives. This follows from the half-line Fourier transform of $(t-i0)^{-1}$ and convolution. Derivatives of the amplitude with the pole removed are integrably controlled by (11) times polynomials. The $l$ modulation costs at most $C e^{C|l|}$. The same argument handles $L=T$.

For $T\ge0$, work first just below $\Im Z=0$ and move the $X$ line to a height $h$ satisfying
$$
                       T<h<B,\qquad B-T=2(a+\beta-\alpha)>0.
$$
Avoid the discrete pole heights and start sufficiently close to zero that $h<B+\Im Z$. This crosses finitely many poles $X=i\rho,\ \rho=mb+n/b$ of $S(X+ia)$ and gives the displaced integral plus the residues with their contour signs. Continue this expression up to $\Im Z=T$. On the new line $Y=Z-X$ stays strictly between its bounds. In the residues the lower bound on $\Im Y$ holds as well. The potential new poles at $Z=i(\rho+\tau)$, with $i\tau$ a shifted pole of $S(Y+ia)$, cancel **within each residue**. Indeed, orders $k$ at $i\rho$ and $j$ at $i\tau$ give at most $k+j-1$ after the $X$ residue. The zero of $1/S(Z+ia)$ has order at least $k+j-1$. The sets of nonnegative integer pairs representing $\rho,\tau$ have at least $k+j-1$ distinct pairwise sums, by following an increasing path in the two lexicographically ordered lists. This includes all period coincidences.

Thus after removing the possible first pole in $Z+u-s-v+2ia$ the continued integrals are smooth up to the final line. For the displaced integral (11) still holds with polynomial losses on differentiation away from that pole. For each residue the real part of $X$ is fixed, so the decay in the real part of $Z$ is governed by the sum of the $Y,Z$ rates, $2(a-\gamma)>0$. On compact neighborhoods of cancelled singularities the same derivative bounds with cost $C e^{C|l|}$ follow on small surrounding circles by Cauchy's formula, factoring out the last numerator first. This proves validity of the $Z$ displacement and the asserted Fourier bound by the same one-pole argument. In these contour moves $e^{-2\pi iqZ}$ is kept outside the inner integral.

By (8) the remaining exponential cost in (12), apart from $e^{C|l|}$, is at most
$$
 e^{\pi(2ar+\alpha|r|+\gamma|q|+2q\Im x_{13})}\le e^{C|l|}.
$$
The bound $C e^{C|r-q|}|\widehat f(r-q)|$ gives the lemma by the convolution inequality. Compact momentum tests are dense in test topology by cutoff, so the extension agrees with the original maps. A vacuum output instead uses just $D$ when the indices allow it, which is bounded in the second variable for fixed analytic first input.

For later use, for each fixed output the co-translated products of (7) tend to zero in norm if both inputs are nonvacuum. For compact momentum inputs this follows from (12) on a fixed compact output band by Fourier decay in $q$ at each $r$ and dominated convergence. The vacuum follows directly. For general tests use the following uniform approximation. On each fixed input pair $m:E_u\times E_v\to K$ is jointly continuous. Its graph in each variable is closed by the component formulas, so separate continuity follows by the closed graph theorem, and joint continuity by the Baire theorem for bilinear maps on Fréchet spaces. Explicitly, for a shrinking countable neighborhood base $V_n$ in the second space, the closed sets of first inputs mapping $V_n$ into the closed unit ball cover the first space. Taking differences in a set with interior gives a bound near the origin. Now (6) bounds the translated squared norm by $\|m(g,\mathsf S^*g)\|\|m(\mathsf S f,f)\|$ uniformly in $R$. Applying this to the errors gives the desired approximation.

## 4. Large principal outputs

Throughout this section $u,v$ are fixed physical nonvacuum labels, and $s\ge s_0$ real. A sufficiently large fixed $s_0$ will suffice. All constants may depend on the fixed input labels. Write $C_s=T^s_{u,v}/\mathcal N(s,u,v)$, $K_s=C_s/P_s(u,v)$. These symbols denote bilinear operators in this section.

### 4.1. Coordinates and absolute bounds

In [M, (7.8)] write $x,y$ for the first and second input positions, $z$ for the output. Change to
$$
 w=x-z-(u-s)/2,\qquad d=z-y-(v-s)/2,\qquad m=w+d.
$$
Thus $C_s(f,g)(z)$ is the integral in $w,d$ of $f(x)g(y)$ times
$$
 \begin{aligned}
 &\frac{S(u-v-s)}{S(u-v+s)}
  S(w+ia)S(d+ia)S(m-2s+ia)\\
 &\hspace{15mm}{}\cdot S(s-m-u-v)S(s-w-u+v)S(s-d+u-v).
 \end{aligned}                                                       \tag{14}
$$
The first three pole lines are approached from below in their respective arguments. Both $w,d$ can first be taken just below the real line, continuing from $u,v$ real to their physical values. Along that path the last three factors stay below the pole height for small enough displacements, since $|\beta-\gamma|<a$. The ratio in front is regular and bounded for large $s$ by (8). In calculating an input packet we can take
$$
                  \Im w=-0,\qquad \Im d=-\sigma-0,
                   \quad \sigma=0\ \text{or}\ \gamma .
$$
Indeed the last three limiting heights are $-\beta-\gamma+\sigma,\ \gamma-\beta,\ \beta-\gamma+\sigma$, all strictly below $a$. For fixed labels and $s$, integrability at infinity follows from the recession bounds below. Intermediate heights are allowed by convexity.

In real estimates write $w,d,m$ also for real parts. Apart from the Cauchy poles, after division by $P_s$ the absolute bound is $C e^{-\pi H}$, where
$$
 \begin{aligned}
 H={}& a|w|+(a-\sigma)(|d|+|m-2s|)
    +(-\beta-\gamma+\sigma)|s-m|\\
    &+(\gamma-\beta)|s-w|+(\beta-\gamma+\sigma)|s-d|-(2a-\beta-\gamma)s .
 \end{aligned}                                                       \tag{15}
$$
Fixed real offsets inside absolute values have bounded cost. Let $\mathcal T_s=\{w,d\ge0,\ m\le2s\}$. Then
$$
                    H\ge c\,\mathrm{dist}((w,d),\mathcal T_s)         \tag{16}
$$
with $c>0$. To see this, subdivide by the six break lines in (15). All vertices are in the triangle. In order $(0,0),(0,s),(s,0),(s,s),(0,2s),(2s,0)$ the values divided by $s$ are
$0,2(\gamma-\sigma),2\beta,0,0,2\sigma$. The recession rates in either orientation of $(1,0),(0,1),(1,-1)$ are $2(a-\beta),2(a-\gamma),2a$. In each cell write the point as a convex combination of vertices plus a nonnegative combination of its recession rays. This proves (16).

### 4.2. Phase localization with a free second frequency

Use a first packet $e^{2\pi i p x}F(x)$ and second packet $e^{2\pi i q y}G(y-Y)$, with real center $Y$. The profiles on the lines $\Im x=\beta/2,\ \Im y=\sigma-\gamma/2$ are Schwartz, with the constant moduli of the exponentials on those lines absorbed into the profiles. Bounds below are homogeneous in their Schwartz seminorms. In particular no cost from moving the carrier to a new line is implicit. We take boundary values on analytic packets. Translation reduces any first center to zero.

Write $Z$ for a real output position in these centered coordinates. The following union $\mathcal L$ of three graphs in $(Y,q,s,Z)$, restricted to $s\ge0$, is convenient. Extra points in the graphs are harmless. Use $q_+=\max(q,0)$.
$$
 \begin{array}{c|cc}
     &s&Z\\ \hline
 1 &Y+q_+&s/2\\
 2 &q-Y&s/2+Y\\
 3 &-Y&(s+q)_+-3s/2
 \end{array}                                                       \tag{17}
$$
For each integer $N$ the packet output of $K_s$ is bounded pointwise by
$$
 C_N(1+|p|)^{M_N}
        (1+\mathrm{dist}((Y,q,s,Z),\mathcal L))^{-N}.               \tag{18}
$$
On pairing it with the output packet $e^{2\pi i h z}H_0(z-Z)$ for a Schwartz profile $H_0$, one gains additionally $(1+|p+q-h|)^{-N}$, increasing seminorm orders and $M_N$ if necessary.

Here are details proving the uniform estimates, in particular the sign at the boundary poles. Partition $w,d$ into smooth boxes of bounded size on a unit mesh. Factor out the linear phases of the six variable sines at each box center. The derivative of the leading phase of $S(t+ib')$ in the real direction, divided by $2\pi$, is $|t|/2$ by (8). On a bounded argument use the same bounded linear subtraction. Thus modulo bounded errors the two frequencies, including the inputs, are
$$
 (W+p,D-q),\qquad
 W=\tfrac12(|w|+|m-2s|-|s-m|-|s-w|),\quad
 D=\tfrac12(|d|+|m-2s|-|s-m|-|s-d|).                              \tag{19}
$$
On each box remove a factor $(t-i0)^{-1}$ for each nearby pole, where $t=w,d$ or $m-2s$. At most two lines are nearby for $s_0$ large, and any two normals are independent. The remaining compactly supported amplitude, after phase subtraction, has every fixed derivative bounded by the exponential in (15) evaluated at the center, times the packet seminorms and arbitrary inverse powers of the input displacements. This follows at infinity by (8) since the residual quadratic has bounded derivatives on the centered box. Near a pole it follows from the smooth Laurent numerator. All constants are uniform since the heights take finitely many values. Bounded frequency errors from real label offsets can be included in the amplitude.

To justify taking these boundary values, first fix $s$ and the packets. On a box with two active poles take their arguments as coordinates. The regularizations of the two Cauchy factors converge as a tensor product of distributions, since their Fourier transforms are bounded half-line functions with exponential cutoffs. On a box with one pole use one transverse coordinate. The amplitudes with poles removed converge smoothly on each box. The same bounded Fourier transforms and the strict recession rates at fixed $s$, which persist for small displacements, dominate the box tails. The following uniform estimates are on the resulting boundary distributions.

For the positive exponential convention in the integral, the transform of $(t-i0)^{-1}$ is $2\pi i\,{\bf1}_{\xi>0}$ as a distribution. In independent pole coordinates, convolution with the Fourier transform of the smooth amplitude bounds the box integral by arbitrary inverse powers of the distance of (19) from the positive cone generated by the active normals
$$
          (1,0)\ (w=0),\qquad (0,1)\ (d=0),\qquad (1,1)\ (m=2s).
$$
For example the bound follows by integrating a rapidly decreasing function over a translate of that cone in its span, with the unused coordinates fixed. The empty cone of generators means the set $\{0\}$. It is safe to include inactive lines within a fixed distance even when a contour shift has removed their poles.

We explain why these bounds imply (17). Set the displacement, triangle and cone errors to zero, ignoring $p$ at a cost polynomial in $1+|p|$. Up to fixed label offsets the resulting equations are
$$
 w=s/2-Z,\quad d=Z-Y+s/2,\qquad
 W=\min(w,s)-(m-s)_+,\quad D=\min(d,s)-(m-s)_+                      \tag{20}
$$
where the last two formulas hold on the triangle. We need $(W,D-q)$ in the indicated cone. For $m\le s$ and $s>0$ the first condition forces $w=0$, and then $d=q_+$. For $s<m<2s$, $w=0$ would give $W<0$, and $w\ge s$ gives $W=2s-m>0$ with no first normal available. Hence $0<w<s,\ d=s,\ q=s-w$. For $m=2s$, $w<s$ is impossible by $W<0$. Otherwise $W=0$, forcing the coefficient of the last normal to vanish. This gives $d=(s+q)_+$. At $s=0$ the positions are zero and graph 3 suffices. These are exactly the required inclusions.

For precision on quantitative errors, fix the subset of nearby normals and introduce their nonnegative coefficients. Add the absolute values of the corresponding face equations, the input position errors from (20), the triangle violations and the absolute errors of the two cone equations with $p=0$. This is a nonnegative homogeneous piecewise linear function of all variables, including $s\ge0$, using (19). On each cone of linearity its distance bound to the zero set follows by splitting into pointed polyhedral cones (intersect with orthants) and decomposing into finitely many rays. Dropping the rays of positive cost changes the point by at most a fixed multiple of the cost and gives a zero. Projection to $(Y,q,s,Z)$ therefore bounds distance to (17). The added face errors are bounded on the chosen boxes. Restoring $p$ and fixed offsets increases the cost by $O(1+|p|)$. Use (16), the cone bound and sufficiently many powers of the input decrease, reserving integrable powers in both input displacements for summing boxes. This proves (18). For an output packet, integrate by parts in $z$ at fixed $w,d$. Only the modulations have unbounded carrier derivatives, and together they give the indicated frequency mismatch. Derivatives of the profiles cost Schwartz seminorms. The extra displacement $|z-Z|$ is absorbed by the output profile, proving the paired bound.

Two features of (17) will be used. At fixed $(Y,q)$, $(s,Z)$ is confined to three points up to the errors in (18). Conversely at fixed $(s,q,Z)$, $Y$ is confined to $s-q_+,q-s,-s$ up to those errors. Quantitatively each graph is Lipschitz in its displayed parameters, so distance to it controls the discrepancies in its formulas up to a constant. In particular for two fixed profiles with zero carriers centered at $-R/2,R/2$, $R\ge0$, (18) gives, in the original output coordinate $z$,
$$
 |K_s(\tau_{-R/2}f,\tau_{R/2}g)(z)|
           \le C_N(1+|s-R|+|z|)^{-N}.                             \tag{21}
$$
Indeed $Y=R,\ Z=z+R/2$, and on the last two graphs $s+R$ is controlled by the errors when $q=0$. Fixed modulations can be absorbed in the profiles.

## 5. Reading the coefficient measure from separated inputs

### 5.1. The normalized limit kernel

Fix $s=R+\lambda$ with $\lambda$ bounded. For $p>0$ and entire Gaussian profiles $f,g$ (arbitrary positive widths and real centers), put
$$
 f_{u,p}(x)= e^{2\pi i p(x-u/2)}f(x-u/2),\qquad
 g_{v,p}(y)= e^{-2\pi i p(y+v/2)}g(y+v/2).
$$
For the moment $p$ is fixed. Apply $K_s$ to these inputs translated by $-R/2,R/2$ respectively, and denote the output by $V_{A,R,p}(\lambda,z)$, with profiles suppressed. Then, uniformly on compact $\lambda$ sets, in $L^2(dz)$,
$$
 \begin{aligned}
 V_{A,R,p}(\lambda,z)&\longrightarrow
 V_{A,p}(\lambda,z)=e^{-2\pi i p\lambda}
       F_{u,p}(z-\lambda/2)\,G_{v,p}(z+\lambda/2),\\
 F_{u,p}(x)&=\int_{\mathbb R-i0} L_u(w)e^{2\pi i p w} f(x+w)\,dw,\\
 G_{v,p}(x)&=\int_{\mathbb R-i0} L_v(d)e^{2\pi i p d} g(x-d)\,dd,\\
 L_u(w)&=S(w+ia)\exp\{i\pi(w^2+4uw-2iaw)/2\}.
 \end{aligned}                                                       \tag{22}
$$
To check the phase, set $t=ia$. At bounded $w,d$ leave the first two pole factors of (14) untouched. The signed squares from the other factors and the ratio are
$$
 \begin{aligned}
 &-(w+d-2s+t)^2+(s-w-d-u-v)^2+(s-w-u+v)^2+(s-d+u-v)^2\\
 &\qquad -(u-v-s)^2-(u-v+s)^2\\
 &=-3s^2+4ts-2s(u+v)+(u+v)^2-t^2
       +w^2+4uw-2tw+d^2+4vd-2td .
 \end{aligned}                                                       \tag{23}
$$
The constants $\kappa$ cancel. Removing (1) leaves exactly the two factors in (22). The test arguments are $z+w-\lambda/2,\ z-d+\lambda/2$, giving the stated common modulation.

For justification take the $\sigma=0$ boundary values. On compact $w,d,z,\lambda$ boxes (8) gives convergence after removal of the two fixed Cauchy poles in every required derivative. For bounded $z,\lambda$, the tails in $w,d$ are uniformly small by the box argument of §4.2 using just (16), bounded half-line transforms and the rapid decrease of the two tests in these arguments. This controls even the moving third pole. The $z$ tails are uniform by (21). This proves (22) and also yields rapid $L^2_z$ decrease in $\lambda$ uniformly in $R$ for $s\ge s_0$, at fixed $p$.

We use a second limit, **after** the translation limit. By (8), on $\Im w=\epsilon$ for sufficiently small $\epsilon>0$, the tails of $L_u$ have bounds
$$
 C e^{-2\pi(\beta+\epsilon)\Re w}\quad(\Re w\to+\infty),
 \qquad C e^{2\pi(a-\beta)\Re w}\quad(\Re w\to-\infty).
$$
Shifting up to this line crosses only the pole at zero. Its contribution is $f(x)$ by the residue in §3. Thus
$$
 F_{u,p}\to f,\qquad G_{v,p}\to g
                    \quad\text{in Schwartz space as }p\to+\infty. \tag{24}
$$
Indeed each seminorm of the shifted integral is bounded by a constant times $e^{-2\pi\epsilon p}$, by the exponential moments on the shifted line. On the input side
$$
 \|f_{u,p}\|_u^2\to\|f\|_2^2,\qquad \|g_{v,p}\|_v^2\to\|g\|_2^2.     \tag{25}
$$
For the first, the Fourier profile is $\widehat f(k-p)$ times a multiplier of modulus $|S(k+u)|e^{\pi\beta k}$ in unitary coordinates. This is bounded and tends to one at $+\infty$, since $\beta\Re u=0$. For the second use $|S(k+v)|e^{-\pi\gamma k}$ at $-\infty$.

### 5.2. Local bounds and the matrix limit

First fix $A$ and take nonzero Gaussians. On $|\lambda|\le1$, the $L^2_z$ norm of $f(z-\lambda/2)g(z+\lambda/2)$ has positive minimum. Choose one sufficiently large **fixed** $p$ using (24), then $R$ large using (22). The corresponding normalized output norms are bounded below uniformly on that interval. By (6) the full product has uniformly bounded squared norm. Its orthogonal output components are $d_{iA}V_{A,R,p}(\nu_i-R,\cdot)$ for $s\ge s_0$. Positivity proves (3) at infinity. Local finiteness gives the rest.

This argument also proves necessity in Theorem 2 without crossing. For fixed $p$, by simultaneous translation move the first translated packet back to its original location. Boundedness of the column at that one first packet bounds the product uniformly since the second packet is translated unitarily. The same lower test applies.

For a finite list of pairs take any sequence $R\to\infty$. The matrix measures on the left of (2) have uniformly bounded total variation on unit intervals, entrywise by (3) and Cauchy–Schwarz. Pass to a simultaneous vague subsequential limit $\mu_{AB}$ by compactness on compact sets and a diagonal argument. These bounds also permit testing against rapidly decreasing continuous functions by cutoff.

Use (7) for any two ordered pairs $A,B$, with the same profile choices and $p$ in (22) for both. All vacuum, complementary and small principal outputs disappear by §3.2 and local finiteness, since the entire complementary segment lies in a compact subset of the physical label space including its endpoints. By (21)–(22), compact uniform convergence and the unit interval bounds,
$$
 \int \langle V_{A,p}(\lambda), V_{B,p}(\lambda)\rangle_{L^2_z}
                                      \,d\mu_{AB}(\lambda)
  =\delta_{AB}\,\|f_{u,p}\|_u^2\|g_{v,p}\|_v^2 .                    \tag{26}
$$
Indeed a mismatch of either copy kills the right side of (7), including when the labels coincide. There is no need to bound the constants in (21) uniformly in the carrier. In (26) the modulations cancel. Equations (24)–(25) now give
$$
 \int\!\!\int |f(z-\lambda/2)|^2|g(z+\lambda/2)|^2\,dz\,d\mu_{AB}(\lambda)
       =\delta_{AB}\|f\|_2^2\|g\|_2^2.                            \tag{27}
$$
The integrands after modulation cancellation converge rapidly with all polynomial weights by the invertible linear change of variables of determinant one.

For unit $L^2$ profiles the inner integral ranges over translates of probability Gaussians of arbitrarily small width. Thus convolution of $\mu_{AB}$ with each of these centered Gaussians is the constant $\delta_{AB}$. Taking an approximate identity gives $\mu_{AB}=\delta_{AB}\,dx$ as distributions, hence as measures. Every subsequential limit agrees, proving (2). Convergence on intervals follows by approximation for the positive diagonal measures since endpoints are null for the limit, then by Cauchy–Schwarz on the small endpoint neighborhoods for the other entries. This proves Theorem 1.

## 6. Summing the outputs in operator norm estimates

Here we prove sufficiency of (3) for (4). The mass bound is local in $s$, so pointwise boundedness at each output, even if uniform, would not by itself suffice.

Use a real Gaussian window $\phi$ of $L^2$ norm one and packets $\phi_{Y,q}(y)=e^{2\pi iqy}\phi(y-Y)$. The analysis map $g\mapsto\langle\phi_{Y,q},g\rangle$ is an isometry into $L^2(dY\,dq)$ by Plancherel in $q$ and integration in $Y$. Its adjoint gives reconstruction. On a weighted input $H_v$ transport these packets by the inverse of the unitary Fourier multiplier $|S(k+v)|$ from $H_v$ to ordinary $L^2$ in position coordinates. We use the modulus here, which preserves the Hilbert norm just as the complex multiplier does.

On the line $\Im y=\gamma\,\mathrm{sign}(q)/2$, using the positive sign at zero, the transported packet is a real-axis modulation of frequency $q$ times a Schwartz envelope at $Y$, with uniform seminorms. Indeed after shifting $k$ to $k-q$ in the profile, the multiplier before recentering is
$$
          e^{-\pi\gamma\,\mathrm{sign}(q) k}|S(k+v)|^{-1}.
$$
It and its derivatives have bounds $C_n e^{2\pi\gamma|k-q|}$ by (8). A Gaussian absorbs this factor. This is exactly the height of §4 for $\sigma=\gamma$ at positive sign and $\sigma=0$ at negative sign.

Take first an ordinary first packet at center zero and frequency $p$ in the old position realization. Its seminorms on the first line in §4 cost at most $C e^{C|p|}$. On the output side take ordinary analysis packets in the large principal summands. Give the output position-frequency variables and spectral row the product measure
$$
                dZ\,dh\,\sum_{i:\nu_i\ge s_0}|d_{iA}|^2\delta_{\nu_i}.
$$
For this norm we analyze $K_s$, since the full coefficients have been put into the measure. By the paired estimate in §4, the integral kernel from $(Y,q)$ to $(s,Z,h)$ has absolute value bounded by
$$
 C e^{C|p|}(1+|h-p-q|)^{-N}
        (1+\mathrm{dist}((Y,q,s,Z),\mathcal L))^{-N} .             \tag{28}
$$
Here and in the following the constant in the exponent is fixed after choosing $N$, say $N=8$.

* At fixed $Y,q$, integrate first in $h$. For each graph in (17) the other factor can be bounded by a constant times $(1+|s-s_*|+|Z-Z_*|)^{-N}$, summed over the three graph points at $Y,q$ (use their Lipschitz extensions without restricting $s_*$). Integration in $Z$ and summation by unit intervals of $s$ give a bound $C e^{C|p|}D_A^2$.
* At fixed $s,Z,h$, for each $q$ the second factor is integrable uniformly in $Y$ by the three inverse formulas after (20). Integration in $q$ gives $C e^{C|p|}$.

Schur's inequality gives operator norm at most $C e^{C|p|}D_A$. It applies equally to any finite output truncation. To identify the integral operator with the test formula, the Gaussian reconstruction of a test converges in test topology. Indeed after applying the absolute-value multiplier the Fourier transform still decreases with all derivatives faster than every exponential. In Fourier variables integration by parts in the window coefficient gives bounds $C_{M,n} e^{-M|q|}(1+|Y|)^{-n}$ for all $M,n$, continuously in test seminorms. Individual transported windows cost at most an exponential in $|q|$ times a polynomial in $|Y|$ in each such seminorm. Hence reconstruction converges absolutely there and agrees with the Hilbert identity. We may therefore apply each fixed output map, then take the increasing squared-norm sum.

Translation gives the same bound for a first packet centered anywhere, by shifting both inputs and output unitarily. Finally expand $f$ in ordinary Gaussian packets in its old coordinates. Its coefficient integral against $C e^{C|p|}$ is a continuous test seminorm by the same Fourier estimate. Integration of the packet bounds proves (4) for the large outputs. Section 3 adds the finitely many remaining terms. With a vacuum input the product is scalar multiplication by the normalization of the coefficients. The $J$ identity in (5) proves the transposed estimate. This finishes Theorem 2.

## 7. Operator consequences and the precise gap

Let $\mathcal D=\bigoplus^{\rm alg}_i H_{\nu_i}$. For $f,g\in\mathcal E$ define $L_f y=m(f,y)$, $R_g x=m(x,g)$ on $\mathcal D$ by the estimates just proved. On tests the three-form identities give
$$
 \langle h,m(f,g)\rangle
   =\langle m(\mathsf S f,h),g\rangle
   =\langle m(h,\mathsf S^*g),f\rangle .
$$
For example conjugate the three-form for the middle expression and use reality. For the last one additionally rotate $\Delta^{-1}g$ from the front to the back. By continuity on finite sums of whole summands,
$$
 L_{\mathsf S f}\subset L_f^*,\qquad R_{\mathsf S^*g}\subset R_g^* .
$$
Thus the fields are closable. In particular (6) gives the weak commutation identity
$$
 \langle R_{\mathsf S^*g}x,L_f y\rangle
      =\langle L_{\mathsf S f}x,R_g y\rangle\qquad(x,y\in\mathcal D).
$$
On tests the left side is the sum of $C(\mathsf S x,m_i(f,y),g)$ since $\langle m(x,\mathsf S^*g),h_i\rangle=\langle x,m(h_i,g)\rangle$. The right is the sum of $C(\mathsf S x,f,m_i(y,g))$. The sums coincide by crossing. Pass by approximation to $\mathcal D$. No composition on an unspecified domain is involved.

**An essential norm bound.** For fixed $f\in\mathcal E$, nonvacuum $k$ and any $g\in H_{\nu_k}$, (7) and simultaneous translation imply
$$
        \lim_{R\to\infty}\|L_f\tau_R g\|=\|f\|\,\|g\|.
$$
Indeed this holds on tests by translating the complete product by $+R/2$, and (4) now makes approximation uniform in $R$. As $\tau_R g$ is weakly null, every compact map sends it to zero in norm. Thus the distance of $L_f|_{H_{\nu_k}}$ from the compact operators is at least $\|f\|$.

**Uniqueness if realized.** We recall a short argument to separate this part of the conjecture from existence. Take any realization in the sense of [M, (8.29), (8.35), (8.62)], so the specified three-forms are its correlations in the chosen real embeddings. Identify its GNS space with $K$. Its closed Tomita operator is $J\Delta^{1/2}$ by symmetry and the real embeddings. Its bounded lifts act on tests by the product formula, as is seen by pairing with each test vector using (8.62). Consequently the lifts are uniquely specified as bounded operators on $K$.

Let $N_0$ be the von Neumann algebra generated by those lifts inside the realized algebra $N$. Its vacuum is separating by faithfulness on $N$ and cyclic since $N_0\Omega$ contains $\mathcal E$. The closed Tomita operator for $N_0$ is contained in that for $N$ and agrees on $\mathcal E$, a graph core for $J\Delta^{1/2}$ by finite-copy truncation and compact smooth approximation in the weighted momentum norm. The two closed operators and their modular conjugations therefore coincide. By the [Tomita commutation theorem](https://arxiv.org/abs/2309.16762),
$N_0'=JN_0J\subset JNJ=N'$, so $N_0=N$. Two realizations thus identify with the same algebra and vacuum. Their actions agree by the common implementing direct sum and [M, (8.6)]. This proves uniqueness up to the required isomorphism and uses no classification of invariant forms.

**Open estimate.** The unsolved global bound for fixed $f$ is equivalent to
$$
 \sup_{F\subset I\ {\rm finite}}
 \left\|\big[(L_f|_{H_k})^*(L_f|_{H_l})\big]_{k,l\in F}\right\|<\infty .
$$
Here each entry is a well-defined bounded operator between two Hilbert summands. Its norm is the squared norm on the indicated finite direct sum. The local law controls high output rows for fixed input pairs. It gives no uniform threshold as the input list varies and does not bound these Gram matrices. This is where the present method stops.

## Appendix. Checking the fixed-triple conventions

For completeness we describe how to check the two identities from [M, Lemma 7.23] and the passage from (14) to (9). This also specifies the analytic input separately from the new estimates. The calculation uses the [single-coordinate beta-integral argument in the PC-13574 notes](https://github.com/bochencs/pc13574-quantum-bulk-bispace-reconstruction-slb2r/blob/14a788e53f964b8838311f9315bb70c1ae8b731e/modules/CHIRAL-13574.md). The external integral evaluation used is [H, Corollary 4.6](https://arxiv.org/pdf/math/0607250#page=14). In the convention of §3 it says
$$
 \int\prod_{j=1}^3 S(z+A_j)S(-z+B_j)\,dz
 =\prod_{j,k=1}^3 S(A_j+B_k-ia),\qquad
                   \sum_j(A_j+B_j)=4ia.                          \tag{29}
$$
Initially take lines with all six arguments below pole height $a$. The constant $\sqrt{b/b}$ is one. We give the substitutions since phases in this calculation affect (2).

Put $D_c^0(x)=S(x+c)/S(x-c)$. An immediate degeneration, for $0<\Im c<a$, is
$$
 \int e^{2\pi ikx}D_c^0(x)\,dx=S(2c-ia)D_{ia-c}^0(k).
$$
Use $A=(c,R+l,-R+n), B=(c,-R+l,R+n)$ with $l+n=2ia-c,\ l-n=k\in\mathbb R$. Divide both sides by $e^{2\pi iR(l+n)}$. On the integral side (8) gives the modulation and a uniform bound by a constant times $|D_c^0(x)|$ since $\Im l=\Im n>0$ and $|R+x|+|R-x|\ge2R$. On the right the four mixed entries involving $c$ and the two entries with arguments of size $2R$ supply the removed factor by (8). The other three give the displayed answer. In particular, for $0<\Im s<a$ on the imaginary axis the kernel for $D_s$ at position difference $x_0-z$ of height $-a$ is
$$
          \frac{S(x_0-z-s+2ia)}{S(ia-2s)S(x_0-z+s)}.
$$
This follows by taking $c=ia-s$ and accounting for the exponential in §3.1.

In $D_s(h,C_s(f,g))$, use $x_0,x,y,z$ for the three external positions and the output position of (14). Take $u,v$ real, $s=i\epsilon,\ 0<\epsilon<a/2$, with respective heights $(-3a/4,0,3a/4,a/4)$. Integrate in $z$ using
$$
 \begin{aligned}
 A&=(-x-u/2+v+s/2,\ -y-v/2+s/2+ia,\ -x_0-s),\\
 B&=(x-u/2+s/2+ia,\ y+u-v/2+s/2,\ x_0-s+2ia).
 \end{aligned}
$$
The diagonal factors cancel the ratio of (14) and the constant denominator of the pairing. Entries $12,21$ replace $S(x-y-(u+v)/2-s+ia)$ by $S(x-y-(u+v)/2+s+ia)$. The four remaining arguments give the factors of (9) on the edges from $x_0$, using reflection. All starting inequalities are strict. For absolute integration, group the six factors of (14) in pairs of opposite slopes in $w,d,m$, respectively. Their height sums in these three directions are $a+\epsilon,a+\epsilon,a-\epsilon$. By (8) each gives exponential decrease, as does the pairing kernel with rate $2\pi(a-\epsilon)$. Continue to real $s$ using the allowed lines and the Fourier formula for the pairing, then in the inputs as in §§3–4. This verifies exactly the overlap needed for the large real output. Elsewhere the physical continuation of the three-form is given by (9)–(11), agreeing with the normalized continuation of the product by the nondegenerate pairing.

For cyclicity start at real labels with successive position gaps in height between zero and $a$, their sum between $a$ and $2a$. Move the last position to the front subtracting $2ia$ from it, with the label following it. Reflection of $S$ gives the identical ratio (9). The moved test now has the argument increased by $2ia$, the action of $\Delta^{-1}$. The new gaps still satisfy the stated conditions. Continue by (10).

For reality one needs the sign change of a principal label. In the first slot of (9) insert the Fourier multiplier $S(k-s)/S(k+s)$. Start with $s=-i\epsilon$ for small $\epsilon>0$, $u,v$ real, so its convolution kernel is $D_{ia+s}^0/S(ia+2s)$ by the degeneration above. Use $x_0$ for the new first position, $x,y$ for the second and third, and integrate the old first position by (29) with
$$
 \begin{aligned}
 A&=(-x-(s+u)/2+v+ia,\ -y-(s+v)/2+2ia,\ -x_0+ia+s),\\
 B&=(x-(s+u)/2,\ y-(s+v)/2+u-ia,\ x_0+ia+s).
 \end{aligned}
$$
Both first positions can have the same height with successive gaps $3a/4$. Absolute convergence follows from (11) near real labels and exponential decrease of the convolution kernel. The diagonal after cancelling its last entry against $S(ia+2s)$ supplies
$S(v-u-s)S(u-v-s)=\mathcal N(-s,u,v)/\mathcal N(s,u,v)$
by the gamma quotient in [M, (5.36)]. The off-diagonal factors together with the unchanged second-to-third edge give (9) at $-s$. Thus the inserted multiplier changes $s$ to $-s$ in the normalized tensor. Continue in the Fourier multiplier representation to real $s$, then to physical $u,v$ by (10). The local continuations use fixed strict contours, uniform exponential estimates and the holomorphic choice of roots continued from physical values. Cyclicity gives this calculation in any slot.

Finally conjugating (9) reverses the order and changes each label to $-\bar\nu$ by (8), with the same rule for the conjugated normalization. For an imaginary label ordinary position conjugation is $J$. At a real label the multiplier just proved turns the conjugation into $J$ in the original label. Simultaneous translation by the common half modular power does not change a difference tensor. This yields (5). Trivial slots follow from the pairing, scalar and zero prescriptions directly. No decomposition of a Hilbert tensor product into irreducibles is used.

## Verification scope

The exact-arithmetic checks in `verify_all.py` concern finite algebraic parts of the argument. The analytic estimates, passage to distributions, approximate identity and Hilbert space arguments are proved in the text. In particular a finite truncation of crossing could not certify (2) or (4).
