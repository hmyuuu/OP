# PC-10666 · A consistency test before comparing chaotic histories

**Partial Result.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. What fails, and what the result leaves open

The question asks for a localized state *for which histories can be constructed*. That qualification matters even for a driven Bose–Hubbard dimer. I test two concrete prescriptions in Drummond's [*Time evolution with symmetric stochastic action*](https://arxiv.org/pdf/1910.00001) (D below, equation numbers refer to the arXiv PDF). They need separate tests. Changing variables from independent noises to a path with mixed boundary data can give a **global** determinant different from the product of the one-step factors.

* **Gaussian stochastic equations.** In D (3.12)–(3.13), use the independent Gaussian white noises specified there, in the logarithmic diffusion coordinates of D (2.45)–(2.51). Even allowing the boundary data to depend arbitrarily on them, there is a necessary pulse-strength bound. For two sites at fixed particle number \(N\) it is \(K\le 4+o(1)\) in the normalization below, uniformly over the incoming state. The constant 4 is sharp for the limiting radial Gaussian consistency test at the localized packet. For \(K=64,\ N=4096\), at least one of the two endpoint total-intensity laws must miss its Husimi law by **more than \(1/20\)** in total variation. This applies on a pulse *after* spreading too.
* **Positive product action.** For an isolated interaction interval and any strength \(K>0\), no positive mixture over the two mixed inputs of D (3.27)–(3.34) reproduces the stationary single-site radial law with finite log moment. In fact its interior mean log radius lies strictly **above** its endpoint chord. The Gaussian-noise solution with fixed inputs instead has a second moment strictly **below** its chord. The action calculation includes mesh limits and allows normalization at fixed inputs.
* **Longer paths.** Restricting a global action to one pulse need not give a mixture of mixed-input propagators for that pulse. There is a separate local obstruction for the pure packet here, using interior zeros of the joint Husimi function. It allows arbitrary exterior weighting through the *full* pulse endpoints. Both the isolated and the explicitly monitored models fail these tests.
* The comparison is nontrivial dynamically. The classical sphere map contains a full shift on seven symbols. A particular fixed-\(N\) packet near a hyperbolic fixed point spreads in one cycle into two ranges separated by a unit of normalized imbalance, with probability at least \(1/10\) each. A final conditional estimate gives the path accuracy that small residuals would imply, starting even from a spread packet.

These are obstructions to simultaneously imposing the indicated path law and the Husimi marginals. They do **not** exhibit nonclassical paths with those marginals. They do not rule out different diffusion coordinates, boundary prescriptions that change the noise or bulk action law, or other models. There is no general solution here for the constructible-state case of the question.

## 2. Bosons, monitoring and the logarithmic coordinates

Set \(\hbar=1\). One cycle starts with a unit-duration pulse
\[
 H=\frac{1}{2N}\, n^{\mathsf T}G n,\qquad n_j=a_j^\dagger a_j.
\]
The isolated system has two sites with \(n_1+n_2=N\) and \(G=K I_2,\ K>0\). This is the on-site Bose–Hubbard interaction up to a common frequency. Follow it by a passive rotation \(e^{-i\pi J_x/2}\) with \(J_+=a_1^\dagger a_2=J_x+iJ_y,\ 2J_z=n_1-n_2\). The rotation is a finite hopping pulse and transports \(Q\) deterministically.

For monitoring, add a fresh coherent bosonic meter \(|\sqrt N\rangle\) for each site on each pulse. On each site–meter pair take
\[
 G_{\rm pair}=\begin{pmatrix}K&1\\1&-K\end{pmatrix}.
\]
All terms commute. The meter self-interaction can be undone locally for readout. The negative coefficient poses no evolution problem, since the Hamiltonian is real diagonal on the number basis. With occupation \(m\) the decoded meter is \(|\sqrt N e^{-im/N}\rangle\). Its coherent-state readout has Gaussian density \(\pi^{-1}e^{-|\beta-\sqrt N e^{-im/N}|^2}\). Means for fractions separated by \(b\in[0,1]\) have distance \(2\sqrt N\sin(b/2)\). Tracing both meters multiplies the system's \((m,m')\) coherence in the \(n_1\) basis by
\[
 D_{m-m'}=\exp\{2N[\cos((m-m')/N)-1]\}.
\]
Indeed the two coherent-state overlaps have opposite phases. This is a nondemolition monitor of the **site occupations** during the interaction, with a record resolving fixed differences of fractions in the large-\(N\) limit. It does not measure both field quadratures. Keeping the meters quantum-mechanically in the calculation preserves the traceless structure. The classical meter intensities equal to \(N\) add only a common system phase.

### 2.1 Exact \(Q\) equation

Use the full bosonic Husimi density \(Q(\alpha)=\pi^{-M}\langle\alpha|\rho|\alpha\rangle\) relative to complex Lebesgue measure, including any meters. Use \(u_j=\log|\alpha_j|,\ \theta_j=\arg\alpha_j,\ s_j=e^{2u_j}\). Densities in \((u,\theta)\) include \(\prod s_j\). Lift each angle continuously over a pulse. For a matrix unit \(|m\rangle\langle n|\) its density is proportional to
\[
 e^{-\sum s_j+(m+n+2\mathbf1)\cdot u+i(n-m)\cdot\theta}.
\]
Its time multiplier has logarithmic derivative \(i(n-m)^{\mathsf T}G(n+m)/(2N)\). Thus the real density \(P\) evolves by
\[
 \partial_tP=-\nabla_\theta\cdot[(G/N)(\mathbf1-s)P]
 +\frac{1}{2N}\sum_{jk}G_{jk}\partial_{\theta_j}\partial_{u_k}P . \tag{1}
\]
This derivation gives the ordering correction as well as the sign. The number-basis calculation is finite for the system, and converges with its derivatives locally for the coherent probes by the factorial series. More generally the radial joint law is invariant for *any* incoming state, simply by integration over all angles, which retains just the conserved diagonal.

In both cases \(G^2=\lambda^2 I\), with \(\lambda=K\) or \(\sqrt{K^2+1}\), respectively. Write \(O=G/\lambda,\ v=O\theta,\ g=\lambda/N,\ d=g/2\). This orthogonal change on the lift leaves independent coordinate pairs in the differential operator. For one pair,
\[
 f(u)=g(1-e^{2u}),\quad x=(u+v)/\sqrt2,\quad y=(u-v)/\sqrt2.
\]
The drift in \((u,v)\) is \((0,f)\), and the diffusion tensor there has off-diagonals \(d\) and zero diagonal. In \((x,y)\) its diagonal is \((d,-d)\). In the convention of D (3.1)–(3.2), both directional drifts \(a^x,a^y\) equal \(f/\sqrt2\), since \(y\) runs backwards. This is an orthogonal diagonalization of the log-space tensor. Angle periods on the lift form the transformed lattice. A change of lift does not affect \(u\). Fixed mixed inputs below are on this lift, allowing positive mixtures over lifted values. Imposing an additional selection on the entire winding path could change the prescription.

### 2.2 Noises and actions being tested

Fix a pulse of length \(T\) (usually 1). In the Gaussian prescription the two equations for each pair are
\[
 x_t=x_0+\int_0^t f(u_r)/\sqrt2\,dr+X_t,\qquad
 y_t=y_T+\int_t^T f(u_r)/\sqrt2\,dr+Y_T-Y_t .
\]
Here \(X,Y\) and the corresponding noises at other sites are independent Brownian motions of variance rate \(d\). Put \(B=(X-Y)/\sqrt2,\ W=(X+Y)/\sqrt2\). Then
\[
 u_t=u_0+B_t,\qquad v_t=v_0+\int_0^t f(u_r)\,dr+W_t. \tag{2}
\]
In particular the radial displacement law is specified **without** assuming independence from \(u_0\). Section 3 needs only the joint law of the site displacements on a single pulse.

The second prescription multiplies the one-step Gaussian factors for the residuals in \(x,y\) and the local normalization factors, with the mixed inputs \(x_0,y_T\) fixed and all remaining coordinates integrated. D (3.19)–(3.21) give the three evaluation conventions. The midpoint action of D (3.33) has the additional weight
\[
 \exp\left[-\tfrac12\int_0^T(\partial_x a^x+\partial_y a^y)\,dr\right]
 =e^H,\qquad H=g\int_0^T e^{2u_r}\,dr. \tag{3}
\]
Here the derivatives are of the *directional* drifts, so their sum is \(f'\). Section 5 treats this action by explicit finite meshes. We use continuous finite log paths and, for a mesh construction, weak limits on that path space. Nonexistence of a normalized limit would itself fail to provide such histories.

## 3. A state-independent bound, even with feedback

For a system in the \(N\)-particle sector on \(p\) sites, the total Husimi intensity \(S=\sum_{j=1}^p s_j\) has law \(\Gamma(N+p,1)\) (shape, rate), independent of state. Integrate out the meters and angles. Conditional on occupations the \(s_j\) are independent \(\Gamma(n_j+1,1)\), so the sum law follows by multiplication of Laplace transforms. This also proves independence of \(S\) from the angular direction of \(\alpha\) by homogeneity, though only its marginal is needed.

Suppose the site displacements of \(u\) are independent centered normals with variance \(\lambda/(2N)\) over a unit pulse. Let \(M=N+p,\ a>0,\ t=a/\sqrt N\), and let \(\overline\Phi\) be the standard normal upper tail. With probability
\[
 2\overline\Phi(a\sqrt{2/\lambda})^p \tag{4}
\]
all displacements exceed \(t\), or all are below \(-t\). On these events \(S_1/S_0>e^{2t}\) or \(S_1/S_0<e^{-2t}\). Thus at least one endpoint is outside \([M e^{-t},M e^t]\), irrespective of all noise–input correlations. If \(\epsilon_i\) is the total variation distance (supremum over events) of the actual \(S_i\) law from its target, then
\[
 \epsilon_0+\epsilon_1\ \ge\
 2\overline\Phi(a\sqrt{2/\lambda})^p
 -2\sum_{\pm}\exp\{-M(e^{\pm t}-1\mp t)\}. \tag{5}
\]
Indeed the gamma moment generating function is \((1-z)^{-M}\). Applying the exponential Markov inequality with \(z=1-e^{\mp t}\) gives the two terms for one endpoint.

**Finite certificate.** Take \(p=2,\ N\ge4096,\ \lambda\ge64,\ a=3\). Since \(\pi>3\), the tail in (4) is at least \(1/2-3/\sqrt{192}>7/25\), by bounding the Gaussian density by its value at zero. Each exponent magnitude on the right of (5) is at least \(9(1/2-1/128)\) by Taylor's inequality and \(t\le 3/64\). The exponential of this lower bound exceeds 80 by the partial series through degree 10. Therefore
\[
 \max_i\epsilon_i > (7/25)^2-2/80>1/20. \tag{6}
\]
The test uses total intensity on the scale of its intrinsic fluctuations. This is a mismatch of the required \(Q\) law, not a claim of macroscopically visible trajectory error.

**Asymptotic threshold.** For fixed \(p\), any sequence with endpoint errors tending to zero must have \(\limsup\lambda\le 2p\). Otherwise use a subsequence with \(\lambda\ge L>2p\) and fix \(a\) first. The negative term in (5) tends in magnitude to \(4e^{-a^2/2}\). The positive term is at least \(2\overline\Phi(a\sqrt{2/L})^p\). Integrating the normal density on \([z,z+1]\) bounds the tail from below by \(e^{-(z+1)^2/2}/\sqrt{2\pi}\). Hence the positive term dominates for sufficiently large fixed \(a\), since \(p/L<1/2\). This proves the claim. For other pulse lengths replace \(\lambda\) by \(\lambda T\).

### 3.1 Why the constant cannot be lowered by the limiting radial Gaussian test alone

For two sites use the packet with all \(N\) bosons in the symmetric orbital. Under \(Q\), \(A=(\alpha_1+\alpha_2)/\sqrt2\) has uniform angle and \(|A|^2\sim\Gamma(N+1,1)\), while \(C=(\alpha_1-\alpha_2)/\sqrt2\) is independent with density \(e^{-|C|^2}/\pi\). At every time during the twist the radial law equals its initial value. The vector \(L_j=\sqrt N\log(s_j/(N/2))\) converges in law to
\[
 (Z+Z',Z-Z'),\quad Z\sim{\cal N}(0,1),\quad Z'\sim{\cal N}(0,2)
\]
independently in the two generating variables. Indeed \((|A|^2-N)/\sqrt N\) obeys the ordinary central limit theorem for a sum of exponentials, \(2\Re(e^{-i\arg A} C)\) has the second law independently, and expanding \(|A\pm C|^2/N\) and then the log gives the assertion.

The covariance \(\Sigma=\left(\begin{smallmatrix}3&-1\\-1&3\end{smallmatrix}\right)\) has eigenvalues \(2,4\). Equation (2) requires increments in \(L\) of covariance \(2\lambda t I\). A unit common-direction projection of the endpoint difference has variance at most \(4\cdot2\) by Cauchy–Schwarz. Conversely, if \(\lambda\le4\), take a vector Brownian motion \(F\) of rate \(2\lambda I\) and an independent centered Gaussian \(R\) of covariance \(\Sigma-\lambda I/2\). Then
\[
 L_t=R+F_t-F_1/2,\qquad 0\le t\le1,
\]
has the target Gaussian marginal at every time and exactly the required increments. This establishes sharpness only for this limiting radial problem, allowing anticipative inputs. It does not produce phases or finite-\(N\) quantum histories.

## 4. A bounded chaotic dimer with verified spreading

### 4.1 Classical map

Use the unit spin coordinates
\[
 (X,Y,Z)=\frac{(2\Re(\bar\alpha_1\alpha_2),\,2\Im(\bar\alpha_1\alpha_2),\,s_1-s_2)}{s_1+s_2}.
\]
The classical field has \(S=N\). The on-site phase shifts \(-K s_j/N\) give a twist by \(KZ\) about the \(Z\) axis. The hopping rotates by \(\pi/2\) about \(X\). The map is
\[
 (X',Y',Z')=(X\cos KZ-Y\sin KZ,\ -Z,\ X\sin KZ+Y\cos KZ).
\]
Both factors are invertible and preserve the sphere. The fixed point \((1,0,0)\) has tangent matrix \(\left(\begin{smallmatrix}0&-1\\1&K\end{smallmatrix}\right)\) on \((Y,Z)\), so is hyperbolic for \(K>2\).

Here is a direct chaos certificate for every \(K\ge64\). For any bi-infinite sequence \(k_j\in\{-3,-2,\ldots,3\}\), solve on the closed sup-norm ball \(|z_j|\le1/2\)
\[
 z_j=\frac{2\pi k_j+
  \arcsin(z_{j-1}/\sqrt{1-z_j^2})+
  \arcsin(z_{j+1}/\sqrt{1-z_j^2})}{K}. \tag{7}
\]
The arguments have modulus at most \(1/\sqrt3\). The numerator has modulus at most \(7\pi<28\). Each arcsine has derivative in its neighbor bounded by \(\sqrt2\), and in the central variable by \(\sqrt2/3\), by direct differentiation. Hence the Lipschitz constant of the right side is at most \(8\sqrt2/(3K)<1/16\). Iteration gives a unique fixed point. The elementary bounds \(3<\pi<4\) follow from the inscribed regular hexagon and circumscribed square of the unit circle.

Set \(Y_j=-z_{j-1},\ Z_j=z_j,\ X_j=\sqrt{1-z_{j-1}^2-z_j^2}\). The pre-twist azimuth is minus the first arcsine. After the twist it equals the second modulo \(2\pi\), with positive cosine. This proves the orbit relation including the sign of \(X_{j+1}\). The point at time zero determines its whole orbit and hence all labels by (7). For continuity, the \(m\)-th iterate from the zero sequence depends at each index only on a finite label window, and convergence is uniform in the labels. The coding is thus a continuous injection from a compact product into the sphere, a homeomorphism onto its image, intertwining the shift and the map. The all-zero code gives the packet center. This proves bounded topological chaos, without making a claim about the measure of a chaotic sea.

### 4.2 Quantum packet

Take
\[
 |\psi_0\rangle=\frac{[(a_1^\dagger+a_2^\dagger)/\sqrt2]^N}{\sqrt{N!}}|0\rangle .
\]
Its normalized spin direction under \(Q\) has density \((N+1)((1+X)/2)^N\) against uniform probability on the sphere. Indeed the squared overlap supplies the \(N\)-th power in the symmetric orbital and the invariant complex Gaussian has uniform spin direction (the two intensities are independent exponentials and the relative angle is uniform). Hence \(\mathbb E(1-X)=2/(N+2)\). Localization here is in occupation fractions and relative phase. The common phase is free in a fixed-number state.

For a concrete case fix \(K=64,\ N=4096\). The calculation also works for \(K=\sqrt N,\ N\ge4096\), a family of different drives. It makes no inference of one-cycle spreading for fixed \(K\) as \(N\) tends to infinity.

During the first pulse the system-only twisting unitary, up to a scalar, is \(e^{-i K J_z^2/N}\). The spin is \(J=N/2\), and \(\langle J_z^2\rangle=N/4\) by the balanced binomial. After twisting, before rotation,
\[
 \langle J_+^2\rangle=\frac{N(N-1)}4
       \cos(2K/N)^{N-2} D_2, \tag{8}
\]
where \(D_2=1\) in isolation. To see this, in the sum connecting \(m\) to \(m+2\) site-1 bosons, the two binomial amplitudes times the ladder matrix element give \(2^{-N}N(N-1){N-2\choose m}\). The phase is \(e^{i(4K/N)(m-(N-2)/2)}\), and the probes multiply every term by the same real \(D_2\). Now \(2J_y^2=J(J+1)-J_z^2-(J_+^2+J_-^2)/2\) within the spin sector. Rotation takes \(J_y\) into the measured \(J_z\). The resulting occupation-difference square has mean
\[
 V=\langle(n_1-n_2)^2\rangle
 =\tfrac N2[N+1-(N-1)\cos(2K/N)^{N-2}D_2].
\]
The elementary bound \(\cos r\le e^{-r^2/2}\) for \(0\le r<\pi/2\) follows by integrating \(\tan r\ge r\). Thus the cosine power is at most \(e^{-2(N-2)/N}<1/7\) by the exponential series. In particular \(V>3N^2/7\).

For the actual Husimi imbalance \(Z\), angular integration gives \(s_1/S\) conditional on occupation \(m\) distributed as \(\mathrm{Beta}(m+1,N-m+1)\) by the independent gamma representation. Its elementary second moment gives
\[
 \mathbb E Z^2=\frac{V+N+2}{(N+2)(N+3)}>2/5.
\]
The distribution is symmetric under site exchange, including exchange of the identical probes. Since \(|Z|\le1\), bounding its square by \(1/4\) inside and 1 outside implies
\[
 \Pr(Z\ge 1/2)>1/10,\qquad \Pr(Z\le-1/2)>1/10 . \tag{9}
\]
The same argument applies directly to the projective occupation fraction difference using \(V/N^2\). Thus the second twist occurs after macroscopic spreading in either experiment. Inequality (6) applies on that very twist, regardless of entanglement with past probes.

## 5. The mixed-input propagator test at every positive strength

For this section a *single* interaction pulse is the entire propagation interval, with inputs fixed as in D (3.6)–(3.11). Any distribution of the pair of inputs is allowed, including correlated ones. We work with one \((u,v)\) pair, since both the transformed drift and the conditional product actions factorize over pairs. Denote the fixed numbers by \(a=\sqrt2 x_0,\ b=\sqrt2 y_T\), so \(u_0+v_0=a,\ u_T-v_T=b\).

### 5.1 Solving the noise equations

For given Brownian paths (2) implies
\[
 2u_0+H=C,\qquad C=a+b+gT-B_T+W_T,\qquad
 H=g e^{2u_0}I,\qquad I=\int_0^T e^{2B_r}\,dr .
\]
The left side is strictly increasing from minus to plus infinity in \(u_0\). Equivalently
\[
 H e^H=g e^C I,\qquad u_0=(C-H)/2 . \tag{10}
\]
Thus the fixed-input noise solution exists uniquely. This by itself does not ensure the correct marginals. All variables here have finite polynomial moments for fixed inputs, since \(H\le g e^C I\) and the Brownian supremum has Gaussian tails (reflection and a union bound).

For \(0<t<T\) write \(q=t/T,\ Z_*=B_t-qB_T\). This centered Gaussian has variance \(d t(1-q)>0\). Resolve
\[
 B_r=(r/T)B_T+c_r Z_*+R_r,\quad
 c_r=\frac{\min(r,t)-rt/T}{t(1-q)} .
\]
The Gaussian remainder is independent of \(Z_*\), as are \(B_T,W\), jointly, by zero covariance. Moreover \(c_r>0\) in the open interval. Holding the remaining variables fixed, \(H\) increases strictly with \(Z_*\) by (10). For an integrable increasing function of a centered Gaussian, its covariance with that Gaussian is positive if strictly increasing and the product is integrable. This follows by taking half the expected product of differences of two independent copies.

For the Gaussian-noise solution, \(u_0\) consequently decreases with \(Z_*\). From (2) and \(\mathbb E B_t^2=q\,\mathbb E B_T^2\),
\[
 \mathbb E[u_t^2-(1-q)u_0^2-q u_T^2]
   =2\mathbb E[u_0 Z_*]<0 . \tag{11}
\]
In particular, even at arbitrarily small \(gT>0\), fixed-input Gaussian propagation and its positive mixtures cannot have stationary radial laws with finite second log moment. This test assumes the Gaussian noise law **conditional** on the fixed inputs. The longer-pulse test (5) needed only the unconditional law.

### 5.2 Exact change of variables for the product action

Take a uniform partition with step \(h=T/n\). In the midpoint prescription use \(\bar u_i=(u_{i-1}+u_i)/2\). The two Gaussian residuals in directional coordinates rotate to
\[
 \Delta B_i=\Delta u_i,\qquad \Delta W_i=\Delta v_i-h f(\bar u_i).
\]
Let \(H_n=gh\sum_i e^{2\bar u_i}\). Equations (10) hold exactly with midpoint sums and \(I_n=h\sum e^{B_{i-1}+B_i}\). The absolute Jacobian from all free path coordinates to the residuals is
\[
 J_n=1+H_n. \tag{12}
\]
Indeed with zero drift the free \(x_1,\dots,x_n,y_0,\dots,y_{n-1}\) go to forward and backward differences with absolute determinant one, followed by an orthogonal map. Keep all \(\Delta B\) and write \(p_i=\Delta v_i\). Then \(2u_0=a+b-B_T+\sum p_i\). At fixed \(\Delta B\), every \(\bar u_i\) has derivative \(1/2\) with respect to every \(p_j\). Hence the remaining matrix is the identity plus the column \((gh e^{2\bar u_i})_i\) times the row of ones, with determinant (12). The unique inverse follows from (10).

By contrast the **one-step** determinant at fixed local inputs is \(1+gh e^{2\bar u_i}\). These determinants multiply to a weight whose limit is \(e^H\), also obtained directly from (3). Thus relative to independent Gaussian increments the midpoint path product has weight
\[
 w_n=\frac{\exp(H_n)}{1+H_n}
 \quad\text{or}\quad
 \frac{\prod_i(1+gh e^{2\bar u_i})}{1+H_n},
 \qquad
 w(H)=\lim w_n=\frac{e^H}{1+H}. \tag{13}
\]
Using the separate diagonal derivative factors to first order in D (3.24) gives the same limit, since \((1+gh e^{2\bar u_i}/2)^2\) agrees to first order and is bounded by the exponential. For a Brownian coupling of all meshes, uniform continuity gives path convergence via (10). Domination follows from
\[
 w_n\le e^{H_n}\le 1+H_ne^{H_n}
 \le 1+gT\exp(C+2\sup B).
\]
This also controls fixed-input moments with extra polynomial factors. Consequently the action law after normalization is exactly the solution (10) tilted by \(w(H)/\mathbb E w(H)\). The raw limiting mass \(\mathbb E w(H)\) exceeds 1 since \(H>0\). The distinction between a conditional simulation and a product action persists in the continuum.

The function \(w\) is strictly increasing for \(H>0\), with derivative \(He^H/(1+H)^2\). The same Gaussian conditioning now gives
\[
 \mathbb E_{\rm act}[u_t-(1-q)u_0-q u_T]
 =\frac{\mathbb E[Z_*w(H)]}{\mathbb E w(H)}>0 . \tag{14}
\]
Every positive mixture with the required finite absolute first moments retains the strict sign. Equation (1) instead requires this difference to vanish since the radial density is stationary. In particular no such input mixture gives the prescribed Husimi marginals. Even an input-dependent scalar correction of the normalization cannot fix this. For a fixed number sector the log moments exist by the gamma laws. The same reasoning covers the coherent probes, or just the system coordinates in the joint calculation.

### 5.3 Other time slicings and localization

Here we justify the limit statement for the local product forms I and II in D (3.19)–(3.20), including the one used in the propagator argument in D §IV. The justification also supplies a useful uniform estimate for paths with both endpoints specified.

On fixing **full** endpoints in \(u,v\), divide each product by the zero-drift product. Integration against the latter is the endpoint heat kernel times expectation over independent Gaussian bridges of variance rate \(d\). Set \(U_i=\Delta u_i,\ V_i=\Delta v_i,\ F_i=f(\bar u_i)\). The midpoint log likelihood ratio is
\[
 \sum_i \left[V_i F_i/d-hF_i^2/(2d)-h f'(\bar u_i)/2\right]. \tag{15}
\]
For I the directional drifts both use \(f(\bar u_i-V_i/2)\). For II the two rotated residuals are
\[
 U_i+\tfrac h2(f(u_i)-f(u_{i-1})),\qquad
 V_i-\tfrac h2(f(u_i)+f(u_{i-1})).
\]
Expanding the Gaussian squares, the log ratios on a fixed bounded path box are given by (15) with the last term replaced respectively by
\[
 -f'(\bar u_i)V_i^2/(2d),\qquad -f'(\bar u_i)U_i^2/(2d),
\]
up to a total absolute remainder bounded by a box-dependent constant times
\(\sum_i[(|U_i|+|V_i|)^3+h(|U_i|+|V_i|)+h^2]\).
The remainders tend to zero in probability. Weighted quadratic variations converge to \(d\int f'(u_r)\,dr\). For detail, write each bridge as an ordinary Brownian motion plus a random linear term. The latter has vanishing sum of squared increments, while the Brownian squared increments on each fixed subinterval have variance sum \(2d^2\sum h^2\) tending to zero. Approximation of the continuous weight by coarse step values gives the assertion without any adaptedness assumption. The midpoint sum \(\sum V_iF_i\) converges in probability as well, by conditioning on the entire \(u\) bridge and approximating a continuous integrand against an independent Brownian motion plus a linear term.

For clarity, these local limits hold also under integration. On bounded path boxes the absolute log ratios are at most
\[
 C_0\big(1+\textstyle\sum_i(U_i^2+V_i^2)\big)
   +|\textstyle\sum_i V_i \widetilde F_i|/d \tag{16}
\]
where \(\widetilde F_i\) clips \(F_i\) outside the box and \(C_0\) is independent of the fine mesh. This follows by the mean value bound on the same expansions. For endpoints in a compact set the last sum, conditionally on \(u\), is Gaussian with uniformly bounded mean and variance. A bridge increment vector is a deterministic linear interpolation increment plus the orthogonal projection of independent variance-\(dh\) increments off the constant vector. The exponential moments at any fixed positive coefficient of its squared norm are uniformly bounded on sufficiently fine meshes by the Gaussian formula \((1-2c d h)^{-n/2}\) times a bounded deterministic factor. Cauchy–Schwarz gives uniform integrability of both signs of the exponential in (16) on the box. All these estimates allow a finite number of independent coordinate pairs.

For fixed mixed inputs the remaining endpoint integrations on a bounded path box are over bounded sets with the same constant changes of measure for all three products. Thus unnormalized expectations of bounded continuous functionals cut off continuously in the sup norm agree in the limit, by the bridge calculation and dominated convergence in the endpoints. For midpoint they have the finite measure identified in (13). If normalized I or II products have a weak probability limit on continuous finite paths, take a nonnegative continuous cutoff with positive limiting probability. Its unnormalized midpoint limit can also be made positive by choosing the box large enough. Their ratio fixes the limiting normalization. Exhaustion by such cutoffs shows the probability limit must be precisely the normalized midpoint law. This argument does not assume tightness of a discretization that might lose mass at infinity. If there is no such limit it supplies no continuous path law of the specified kind.

The contradiction with radial stationarity directly tests the proposed equivalence in D §IV under these hypotheses. In particular, pointwise one-step normalization is insufficient for a mixed-boundary path integral. The explicit global factor in (12) and the marginal tests avoid needing to assume the equivalence at any step.

## 6. An interior obstruction for a global product action

A global product action may induce additional weights on both full endpoints of the first pulse. Here we only require that inside the pulse its bulk weight is the local Gaussian product above. The external weight may be a nonnegative measure on endpoint pairs, arbitrary and even mesh-dependent. Take any normalized weak limit on continuous lifted paths. We show that at each strict interior time its density, if continuous in physical coordinates, must be **positive everywhere away from the coordinate axes**. This will contradict the joint \(Q\) law for the packet of §4.

To prove this, fix an interior time \(t\), sampling at a nearest mesh node. For fixed endpoints denote the zero-drift Gaussian bridge probability by \(P_b\), and the likelihood ratio on the pulse by \(L_n\). Let \(A_R\) denote staying in a closed coordinate box of radius \(R\) in sup norm. The upper estimate of §5.3 gives
\[
 E_b[L_n\,1_{A_R}]\le C_R
\]
uniformly for endpoints in that box and sufficiently fine meshes. Let \(D_0\) be any compact box of prospective interior positions in the lift. For the same endpoints there is also a uniform lower bound
\[
 E_b[L_n\,1_{\{\phi_t\in D\}}]\ \ge\ c_{R,D_0}\,|D|,\qquad D\subset D_0, \tag{17}
\]
where \(\phi_t\) denotes the node value and \(|D|\) is Lebesgue volume. Indeed its bridge Gaussian density has a positive uniform lower bound on \(D_0\) since both subinterval lengths stay bounded away from zero. Condition on this node value. The two resulting bridges have all endpoints in a common compact set. Choose a larger box \(A_{R'}\) with conditional probability at least \(1/2\), uniformly, using the Brownian representation of each bridge and the supremum bound. By (16) on the two segments, \(E_b[L_n^{-1}1_{A_{R'}}\mid\phi_t]\) is uniformly bounded. Cauchy–Schwarz bounds the conditional expectation of \(L_n 1_{A_{R'}}\) from below by the squared box probability divided by that upper bound. This proves (17).

Some fixed box \(A_R\) has probability bounded away from zero along the converging normalized measures, by taking an open smaller box of positive limiting probability. Integrate the upper estimate and (17) against the *same* exterior endpoint measure times the free heat kernel, restricted to endpoints in the box of radius \(R\). The mass of that endpoint measure after dividing by the path normalization is at least \(\Pr(A_R)/C_R\). Hence every interior marginal dominates a fixed positive multiple of Lebesgue measure on \(D_0\) for all sufficiently fine meshes. This passes to the limit by testing nonnegative continuous functions supported in the box interior, since the nearest-node evaluations converge under uniform path convergence. Smooth local changes of coordinates and projection from any one lift preserve local lower bounds away from zero radii. The proof covers the usual continuum action defined directly by Gaussian bridges too, by the same estimates. It uses no assumption that the two directional inputs at an interior cut remain independent of the rest of a history.

Now consider the **first** pulse of the entire experiment. In the isolated case, after removing the nonvanishing coherent-state Gaussian, the overlap at any interior time is a homogeneous polynomial in \(\bar\alpha_1,\bar\alpha_2\) of degree \(N\). Both extreme coefficients remain nonzero since the twist changes only number phases. Set \(\bar\alpha_2=1\). By the fundamental theorem of algebra there is a finite nonzero root in \(\bar\alpha_1\). In the monitored case use the joint pure state and fix both meter amplitudes first. Each extreme coefficient is continuous in the meter variables and nonzero at zero meters, since the vacuum term of each coherent probe is nonzero and only picks up a phase. Choose sufficiently small **nonzero** meter amplitudes to keep both coefficients nonzero. The same polynomial argument applies. Idle future probes factor out. The continuous joint \(Q\) density vanishes at this point. This conflicts with the neighborhood lower bound, even if equality of densities is required only almost everywhere.

Thus even an action on a longer interval with exterior weighting through the endpoints cannot describe the entire preparation-to-observation history here. This argument requires the joint system–meter \(Q\) for the monitored model, as appropriate to a bosonic dilation. It does not assert that the reduced density alone has nodes, or that all nonnegative path laws must have strictly positive marginals.

## 7. What a small-residual hypothesis would buy after spreading

For comparison there is a pathwise sufficient condition that does not use a narrow packet. Consider an isolated dimer on any block of \(J\) cycles starting at any chosen stroboscopic time. Use scaled coordinates \(z=\alpha/\sqrt N\). On each unit interaction pulse suppose that for every site, relative to its own starting value, the log-radius and angle obey
\[
 u_t-u_0=b_t,\quad
 \theta_t-\theta_0=K t/N-K\int_0^t |z_j(r)|^2\,dr+w_t,\qquad
 \sup_t\max(|b_t|,|w_t|)\le\delta .
\]
Assume exact passive rotations and starting norms at most \(R\) at every pulse. Let the classical reference start at the actual block-start point and use the same field scale, with twist \(z_j\mapsto z_j e^{-iK |z_j|^2t}\). Its norm is constant. The Euclidean error anywhere through the block is bounded by
\[
 A\sum_{\ell=0}^{J-1}(1+2KR^2)^\ell,\qquad
 A=R\big[e^\delta-1+\delta+K/N+KR^2(e^{2\delta}-1)\big]. \tag{18}
\]
Indeed each modulus changes by a factor in \([e^{-\delta},e^\delta]\). The phase error relative to the classical step from the same point is bounded by the last three terms inside the brackets, using the integrated intensity. Use \(|e^{ia}-e^{ib}|\le|a-b|\) and sum in Euclidean norm. On the radius-\(R\) ball the classical step is Lipschitz with constant \(1+2KR^2\), by the difference-of-squares bound on each component. Rotations are isometries. Iteration proves (18), including intermediate times. Site intensity errors are at most \((1+e^\delta)R\) times this bound.

If one only posits the Gaussian residual law (2), the probability of a residual failure over the block is at most \(16J e^{-N\delta^2/K}\) by reflection for each sign and a union bound over four real noises per cycle. With the \(Q\) marginals the norm restriction would cost at most \(J\Pr(\Gamma(N+2,1)>NR^2)\). For fixed \(K,\ R>1,\ \delta=N^{-1/4}\) and \(J=o(\log N)\) both bounds vanish and so does (18), by the exponential gamma bound and the geometric sum. No cross-cycle independence is required. This implication is conditional. In particular §3 forbids using its two probabilistic hypotheses together in the strong-drive example. The deterministic estimate can also test modified constructions if their residuals can be controlled separately. It compares to a classical orbit initialized at the comparison time, not to a unique orbit through the original preparation center.

## 8. Scope, sources and reproducibility

* [PC-10666, canonical page](https://openrsi.foundation/openrsi-physics/commons/p/PC-010666/) gives the comparison and the existence proviso. [B. Park, Synthese (2026)](https://link.springer.com/article/10.1007/s11229-026-05604-y), note 22, poses the interpretive comparison. See also the [author manuscript](https://philsci-archive.pitt.edu/29233/1/ParkQuantumChaos.pdf), p. 24.
* [P. D. Drummond, Phys. Rev. Research **3**, 013240 (2021)](https://doi.org/10.1103/PhysRevResearch.3.013240), [arXiv text](https://arxiv.org/pdf/1910.00001), §§II–IV, is the source of the specific logarithmic construction, time-symmetric propagator, noise and action prescriptions tested here. In particular see (3.1)–(3.2), (3.6)–(3.13), (3.19)–(3.34) and (4.1)–(4.8). The distinction between nonlocal and conditional boundaries is also discussed near the end of that paper.
* [M. D. Reid and P. D. Drummond, Phys. Rev. A **113**, 012210 (2026)](https://journals.aps.org/pra/abstract/10.1103/qdyg-2nv4), §§II–IV and Appendix A, treats amplification and conditional forward–backward dynamics. The nonlinear interaction here couples the directional drifts. No result about the validity of their amplifier example follows from these countertests.
* In the public [Physics Commons repository](https://github.com/OpenRSI-Foundation/physics-commons), the inspected main tree at [1216d71](https://github.com/OpenRSI-Foundation/physics-commons/tree/1216d71f2cef8c1e9ebf1ddbc48d846e19b23832) contained the problem index and no solution directory. Searches of issue and pull-request titles, bodies and comments for [the short ID](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-10666%22+in%3Atitle%2Cbody%2Ccomments) and [the padded ID](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-010666%22+in%3Atitle%2Cbody%2Ccomments) returned no exact matches during the check. This is a snapshot of public indexed submissions.

Run `python3 verify_all.py` offline. The verifier checks finite algebra, certificates for inequalities, Gaussian covariance identities, the finite spin calculation and deliberately corrupted variants. The probability, continuum and topological arguments are analytic proofs above, not inferences from a finite simulation. The open part is to provide a compatible history construction for bounded chaotic motion and perform the two trajectory comparisons under that law. In particular failure of these constructions is not evidence that monitoring is necessary or sufficient for classical histories.
