# Photon lattice sampling and the Planck-subtracted trace

**PC-595 · Proposed Full Solution by counterexample to the stated conjecture**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results and scope

Write $g=\sqrt\alpha$, $h=2\pi/L$, and
$$
 R_{K,L}(\chi,g)=\frac{\operatorname{Tr}\exp(-\beta H_{K,L})}
                        {\operatorname{Tr}\exp(-\beta H_{f,L})}.
$$
The quantity in the inner limit of the [public problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-000595/) is $\log R_{K,L}$. We use the three-component field, Dirichlet particles, statistics, masses and charges of that problem. We have $K$ nuclei and $N=ZK$ electrons in a centered cube of volume $K/\rho_{\rm nuc}$ inside a periodic photon cube of side $L$. Electrons have Pauli factor 2, and nuclei have no magnetic moment. In particular the cutoff is evaluated **pointwise** on the lattice. There is no stated monotonicity, continuity or Riemann integrability hypothesis.

**Theorem A.** There is a single Borel radial cutoff with values in $\{0,1\}$, equal to one on the unit ball and equal almost everywhere to the sharp cutoff at $\Lambda=200$, with the following property. Take
$$
 \beta=M=Z=1,\qquad \rho_{\rm nuc}=400^3,\qquad \alpha=1/10000 .
$$
For $K=1$ and spinless nuclei, put $E_*=6\pi^2\,400^2$. Two subsequential limits satisfy
$$
 \lim_{j\to\infty}\big(\log R_{1,2^j}+E_*\big)>25,\qquad
 \lim_{j\to\infty}\big(\log R_{1,3^j}+E_*\big)<11.
$$
In particular the requested assertion is false. Both strict stability inequalities in the first example on the card hold. The bounds below actually separate the two limits by more than 19. Even the restriction to integer $L$ does not help.

**Theorem B.** With this same fixed cutoff, for **every** $K\ge1$, both nuclear statistics and all the card's parameters with $\alpha>0$ and $\Lambda=200$, the subsequential limits of $\log R_{K,L}$ along integer $L$ contain a nondegenerate interval. In particular discarding any finite number of small containers still leaves the first limit undefined. The proof works at each fixed $K$ and needs no stability bound uniform in $K$.

**Theorem C.** For every fixed $K$, all the positive parameters on the card, either statistics, and every bounded, compactly supported cutoff as on the card which is Riemann integrable on a containing box, $R_{K,L}$ converges to a finite strictly positive number. For a sharp ball of radius $b>0$, denote the limit by $R_K(b,g)$. It is continuous in $b>0$, real analytic in real $g$ with the Coulomb coefficient set to $g^2$, and
$$
 \log R_{K,L}(\mathbf1_{|k|\le b},g)=\log R_K(b,g)+O_{K,b,\beta,M,Z,\rho_{\rm nuc},g}(L^{-1/2}).
$$
No uniformity in $K$ is claimed. This proves the inner limit in the [sharp-cutoff survey formulation](https://github.com/MColbrook/AIM/blob/main/problems/1037-the-thermodynamic-limit-for-neutral-matter-coupled-to-the-quantized-electromagnetic-field.md). The outer limit for that formulation remains open here.

For the shortest disproof use the oscillator normalization in §2.1, the sampling rule in §5 and the inequalities in §6, including the direct argument in §6.3. Sections 2–4 also prove existence along the selected subsequences. Sections 7–8 give the independent nonconstancy argument needed for B. The core issue is to separate **interacting** traces. Oscillation of a free covariance alone would not prove this.

## 2. The finite-volume ratio as a bridge integral

We detail the reduction since both the spin term and the order of subtraction matter. The model and normalization follow [math-ph/0408001, §2, (2.1)–(2.9)](https://arxiv.org/pdf/math-ph/0408001). The extensive lower bound of that paper is not used to exchange or infer limits.

### 2.1. Oscillators and normalization

First take out all modes outside the cutoff ball by tensor factorization. The free photon trace is finite at every fixed $L,\beta>0$, since $\sum_{k\ne0}e^{-\beta|k|}<\infty$ and the smallest frequency is positive. We may retain all three components inside the ball. Put
$$
 r=|k|,\quad n=k/r,\quad P_n=I-nn^{\mathsf T},\quad c_h=h^{3/2}/(2\pi).
$$
The annihilation coefficient of $A(x)$ in mode $(k,j)$ is
$$
 u_{kj}(x)=-c_h\chi(k)r^{-1/2}(n\times e_j)e^{ik\cdot x}.
$$
The creation coefficient is its conjugate. The curl coefficient is $v_{kj}=ik\times u_{kj}$. The sum of the outer products of the three $n\times e_j$ is $P_n$.

For clarity, in each pair $k,-k$, replace the two annihilators by $(a(k)-a(-k))/\sqrt2$ and $i(a(k)+a(-k))/\sqrt2$, componentwise. This unitary mixing preserves $H_f$. The spatial coefficients become real cosine and sine coefficients with a factor $\sqrt2$. Thus the fields are multiplication operators linear in independent coordinates $Q=a+a^*$, with single-mode Hamiltonian
$$
 r(-\partial_Q^2+Q^2/4-1/2).
$$
The normalized oscillator loop is centered Gaussian with periodic covariance
$$
 C_r(u)=\frac{e^{-r|u|}+e^{-r(\beta-|u|)}}{1-e^{-\beta r}}
       =\sum_{\ell\in\mathbb Z}w_\ell(r)e^{i\omega_\ell u},
 \qquad
 \omega_\ell=2\pi\ell/\beta,\qquad
 w_\ell(r)=\frac{2r}{\beta(r^2+\omega_\ell^2)},\quad |u|\le\beta.       \tag{1}
$$
Indeed the oscillator heat kernels from Mehler's formula, multiplied around the loop and divided by the trace, give Gaussian finite-dimensional laws. The covariance at separation $0\le u\le\beta$ is the thermal two-point trace of $Q(u)Q(0)$, giving the two exponentials by the number basis. Integration against $e^{-i\omega_\ell u}/\beta$ gives the displayed coefficients. Equivalently the periodic covariance operator is $2r(-\partial_t^2+r^2)^{-1}$. See also [math-ph/0609045, §2.3](https://arxiv.org/pdf/math-ph/0609045) for the Euclidean oscillator construction. In particular $C_r(0)=\coth(\beta r/2)$. The resulting real random field $\mathcal A$ has covariance
$$
 \mathbb E\,\mathcal A(t,x)\mathcal A(s,y)^{\mathsf T}
 =\frac{h^3}{4\pi^2}\sum_{k\ne0}\frac{\chi(k)^2}{r}
     P_n \cos(k\cdot(x-y)) C_r(t-s),\qquad \mathcal B=\nabla\times\mathcal A.       \tag{2}
$$
All oscillator normalization factors have now cancelled, including the unused longitudinal modes.

### 2.2. Formula and justification

Let particle labels $a$ run over electrons and nuclei. Set $d_a=1,1/M$ and $s_a=1,-Z$, respectively, so the orbital operator is $d_a(p_a+g s_a A)^2$. For particle configuration $x$ and a species-preserving permutation $\tau$, use independent Brownian bridges $X_a$ from $x_a$ to $(\tau x)_a$ on $[0,\beta]$ with generator $d_a\Delta$. Write $p_\beta(x,\tau x)$ for the product of the free Gaussian densities $(4\pi d_a\beta)^{-3/2}\exp(-|x_a-(\tau x)_a|^2/(4d_a\beta))$. Let $D$ be survival inside the matter cube for every particle. Denote by $U_\tau$ the simultaneous spin permutation with the convention that the spatial argument in the kernel trace is $(x,\tau x)$, and by $\epsilon_\tau$ the product of the permutation signs for the fermionic species only. Write
$$
 \langle F\rangle_*=\frac1{N!K!}\sum_\tau\epsilon_\tau
   \int_{\Omega_K^{N+K}} p_\beta(x,\tau x)
            \mathbb E_{x,\tau x}[\mathbf1_D F]\,dx .
$$
This finite signed integral is over matter paths. Independent field expectation is written separately. Define
$$
 V=\int_0^\beta V_C(X(t))\,dt,\qquad
 I=\sum_a s_a\int_0^\beta\mathcal A(t,X_a(t))\cdot dX_a(t),\qquad
 S(t)=\sum_{i=1}^N\sigma_i\cdot\mathcal B(t,X_i(t)).
$$
Use Itô integrals with the independent oscillator paths revealed at time zero. The Stratonovich correction vanishes by transversality and zero mixed quadratic variation. With $U_g$ the ordered exponential of $-gS(t)\,dt$ (earlier times on the left in the kernel product), the formula is
$$
 R_{K,L}=\left\langle e^{-g^2 V}\,
       \mathbb E_{\rm field}\!\left[e^{igI}\operatorname{tr}_{\rm spin}(U_g U_\tau)\right]\right\rangle_* .       \tag{3}
$$
The sign of $i g I$ corresponds to $p+g s_a A$ with kernel acting on its terminal argument. The Pauli identity gives $+g\sigma_i\cdot B$ in the Hamiltonian. The magnetic phase already incorporates $A^2$.

Here are operator and integrability details of (3).

* At fixed lattice size, after factorization there are finitely many oscillators. On smooth compactly supported tests the sum of the orbital and oscillator forms, up to a constant times the norm squared, is equivalent to the free matter gradient plus oscillator form norm squared. Indeed $A$ is bounded by a finite constant times the Euclidean oscillator coordinate norm and $\|\nabla\psi\|$ is controlled by the covariant derivative and this multiplication norm. The spin potential is at most linear in those coordinates. The pair Coulomb terms are infinitesimally form bounded by the ordinary gradients using the three-dimensional Hardy inequality in one variable at a time, after zero extension. Thus the closed Dirichlet form is bounded below by a positive multiple of the free sum minus a constant, and has a finite heat trace by min–max. Symmetry projections preserve the form. Exhaust the oscillator coordinates by Dirichlet boxes of increasing size. Their form domains have dense union in the full form norm, also after projection. Min–max gives decreasing eigenvalues tending to the full ones, hence convergence of the projected heat traces.
* In a fixed auxiliary box, use the scalar magnetic Brownian-bridge kernel theorem [math-ph/9808004, Theorem 6.1 and (2.33)](https://arxiv.org/pdf/math-ph/9808004) on the joint particle and oscillator variables. Constant coordinate scalings put all diffusion coefficients in its convention. The vector potential is smooth locally with zero divergence, with no oscillator-direction components. The oscillator scalar potential is locally bounded and bounded below, and the Coulomb terms are Kato since a free Gaussian increment gives $\sup_y\mathbb E_y |X_a(t)-X_b(t)|^{-1}\le C t^{-1/2}$, by scaling and integration near and away from zero. The spin multiplication matrix in the box is bounded. Its norm-convergent Duhamel expansion and bridge concatenation give the ordered exponential. One can compute the permutation trace by multiplying two half-time Hilbert–Schmidt kernels and integrating their product with the permutation inserted. Concatenating at the intermediate point yields the indicated full bridges, without any diagonal choice for an almost-everywhere kernel. Absolute convergence follows from the scalar bridge bound below and the bounded matrix expansion.
* For any $0<\lambda<\infty$, the bridge exponential moment of $\lambda\int\sum_{a<b}|X_a-X_b|^{-1}dt$ is bounded uniformly in endpoints. In a bridge of duration $T$ the relative coordinate at time $t$ has component variance $2(d_a+d_b)t(T-t)/T$. Thus the expected integral is at most $C\sqrt T$, uniformly in both ends. On a small interval with $\lambda C\sqrt T<1$, the ordered $m$-fold integral is at most $(\lambda C\sqrt T)^m$ in expectation by conditioning on the first time and applying the same bound on the remaining bridge. Sum and subdivide longer intervals, conditioning on subdivision endpoints. This proves the claim, also for $|V|$.
* Absorb the oscillator potentials into their free loop measures. Dividing by the **unrestricted** free trace leaves these probability measures with the box survival indicator. For real $g$ the phase has modulus one and $\|U_g\|\le \exp(|g|\int\sum_i|\mathcal B(t,X_i)|dt)$. Conditional on the particle paths the latter has finite moments of every order by Jensen in time and particle label and the pointwise Gaussian variance bound from (2). This justifies removing the boxes by domination. The integral with respect to $X$ can be taken in the independent loop representation by left sums, since the change of oscillator measure is independent of the bridges. This proves (3).

## 3. A common Gaussian representation and analytic bounds

Use the real Hilbert space underlying $L^2(\mathbb R^3\times\mathbb Z,dk\,d\#;\mathbb C^3)$, with real part of the complex inner product. Let $W$ be a real isonormal Gaussian process on it, independent of the particles, so $\mathbb E W(f)W(f')=(f,f')_{\mathbb R}$. Define the rows of the two matrices
$$
 F(t,x;k,\ell)=\frac{\chi(k)}{2\pi}\sqrt{\frac{w_\ell(r)}r}
       e^{i(k\cdot x+\omega_\ell t)}P_n,\qquad
 G(t,x;k,\ell)=i k\times F(t,x;k,\ell),                                    \tag{4}
$$
where the cross product acts on each column. For the lattice use $F_h,G_h$ obtained by evaluating the **whole** right side at the center of each side-$h$ momentum cell and setting the central cell to zero. Applying $W$ rowwise reproduces (2) and its curls exactly, since each cell has volume $h^3$, $P_n^2=P_n$ and the weights are even in $\ell$. In the continuum it replaces the lattice sum by the momentum integral. All rows are norm continuous in $t,x$ by dominated convergence where their squared norms are finite, and measurable versions along the paths suffice for time integration.

The squared matrix norms here sum the row norms squared. They are uniformly bounded for small $h$, also in the continuum, since
$$
 \sum_\ell w_\ell(r)=\coth(\beta r/2)\le 1+2/(\beta r),\qquad
 h^3\sum_{0<|hm|\le\delta}|hm|^{-2}\le 26\delta.                            \tag{5}
$$
For the second bound, group by $|m|_\infty=j$, with $24j^2+2$ points and $|m|\ge j$. The same bound up to a constant holds for the integral. A curl contributes at most an additional $r$ in norm.

For either representation define the Hilbert-valued integral
$$
 J=\sum_a s_a\int_0^\beta F(t,X_a)^{\mathsf T}dX_a,\qquad I=W(J),             \tag{6}
$$
using the corresponding rows, with subscript $h$ when appropriate. The equality with the scalar phase integral follows by the isometry first on elementary sums and then by approximation for the martingale and drift parts. For random inputs independent of $W$ this notation means the conditional Gaussian series on an orthonormal basis. The bridge decomposition is
$$
 dX_a=\sqrt{2d_a}\,dB_a+b_a(t)dt,\qquad b_a(t)=\frac{(\tau x)_a-X_a(t)}{\beta-t},
$$
with independent driving Brownian motions $B_a$. In particular $\int\sum_a|b_a|dt$ has a finite exponential moment of its square at some positive coefficient uniformly for bounded endpoints. Indeed $b_a$ has bounded mean for fixed $\beta$, and its centered part times $\sqrt{\beta-t}$ has bounded Gaussian variance. Apply Jensen with the normalized integrable weight $(\beta-t)^{-1/2}$.

The martingale part $Y$ of $J$ also has this square-exponential bound. If the instantaneous trace of its covariance is bounded by $C$, Itô's formula gives
$$
 \mathbb E\|Y_t\|^{2m}\le m(2m-1)C\int_0^t\mathbb E\|Y_s\|^{2m-2}ds
 \le (2m-1)!!(Ct)^m .
$$
One can project to finite dimensions and stop first, then pass by Fatou. Combining with the drift estimate gives $\mathbb E e^{c\|J\|^2}<\infty$ for some $c>0$. Consequently $\mathbb E e^{\eta|I|}<\infty$ for some $\eta>0$ by conditioning on $J$. These bounds are uniform in the endpoints in the cube. In (3) the ordered exponential is entire pathwise in $g$, and its absolute bound holds with $|g|$ for complex $g$. Hölder with the Coulomb and spin bounds and the last phase bound provides an integrable majorant locally on a strip about the real axis. The resulting expression is holomorphic there by integration of holomorphic functions. This argument applies directly to the continuum formula as well.

For later use compare two such pairs of rows driven by the same $W$. Suppose the row norms are bounded by a common constant and their differences in Hilbert norm are at most $\delta$ uniformly on the closed matter cube and in time. Stop the phase integrals at first exit when estimating differences, since only survival contributes. Itô isometry and the drift estimate yield $\mathbb E[\mathbf1_D|I-I'|^2]\le C\delta^2$. The analogous bound for $\mathbf1_D\int\|S-S'\|dt$ follows by conditioning on particles. For real $g$,
$$
 |e^{igI}-e^{igI'}|\le |g||I-I'|,\qquad
 \|U_g-U'_g\|\le |g|\int\|S-S'\|dt\, e^{|g|\int(\|S\|+\|S'\|)dt}.
$$
Cauchy–Schwarz and the uniform exponential estimates give
$$
 |R-R'|\le C_K\delta,                                                       \tag{7}
$$
with the other fixed parameters and common norm bound implicit. The signed permutation sum is bounded in absolute value term by term here. No positivity of an individual permuted path integral is assumed.

## 4. Convergence and positivity for regular cutoffs

For a Riemann integrable cutoff the cell values in (4) converge almost everywhere in $k$ away from zero, since the discontinuities form a null set. Outside any neighborhood of zero this convergence in row norm is uniform in $t,x$ on the indicated compact sets after integration. Indeed $e^{i\omega_\ell t}$ factors out, the spatial phase differences are uniformly controlled by the cell diameter times $\sup|x|$, and the squared coefficients are dominated by $C/(1+\ell^2)$ on a bounded annulus. The norm squared near zero is $O(\delta+h)$ on the radius-$\delta$ ball by (5), allowing for intersecting cells. This proves convergence by (7). Varying the continuum sharp radius is continuous by the same argument, or by the squared norm on the differing shell.

For the rate at fixed sharp radius $b$, the cells within $2h$ of zero contribute $O(h)$ in squared norm, as do those meeting the sphere $r=b$ since they occupy a layer of volume $O_b(h)$ away from zero for small $h$. Elsewhere inside the ball the matrix in (4) without the cutoff has momentum derivative bounded in $\ell^2_\ell$ norm by $C/r^2$ for $0<r\le b+1$. In fact $\sqrt{w_\ell/r}=\sqrt{2/\beta}(r^2+\omega_\ell^2)^{-1/2}$ has radial derivative bounded by itself divided by $r$, its sequence norm is $O_b(1/r)$, and $\nabla P_n=O(1/r)$. The spatial phase costs $O_K(1)$ on differentiation. The same derivative estimate holds for $G$ by the product rule. Radii along a remaining cell segment are comparable, so the integrated squared error is bounded by
$$
 C h^2\int_{h}^{b+1}r^{-4}r^2dr=O(h).
$$
Equation (7) now gives the asserted rate for the ratio.

To pass to logarithms, take any fixed normalized smooth matter state $\psi$ in the required symmetry sector with finite form energy, for example, disjointly supported orbitals projected onto that sector. Use $\psi$ tensored with each field number state as an orthonormal family. For any such orthonormal trial family $\Psi_\nu$ indexed by photon occupations with free energies $E_\nu$, put $\Delta_\nu=\langle\Psi_\nu,H_{K,L}\Psi_\nu\rangle-E_\nu$ and $p_\nu=e^{-\beta E_\nu}/\sum_\mu e^{-\beta E_\mu}$. Spectral Jensen on each trial vector and scalar Jensen with the free Gibbs weights give
$$
 R_{K,L}\ge\sum_\nu p_\nu e^{-\beta\Delta_\nu}\ge
           e^{-\beta\sum_\nu p_\nu\Delta_\nu}.
$$
For the undisplaced product family this gives
$$
 R_{K,L}\ge \exp\left\{-\beta\left[
 \langle\psi,(T_0+g^2 V_C)\psi\rangle+
 g^2\sum_a d_a s_a^2\,W_h\right]\right\},
\quad
 W_h=\frac{h^3}{4\pi^2}\sum_{k\ne0}\frac{2\chi(k)^2}{r}\coth(\beta r/2),         \tag{8}
$$
where $T_0=\sum_a d_a p_a^2$. Linear fields have mean zero, and $W_h$ is the thermal mean of $|A(x)|^2$. It is uniformly bounded by (5). Together with the upper bounds in (3), this gives uniform positive lower and finite upper bounds for fixed $K$, even for irregular cutoffs. The log is Lipschitz on this interval. This proves C.

## 5. One radial cutoff with many limiting traces

Use the compact convex parameter set
$$
 \mathcal P=\{(a,c,d):1\le a\le c\le d\le200\},\qquad
 E(a,c,d)=[0,a]\cup[c,d].
$$
Write $R_K(E,g)$ for the continuum value in (3)–(4) with radial support $E$ and indicator cutoff. In continuum expressions degenerate intervals can be dropped. The sharp ball notation $R_K(b,g)$ means $E=[0,b]$. By (7) the ratio and hence its log are continuous on $\mathcal P$, since squared row distances are bounded by a constant times the length of the symmetric difference.

Assign each prime $p$ a triple $t_p$. Take $t_2=(200,200,200),\ t_3=(1,1,1)$. To the remaining primes in increasing order assign all rational triples of $\mathcal P$ in order of increasing least common denominator, then lexicographically. For $r>0$ put $q=(r/(2\pi))^2$. If $q$ is rational with reduced denominator $p^m$, $p$ prime and $m\ge1$, put $t(r)=t_p$. In all other cases put $t(r)=t_2$. Set
$$
 \chi(0)=1,\qquad \chi(k)=\mathbf1_{\{|k|\in E(t(|k|))\}}\quad(k\ne0).          \tag{9}
$$
Here a triple passed to $E$ supplies its three arguments. This is a single fixed function. It differs from the usual sharp ball on at most countably many spheres, so it is Borel and agrees almost everywhere with that ball. Its support is the closed radius-200 ball and it equals one for $r\le1$.

For $L=p^j$, $q=|m|^2/p^{2j}$ at $k=hm$. The denominator is a positive power of $p$ unless $q$ is an integer. Nonzero integer exceptions inside the ball lie on the fixed finite set of spheres $r=2\pi\sqrt u$, $1\le u\le(200/(2\pi))^2$. Their cells have total volume $O(h)$ by the shell bound and their squared row densities are bounded. Hence (7) and Section 4 give
$$
 \lim_{j\to\infty}\log R_{K,p^j}(\chi,g)=\log R_K(E(t_p),g).                 \tag{10}
$$
In fact the error is $O_K(p^{-j/2})$ for each $p$, applying the sphere-layer estimate at each of the at most three boundary radii. The set of subsequential limits along integer $L$ is closed, by diagonal selection with strictly increasing indices. It therefore contains the whole continuous image of $\mathcal P$ under $t\mapsto\log R_K(E(t),g)$. This image is an interval. To conclude it remains to prove nonconstancy.

## 6. A quantitative separation for one pair

Use the parameters of A and write $a=1/400$ for the side length, $g=1/100$. We use $3<\pi<4$ throughout the numerical bounds.

### 6.1. Upper bound at radius 1

At $K=N=1$ the permutation sum is trivial. For an electron bridge, put $Y=\int_0^1|\mathcal B(t,X_1(t))|dt$. The modulus of the spin trace in (3) is at most $2e^{gY}$. In the continuum at radius 1 the pointwise total variance from the curl of (2) is
$$
 V_B=\frac2\pi\int_0^1 r^3\coth(r/2)dr
 \le\frac{2}{3}\left(\frac14+\frac23\right)<1 .
$$
For a centered Gaussian vector $B$ with this total variance, $e^{g|B|}\le\sum_{\epsilon\in\{-1,1\}^3}e^{g\epsilon\cdot B}$ and $\operatorname{Var}(\epsilon\cdot B)\le 3V_B$. Jensen in time gives $\mathbb E_{\rm field} e^{gY}\le8e^{3\alpha V_B/2}$ uniformly in the path. Discard the phase in absolute value. The remaining scalar bridge trace is exactly the two-particle Dirichlet Coulomb trace, so
$$
 R_1(1,g)\le16e^{3\alpha V_B/2}
      \operatorname{Tr}_{\rm spatial}e^{-(p_x^2+p_R^2-\alpha/|x-R|)} .
$$
By Hardy and Young, $\alpha/|x-R|\le\varepsilon p_x^2+\alpha^2/\varepsilon$ as forms, since $2\alpha\|\nabla_x\psi\|\|\psi\|$ bounds the attraction. Take $\varepsilon=10^{-7}$. Min–max and the six one-dimensional sine spectra bound the scalar trace by
$$
 2^6\exp(-E_*+3\varepsilon\pi^2/a^2+\alpha^2/\varepsilon).
$$
Indeed each ground-normalized sum $\sum_{m\ge1}e^{-c(m^2-1)}$ is at most $2$ for $c\ge1$, by $m^2-1\ge m-1,\ e>2$, and $(1-\varepsilon)\pi^2/a^2>1$. Thus
$$
 \log R_1(1,g)+E_*
 \le 10\log 2+3\alpha V_B/2+3\varepsilon\pi^2/a^2+\alpha^2/\varepsilon
 <10+0.00015+0.768+0.1<11.                                                \tag{11}
$$

### 6.2. Lower bound at radius 200

For a sharp lattice cutoff of radius $b=200$, take both spatial particles in the same real one-body Dirichlet ground orbital $\phi$, and the electron spin up along $e_3$. Let
$$
 f(k)=\int|\phi(x)|^2 e^{ik\cdot x}dx,\qquad
 \gamma_{kj}=\int|\phi(x)|^2 e_3\cdot v_{kj}(x)dx,\qquad
 D_h=\sum_{k,j}|\gamma_{kj}|^2/r .
$$
In the trial spin and orbital state the spin operator has expectation on the field $g\sum(\gamma_{kj}a_j(k)+\overline{\gamma_{kj}}a_j^*(k))$. Complete the oscillator square by displacing each annihilator by
$$
 z_{kj}=-g\overline{\gamma_{kj}}/r .
$$
In a displaced number state the energy added to $H_f$ is $\alpha D_h$, and the spin term contributes $-2\alpha D_h$. The orbital terms linear in $A$ vanish by reality and Dirichlet integration by parts. Dropping the negative Coulomb expectation increases trial energy. For the field mean $A_z=2\operatorname{Re}\sum u_{kj} z_{kj}$, weighted Cauchy–Schwarz gives
$$
 |A_z(x)|^2\le4\alpha D_h G_h^{(0)},\qquad
 G_h^{(0)}=\sum_{k,j}|u_{kj}(x)|^2/r
          =\frac{h^3}{4\pi^2}\sum_{k\ne0}\frac{2\chi(k)^2}{r^2}.
$$
Both particles pay the $A^2$ cost. Apply the same two Jensen inequalities as in (8) with the orthonormal displaced family (a common Weyl unitary on finitely many modes). Subtract each undisplaced photon number energy before the second Jensen step. The thermal fluctuation is still $W_h$, so
$$
 \log R_{1,L}(\mathbf1_{|k|\le b},g)+E_*
 \ge\alpha\big[(1-8\alpha G_h^{(0)})D_h-2W_h\big].                         \tag{12}
$$
There is no loss proportional to the number of free field modes.

The curl coefficients give $\sum_j|\gamma_{kj}|^2/r=c_h^2\chi(k)^2 |f(k)|^2(1-n_3^2)$. Since $|x|\le\sqrt3\,a/2$ on the cube, $\operatorname{Re} f(k)\ge 1-3b^2a^2/8=29/32$. Passing to integrals as in (5) and using $\int_{S^2}(1-n_3^2)d\Omega=8\pi/3$ yields
$$
 D\ge\frac{2b^3}{9\pi}(29/32)^2,\qquad
 G^{(0)}=\frac{2b}{\pi},\qquad
 W=\frac2\pi\int_0^b r\coth(r/2)dr\le\frac{b^2+4b}{\pi}.
$$
The multiplier $1-8\alpha G^{(0)}$ is positive. The lower bound for the limiting left side of (12) is strictly greater than
$$
 \frac{1}{10000}\left[
 \left(1-\frac{8}{10000}\frac{400}{3}\right)
 \frac{2\cdot200^3}{36}\left(\frac{29}{32}\right)^2
 -\frac{2(200^2+4\cdot200)}3\right]>25 .                                 \tag{13}
$$
Equations (10)–(13) prove A. For spin-½ nuclei at $K=1$ the two ratios simply acquire the same factor two. This already disproves the universal conjecture. In exact arithmetic the rational bound in (13) minus the rational upper bound in (11) equals $20541673/1080000>19$. Sections 7–8 strengthen the conclusion without using the trial-state comparison.

### 6.3. Short route to the disproof using only finite-volume inequalities

The strict separation also follows without the continuum convergence theorem or a matrix path integral. Along $L=2^j$ every sampled mode in the ball is retained, so (12)–(13) directly give the lower bound on the limit inferior. For $L=3^j$ the only extra points beyond radius 1 lie on the finitely many exceptional spheres of Section 5. Their contribution to
$$
 V_{B,h}=\frac{h^3}{4\pi^2}\sum_{k\ne0}2r\chi(k)^2\coth(r/2)
$$
vanishes with $h$, so $V_{B,h}\to V_B$ by ordinary Riemann sums, with bounded integrand at zero.

In the finite oscillator representation of Section 2.1 bound the spin matrix below by $-g|B(Q,x)|I_2$. By min–max the coupled trace is at most twice the scalar trace with this extra potential. The scalar diamagnetic inequality [math-ph/9808004, (6.29)–(6.30)](https://arxiv.org/pdf/math-ph/9808004) allows the orbital vector potential to be set to zero for an upper bound on that trace. Its assumptions hold on the joint position space. The oscillator quadratic potential minus the linear-growth $g|B|$ is bounded below at fixed $L$ and locally bounded, and the attraction is Kato. The scalar bridge formula, with the oscillator trace divided out as in Section 2.1, now leaves exactly the Dirichlet Coulomb bridge integral with the extra weight $\exp(g\int_0^1|\mathcal B(t,X_1)|dt)$. Section 6.1 bounds its conditional expectation by $8\exp(3\alpha V_{B,h}/2)$. This gives (11) for the upper limit along $3^j$. The two bounds alone preclude a common limit. Theorem C additionally identifies both limits separately.

## 7. A variable inner ball and a thin outer shell

Fix arbitrary parameters of B, including $g>0$, and fix the statistics and $K$. Suppose for contradiction that the image in Section 5 is a single point. We will first remove the inner ball by analyticity, **at the same Coulomb coupling**. In what follows radii below 1 and above 200 are used in auxiliary functions only.

### 7.1. Analyticity in the radius of a separate ball

For $0<c<d$ fixed, the function
$$
 a\longmapsto R_K([0,a]\cup[c,d],g)
$$
is real analytic on $0<a<c$. Here the field for the shell and that for the ball can be represented by independent Gaussian processes on separate summands, since their momentum supports are disjoint. Leave the shell fixed. On the inner ball change variables $k=a u,\ |u|\le1$ in (4), absorbing the square root of the Jacobian into the rows. In real and imaginary coordinates the new $F$ is the pair
$$
 \frac{\sqrt{2/\beta}}{2\pi}
 \frac{a^{3/2}P_{u/|u|}}{\sqrt{a^2|u|^2+\omega_\ell^2}}
 \big(\cos\theta,\sin\theta\big),\qquad
 \theta=a u\cdot x+\omega_\ell t .
$$
For $G$ apply $a u\times$ to the columns and use the pair $(-\sin\theta,\cos\theta)$. The real and imaginary coordinates are taken **before** analytically extending $a$. Use complex linear extensions of the real Gaussian maps. Near any $a_0>0$ both rows are holomorphic in a complex disk with uniformly bounded Hilbert norms for $t\in[0,\beta]$ and $x$ in the closed cube. Indeed choose the disk with $\operatorname{Re}(a^2)>0$ and the branches positive on the positive axis. The zero-frequency singularity is at most $C/|u|$ in dimension three and the other terms are at most $C/|\ell|$. The complex trigonometric factors are uniformly bounded there. These estimates also justify Hilbert-valued power series.

We give the domination detail because the phase is stochastic. Stop the particle integrals at first exit and put the spin integrand to zero after exit, leaving (3) unchanged on survival. Expand the two row families about $a_0$ in powers of $z=(a-a_0)/s$, taking $s>0$ with the closed disk of radius $s$ inside the preceding disk. Cauchy's estimates bound all coefficient row norms by a common constant. Include the independent shell at order zero. Let $I_j,S_j$ be the corresponding phase and spin coefficients. They are real phase variables and Hermitian matrices at these real Taylor coefficients. Section 3 gives uniformly in $j$ and endpoints
$$
 \mathbb E e^{\eta |I_j|}\le C,\qquad
 \mathbb E e^{A\int\|S_j\|dt}\le C_A
$$
for some $\eta>0$ and every fixed $A>0$. The series converge almost surely locally uniformly for $|z|<1$, in the spin case in $L^1(dt)$, by summing the first moments with geometric weights. By the isometries and the drift bound they give the same stochastic variables for each real radius in the disk. The ordered series is holomorphic by its factorial bound for $L^1(dt)$ coefficients. On $|z|\le q<1$ the absolute phase exponential is bounded by $\exp(g\sum_{j\ge1}q^j |I_j|)$, since $I_0$ is real. Choose $q$ so small that $3gq/(1-q)<\eta$. Jensen with normalized geometric weights bounds the third moment of this majorant and also that of the spin majorant $\exp(g\sum_{j\ge0}q^j\int\|S_j\|dt)$. Hölder with the Coulomb estimate permits holomorphic integration. This proves the asserted real analyticity.

If $1<c<d<200$, our constancy assumption holds for $1<a<c$, so it holds down to $a\downarrow0$ by the identity theorem. The squared norm of the omitted ball is $O(a)$ by (5), so (7) gives the same constant for $R_K([c,d],g)$. Shrinking $d\downarrow c$ gives the value
$$
 R_{\rm C}=R_K(\varnothing,g)=\langle e^{-g^2 V}\operatorname{tr}U_\tau\rangle_*>0 .
$$
This is the finite strictly positive Dirichlet Coulomb matter trace, by (8) and (3) with zero field coupling. We have deduced that **every** single shell strictly inside $(1,200)$ gives $R_{\rm C}$.

### 7.2. The first variation in shell width

For a direction $n\in S^2$ and $r>0$, with the weights and frequencies of (1), write
$$
 f_{a\ell}(t)=e^{i(r n\cdot X_a(t)+\omega_\ell t)},\quad
 J_{a\ell}=\int_0^\beta f_{a\ell}(t)dX_a(t),\quad
 H_{a\ell}=r\int_0^\beta f_{a\ell}(t)dt .
$$
Here $a$ again indexes particles. $J_{a\ell}$ is a complex three-vector, with Itô convention even for its longitudinal component. Define a real matrix and scalar by
$$
 Q_{ac}=\operatorname{Re}\sum_\ell w_\ell J_{a\ell}\overline{J_{c\ell}}^{\mathsf T},
 \qquad
 D_{ac}=\operatorname{Re}\sum_\ell w_\ell H_{a\ell}\overline{H_{c\ell}} .
$$
The spin trace of one Pauli insertion against $U_\tau$ is zero. For two insertions it is
$$
 \operatorname{tr}(\sigma_i^u\sigma_j^v U_\tau)
 =\operatorname{tr}(U_\tau)\,\mathbf1_{\{i\sim_\tau j\}}\delta_{uv},             \tag{14}
$$
where $i\sim_\tau j$ means belonging to the same electron cycle, including equality. This follows by summing spin indices around each cycle, since the normalized two-dimensional trace of one Pauli matrix is zero and of a product is $\delta_{uv}$. The formula holds in either order.

For a shell $[b,b+\delta]$ with $b>0$ fixed and $\delta\downarrow0$, the squared norms in (4) are $O_b(\delta)$. Divide its two row families by $\sqrt\delta$ and expand only the phase and spin factors of (3) in the resulting strength $g\sqrt\delta$. The rescaled fields satisfy all uniform moment bounds of Section 3. The integrated remainder beyond second order is $O_b(\delta^{3/2})$, since the power series tail is bounded by $y^3 e^y$ times the spin dimension for $y=g\sqrt\delta(|I_{\rm rescaled}|+\int\|S_{\rm rescaled}\|dt)$, and Hölder absorbs the fixed Coulomb factor. The linear terms vanish by centeredness. The mixed phase-spin term vanishes by the spin trace. The time-ordered second spin term becomes half the full square integral after the symmetric spin trace. Contraction of the two curls gives $\operatorname{tr}P_n=2$ and the $r^2$ in the product of the two $H$'s. The orbital term is minus one half the phase variance, with (4) giving the transverse projection. Restoring the original shell measures yields
$$
 \begin{aligned}
 R_K([b,b+\delta],g)-R_{\rm C}
 &=\frac{g^2}{4\pi^2}\int_b^{b+\delta} r\,\mathcal F_K(r)\,dr+O_b(\delta^{3/2}),\\
 \mathcal F_K(r)&=\int_{S^2}
 \left\langle e^{-g^2V}\operatorname{tr}U_\tau\left[
 -\frac12\sum_{a,c}s_as_c\operatorname{tr}(P_n Q_{ac})
 +\sum_{i,j\ {\rm electrons}}\mathbf1_{\{i\sim_\tau j\}}D_{ij}
 \right]\right\rangle_* d\Omega(n).
 \end{aligned}                                                               \tag{15}
$$
In particular the orbital term includes the diagonal quadratic variation. These contractions can first be performed for truncated frequency sums. The Itô moment and drift bounds in Section 3 give bounded moments of $J_{a\ell}$ of every finite order independently of real $r,\ell,n$, and $|H_{a\ell}|\le\beta r$. Since $\sum w_\ell$ is bounded on compact positive radius intervals, Hölder with the Coulomb estimate permits Fubini and the truncation limit.

The function $\mathcal F_K$ is real analytic for $r>0$. To see this, stop all particle integrals at the first exit from the matter cube, retaining the survival indicator. In the unbarred and barred factors respectively use $\exp(\pm i(z n\cdot X+\omega_\ell t))$ for complex $z$ near any $r>0$, with the same prefactor $z$ in both versions of $H$. The real part of a product on the real axis is extended by averaging the two sign assignments. The stopped exponentials have power series in $z$ converging locally uniformly with bounds independent of the other indices, since the positions are bounded until exit. Itô isometry and the integrable drift bound give holomorphy in each finite $L^p$ by the moment estimate of Section 3 applied to the series tails. Products can therefore be integrated against the Coulomb weight by Hölder. The weights $2z/(\beta(z^2+\omega_\ell^2))$ are bounded by $C/(1+\ell^2)$ on a compact disk in the right half-plane. This permits summation and all remaining integrations. No continuation of the survival indicator is involved.

### 7.3. A large-frequency bridge estimate

For the next calculation use the original, unstopped free bridges and insert the survival indicator and Coulomb weight after estimating errors. Uniformly in endpoints in the cube and directions, we claim
$$
 Q_{ac}\ \longrightarrow\ 2d_a\beta\,\delta_{ac}I_3,\qquad
 D_{ij}\ \longrightarrow\ 2\beta\,\delta_{ij}\quad(i,j\ {\rm electrons})
 \qquad\text{in }L^1\quad (r\to\infty).                                     \tag{16}
$$

First decompose $J_{a\ell}=M_{a\ell}+A_{a\ell}$ with martingale part $\sqrt{2d_a}\int f_{a\ell}dB_a$ and drift $\int f_{a\ell} b_a dt$. For $r\ge1$, $\sum w_\ell=C_r(0)$ is bounded and tends to one. The drift has vanishing weighted norm, since
$$
 \mathbb E\sum_\ell w_\ell |A_{a\ell}|^2
 \le C\int_0^\beta\!\int_0^\beta C_r(t-s)(\beta-t)^{-1/2}(\beta-s)^{-1/2}dt\,ds \longrightarrow 0 .
$$
Indeed the time phases sum to (1), the spatial phases have modulus one, and $(\mathbb E|b_a(t)|^2)^{1/2}\le C(\beta-t)^{-1/2}$. Use domination and $C_r(u)\to0$ for $0<|u|<\beta$. Mixed terms with a martingale vanish by Cauchy–Schwarz.

For fixed Cartesian components $u,v$, multiply $M_{a\ell}^u$ and $\overline{M_{c\ell}^v}$ by Itô's rule. The bracket summed with weights is exactly $2d_a\beta\delta_{ac}\delta_{uv} C_r(0)$. Each of the other two summed stochastic integrals has second moment at most
$$
 4d_ad_c\int_0^\beta\!\int_0^t |C_r(t-s)|^2ds\,dt\longrightarrow0 .
$$
For instance one integrand, including the outer $\sqrt{2d_a}$, equals
$$
 2\sqrt{d_ad_c}\,e^{irn\cdot X_a(t)}\int_0^t C_r(t-s)e^{-irn\cdot X_c(s)}dB_c^v(s)
$$
against $dB_a^u(t)$. The outer phase has modulus one and two Itô isometries give the bound, without assuming independence of these two integrals. Finite sums justify the product calculation. Uniform convergence of the covariance series for fixed $r$, the isometries and the uniform martingale second moments justify its limit. This proves the matrix assertion of (16).

For the scalar assertion use the longitudinal Itô identity for an electron, where $d_i=1$,
$$
 (r^2-i\omega_\ell)\int_0^\beta f_{i\ell}dt
    =ir\, n\cdot J_{i\ell}-f_{i\ell}(\beta)+f_{i\ell}(0).
$$
Consequently $H_{i\ell}=i m_\ell\,n\cdot J_{i\ell}+E_{i\ell}$, where
$$
 m_\ell=\frac{r^2}{r^2-i\omega_\ell},\qquad |E_{i\ell}|\le2/r,\qquad
 |m_\ell-1|^2=\frac{\omega_\ell^2}{r^4+\omega_\ell^2}.
$$
For $r\ge1$ the mass $\sum w_\ell |m_\ell-1|^2$ is $O_\beta(1/r)$. For $|\omega_\ell|\le r^2$ each term is at most $2/(\beta r^3)$ and there are $O_\beta(r^2)$ such indices. For the rest sum $2r/(\beta\omega_\ell^2)$. The uniform second moment bound for $J_{i\ell}$ proves
$$
 \mathbb E\sum_\ell w_\ell |H_{i\ell}-i n\cdot J_{i\ell}|^2\ \longrightarrow 0 .
$$
Weighted Cauchy–Schwarz reduces $D_{ij}$ to $n^{\mathsf T}Q_{ij}n$ with vanishing $L^1$ error. This finishes (16), including the endpoint contribution for exchanged particles.

The convergence also holds in $L^2$. Indeed the same longitudinal identity bounds $|H_{i\ell}|\le |J_{i\ell}|+2$ for $r\ge1$. The uniform moments of the $J$'s, Hölder and the bounded sum of weights give uniform $L^4$ bounds for $Q_{ac}, D_{ij}$. Interpolate with $L^1$. Thus (16) can be integrated against $\mathbf1_D e^{-g^2V}$ by Cauchy–Schwarz and Section 2, uniformly before the remaining endpoint and angular integrations.

## 8. Nonconstancy for every container

Insert (16) into (15), keeping all spin factors and permutation signs. Each electron contributes $-2\beta$ from the orbital term and $+2\beta$ from spin. Each nucleus contributes $-2\beta Z^2/M$ from its orbital term alone. Off-diagonal terms vanish. These constants multiply the entire signed matter trace. Hence
$$
 \lim_{r\to\infty}\mathcal F_K(r)
    =-\frac{8\pi\beta K Z^2}{M}\, R_{\rm C}<0 .                              \tag{17}
$$
But the constancy assumption and Section 7.1 make the left side of the first line of (15) zero for every $1<b<b+\delta<200$. Divide by $\delta$ and send it to zero. Since $g^2 b>0$, continuity gives $\mathcal F_K(b)=0$ throughout $(1,200)$. Real analyticity from Section 7.2 would then give zero on $(0,\infty)$, contradicting (17). The large-radius calculation tests this auxiliary analytic function only. The physical cutoff in (9) remains fixed.

The continuous image in Section 5 is therefore a nondegenerate interval for each $K$ and each choice of parameters in B. No exceptional couplings or interchanges of the two thermodynamic limits are required. This proves B.

## 9. Scope and proof dependencies

The sharp and modified cutoffs define identical continuum form factors as Lebesgue equivalence classes. They need not define the same finite-volume approximations. The disproof is specific to the point-sampled quantifiers in PC-595. Section 4 supplies a sufficient condition for a well-defined first limit, including the usual sharp and smooth choices. It supplies no subadditivity or uniform estimate producing the second limit for those choices. No claim is made about removal of the ultraviolet cutoff or machine formalization of the analytic proof.

The external analytic inputs are the scalar magnetic kernel theorem cited in Section 2, the elementary harmonic oscillator heat kernel and free thermal trace, and standard tools of analysis and probability (quadratic form closure and form perturbation, min–max, Hardy's inequality, Brownian bridge conditioning, Itô calculus, Gaussian integration and the identity theorem). The spin extension, field normalization, convergence estimates and separation arguments are given above. The accompanying program audits finite identities and the strict rational bounds. The mathematical arguments concerning infinite-dimensional limits require the text.
