# OP-0049: stellar phase information recoverable with two shared photons and passive optics

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Status: PARTIAL.** The exact value of $\eta_*$ is not proved. What is proved:

| | Statement | Method |
|---|---|---|
| Theorem 1 | $\eta_*\ge \eta_{\rm F}:=\dfrac{16-4\sqrt7}{9}=0.601888\ldots$ | exact algebra |
| Theorem 2 | If every nonzero row of $U$ and of $V$ has three entries of equal modulus ("balanced" circuits, any number of ports), then $\eta\le\eta_{\rm F}$. This is sharp. | exact sum of squares over $\mathbb Q(\sqrt7)$ |
| Theorem 3 | For **all** isometries $U,V$ and all port numbers, $\eta\le \frac{688596145623}{1099511627776} < 0.626275$ | exact sum of squares over $\mathbb Q$ |

Hence

$$0.601888\ldots=\frac{16-4\sqrt7}{9}\;\le\;\eta_*\;\le\; 0.626275\;<\;\frac23 .$$

Consequences.

* The quantum bound $N/(N+1)=2/3$ is not attained for $N=2$ at $r=1/2$, and no sequence of fixed local passive circuits approaches it.
* The tuned Fourier circuit is optimal among balanced circuits. A better circuit, if one exists, must have a row with unequal moduli.
* The open interval shrinks from length $0.06478$ to $0.02439$.

Section 6 lists numerical evidence that $\eta_*=\eta_{\rm F}$. That evidence is not a proof.

---

## 1. Reduction to three-vector integrals

**Notation.** $u,v,w\in\mathbb C^3$ have components $0,1,2$. Define

$$f_0=v_1w_2+v_2w_1,\quad f_1=v_0w_2+v_2w_0,\quad f_2=v_0w_1+v_1w_0,$$
$$\alpha(u;v,w)=u_0f_0,\qquad \beta(u;v,w)=u_1f_1+u_2f_2,\qquad C=\alpha\bar\beta,\qquad D=\tfrac12(|\alpha|^2+|\beta|^2)+\tfrac12\operatorname{Re}C .$$

Here $4D=|\alpha|^2+|\beta|^2+|\alpha+\beta|^2\ge0$, and $D=0$ only if $\alpha=\beta=0$. Put $\Phi=(\operatorname{Im}C)^2/D$, with $\Phi=0$ when $D=0$. $\Phi$ is invariant under $\alpha\leftrightarrow\beta$. It scales as $\Phi\to|s|^2\Phi$ when $(\alpha,\beta)\to s(\alpha,\beta)$.

**Lemma 1.** Let $u_i$ be the rows of $U$ and $v_j$ the rows of $V$. Then

$$\eta(U,V)=\frac18\sum_{i}\sum_{j,k}\Phi(u_i;v_j,v_k)+\frac18\sum_{j}\sum_{i,k}\Phi(v_j;u_i,u_k).$$

*Proof.* Sort count patterns by the number $n_A$ of photons at site $A$.

* $n_A=3$. Input $|B\rangle|\chi\rangle$ has a photon at $B$, so $\beta_z=0$ and $C_z=0$. $n_A=0$ is the same with $\alpha_z=0$. Both contribute $0$.
* $n_A=1$. Take a click at $A$-port $i$ and clicks at $B$-ports $j,k$. Input $|A\rangle|\chi\rangle$ contributes only through $\frac12a_0^\dagger b_1^\dagger b_2^\dagger$. Input $|B\rangle|\chi\rangle$ contributes through $\frac12b_0^\dagger(a_1^\dagger b_2^\dagger+a_2^\dagger b_1^\dagger)$. For $j\ne k$ the amplitudes are $\frac12\alpha(u_i;v_j,v_k)$ and $\frac12\beta(u_i;v_j,v_k)$. For $j=k$ the monomial coefficient is half of that, and the Fock factor is $\sqrt{2!}$, so the amplitudes are $\frac1{2\sqrt2}\alpha$ and $\frac1{2\sqrt2}\beta$. Therefore a pattern with $j\neq k$ contributes $\frac14\Phi$, and a pattern with $j=k$ contributes $\frac18\Phi$. Summing over ordered pairs $(j,k)$ gives $\frac18\sum_{i,j,k}\Phi(u_i;v_j,v_k)$.
* $n_A=2$. The same computation holds with $U\leftrightarrow V$ and $\alpha\leftrightarrow\beta$, and $\Phi$ is unchanged by $\alpha\leftrightarrow\beta$. $\square$

**Isotropy.** Orthonormal columns mean $\sum_i u_{ia}\overline{u_{ib}}=\delta_{ab}$. Write a nonzero row as $u_i=\sqrt{\omega_i}\,\hat u_i$ with $|\hat u_i|=1$. Then

$$\sum_i\omega_i=3,\qquad \sum_i\omega_i\,\hat u_{ia}\overline{\hat u_{ib}}=\delta_{ab}. \tag{1}$$

The same holds for $V$. Vacuum modes only add rows, so (1) covers every finite extension.

**Null functions.** Let $T(x)$ be a linear combination of $x_a\bar x_b$ $(a\neq b)$ and $|x_a|^2-|x_2|^2$. By (1), $\sum_i\omega_iT(\hat u_i)=0$. So a function of the form $T(u)\,g(v,w)$, $T(v)\,g(u,w)$ or $T(w)\,g(u,v)$, evaluated at unit vectors, has zero sum against the three product weights. Here $g$ is **arbitrary**. This is the only property of the circuits that the upper bounds use.

**Principle.** Suppose that for unit vectors
$$\Phi(u;v,w)\le\kappa+(\text{sum of null functions}).\tag{2}$$
Then each of the two sums in Lemma 1 is at most $27\kappa$, and $\eta\le\frac{2}{8}\,27\,\kappa=\frac{27}{4}\kappa$.

## 2. Lower bound (Theorem 1)

Take $U=F_3\,\mathrm{diag}(e^{-i\delta},1,1)$, $V=F_3$, $c=\cos\delta=8-3\sqrt7$, $\sin^2\delta=1-c^2=48\sqrt7-126$.

For this circuit $\beta/\alpha\in\{2e^{i\delta},-e^{i\delta}\}$ in every pattern of the two interfering sectors. The verifier expands the creation operators in the algebra $\mathbb Q(\sqrt7)[\sin\delta,i,\sqrt3]$. It checks that the columns are orthonormal, that the probabilities sum to 1, and that the information is exactly $\frac{16-4\sqrt7}{9}$. $\square$

## 3. How the upper-bound certificates work

Let $N'\ge0$ be a polynomial in $u,v,w$ and their conjugates that equals $1$ on the vectors considered. Consider the quadratic in a real variable $t$

$$P(t)=R+2t\,N'\operatorname{Im}C+t^2N'D. \tag{3}$$

If $P(t)\ge0$ for all real $t$, then $R\ge0$ and $N'^2(\operatorname{Im}C)^2\le R\,N'D$. So $\Phi\le R$ where $N'=1$. (If $D=0$ then $\Phi=0\le R$.)

Nonnegativity of $P$ is shown by a finite sum of squares:

$$P=\Big\langle\ \sum_{b}y_b^\dagger H_b\,y_b\ \Big\rangle_G,\qquad y_b=\big(m^{(b)}_0,\ i\,t\,m^{(b)}_1\big),\qquad H_b=H_b^{\mathsf T}\ \text{real},\ H_b\succeq0. \tag{4}$$

* $m_0^{(b)}$ is a list of monomials in $u,\bar u,v,\bar v,w,\bar w$.
* $m_1^{(b)}$ is a list of polynomials that vanish where $\alpha=\beta=0$: monomial multiples of $\alpha,\bar\alpha,\beta,\bar\beta$, and in Theorem 3 also of $\bar u_0f_0$ and $u_0\bar f_0$.
* $\langle\cdot\rangle_G$ is the average over the group $G$ of order 8 generated by $v\leftrightarrow w$, by the exchange of components $1\leftrightarrow2$ in all three vectors, and by complex conjugation of all vectors together with $t\to-t$.

$G$ leaves $D$ and $t\operatorname{Im}C$ unchanged, and it maps null functions to null functions. Each term $y^\dagger Hy$ is nonnegative at every point, and so is its average. The cross terms are $-2t\operatorname{Im}(\overline{m_{0,k}}\,m_{1,l})H_{kl}$. Therefore (4) is a finite list of linear identities among the entries of $H_b$, one for each $G$-orbit of monomials. The verifier checks all of them exactly.

**Positive definiteness check.** Floating point proposes a lower triangular $L$ and a number $\mu>0$. $L$ is rounded to integers over $2^{52}$. The residual $E=M-\mu I-LL^{\mathsf T}$ is then computed exactly, including the enclosure of $\sqrt7$. If every absolute row sum of $E$ is below $\mu$, then $M\succ0$.

## 4. Balanced circuits (Theorem 2)

**Theorem 2.** Let every nonzero row of $U$ and $V$ have three entries of equal modulus. Then $\eta(U,V)\le\frac{16-4\sqrt7}{9}$, for every number of ports. Equality holds for the tuned Fourier circuit.

*Proof.* Rescale each nonzero row to $x=(x_0,x_1,x_2)$ with $|x_a|=1$, with weight $\omega'_i=\omega_i/3$. The weights now sum to $1$. A common phase of $x$ does not change $\Phi$, so $\Phi$ is a function of the ratios $x_1/x_0,x_2/x_0$ of the three vectors, that is, of a point of a torus $\mathbb T^6$. By (1), the weighted sums of $x_1/x_0$, $x_2/x_0$, $x_1/x_2$ and of their conjugates vanish. So a torus character is null if, in at least one of the three vectors, its exponent pair lies in
$$E=\{\pm(1,0),\ \pm(0,1),\ \pm(1,-1)\}.$$

The file `cert_flat.json` gives (4) with $N'=1$ and $H_b=W_b^{\mathsf T}S_bW_b$ (rows of $W_b$ are the listed vectors). $W_b$ and $S_b$ have entries in $\mathbb Q(\sqrt7)$, and $S_b\succ0$. There are 12 blocks, the largest $S_b$ is $49\times49$. The verifier confirms:

1. the $t^1$ and $t^2$ parts of (4) equal $2t\operatorname{Im}C$ and $t^2D$;
2. the constant term of $R$ is exactly $\kappa=\frac{64-16\sqrt7}{9}$;
3. every other character of $R$ is null.

So $\Phi\le R=\kappa+(\text{null})$ on the torus. The three weights now have total mass 1, so each sum in Lemma 1 is at most $\kappa$, and $\eta\le\frac28\kappa=\frac{16-4\sqrt7}9$. Equality is Theorem 1. $\square$

*Remark (why $W_b$ appears).* Equality forces every $y_b^\dagger H_by_b$ to vanish at the Fourier points. The rows of $W_b$ span the exact orthogonal complement of those vectors $y_b$. On that complement the solution is strictly positive. This is why a certificate with no loss at all could be made exact.

## 5. All circuits (Theorem 3)

**Theorem 3.** For all $U,V$ with three orthonormal columns and any finite numbers of rows,
$$\eta(U,V)\le\frac{27}{4}\kappa=\frac{688596145623}{1099511627776}<0.626275 .$$

*Proof.* Let $(a,b)=(3,2)$ and
$$N'=|u|^{2(a-1)}|v|^{2(b-1)}|w|^{2(b-1)},\qquad N=|u|^2|v|^2|w|^2 .$$
The file `cert_universal.json` gives (4) with rational $H_b\succ0$ and

$$R=\kappa\,N'N+\Big\langle\sum_j c_j\,B_j\Big\rangle_G .$$

Each $B_j$ has one of two forms, where $T$ is a trace-free form $x_p\bar x_q$ $(p\ne q)$ or $|x_p|^2-|x_2|^2$:

* class A: $T(u)\,|u|^{2(a-1)}$ times a monomial of bidegree $(b,b)$ in $v$ and $(b,b)$ in $w$;
* class B: $T(v)\,|v|^{2(b-1)}$ times a monomial of bidegree $(a,a)$ in $u$ and $(b,b)$ in $w$.

The verifier rebuilds every $B_j$ from its label, so its class is checked and not assumed. At unit vectors $N=N'=1$ and each $B_j$ is a null function. The two sides of (4) agree identically as polynomials. So (2) holds with
$$\kappa=\frac{25503560949}{274877906944} .$$
There are 296 blocks, the largest is $171\times171$, and there are 405 null generators. By the Principle in Section 1, $\eta\le\frac{27}4\kappa$. $\square$

## 6. What is not proved, and numerical evidence

The remaining question is whether $\eta_*=\frac{16-4\sqrt7}{9}$ also for circuits with unequal moduli. The items below are floating-point observations. No theorem above depends on them.

* Local maximization over $U,V$ from random starts, for port numbers from $(3,3)$ up to $(9,9)$ and including $(3,9)$ and $(9,3)$, never exceeded $0.6018883$. The best value found was the Fourier value in every case.
* Consider the linear program that keeps only condition (1) for each of $u,v,w$ conditioned on the other two. Its optimum bounds $\eta$ from above on a chosen grid. In every converged run on a torus-invariant grid that contains the Fourier points, including grids with unequal moduli, its optimum was the Fourier value to solver accuracy. So the method of Section 3 may reach the exact value at a higher degree.
* Degree $(2,2)$ gives $0.63803$ and degree $(3,2)$ gives $0.62627$. The degree $(2,3)$ problem was started and stopped because of its running time.
* The visibility $r=1/2$ matters. At $r=0.95$ the numerical search found a 6-port pair with $\eta=0.623548$, above the best Fourier value $0.623397$. A full proof must therefore use the value of $r$.

## 7. Files and reproduction

* `verify_all.py` uses the Python standard library only and one thread. Run `python3 -IS -B -W error verify_all.py`. It exits with status 0 only if all checks pass and all negative controls are rejected.
* `cert_flat.json` and `cert_universal.json` are the certificates.
* `verification_output.txt` is the recorded output.

The certificates were found with a floating-point semidefinite solver and then rounded to exact numbers. The solver is not part of the proof.
