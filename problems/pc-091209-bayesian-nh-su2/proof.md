# Two Bell pairs attain the Bayesian Nagaoka–Hayashi bound (OP-0036, issue #10836)

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 0. Result

**Theorem 1.** For the experiment in the problem statement,

```math
R_{\rm phys}=R_{\rm NH}=0.104764107695067939126725015935\ldots
```

The infimum over measurements is attained. One optimal POVM has 17 outcomes:

- one outcome reports $t=0$;
- twelve outcomes report $t=r_0n$, with $n$ a vertex of a regular icosahedron;
- four outcomes report $t=r_1n$, with $n$ a vertex of a regular tetrahedron.

The radii are $r_0=0.281378134532\ldots$ and $r_1=0.120595221436\ldots$. Both are below $\pi/4$.

So the answer to the question is **yes, equality holds**. The proof gives an explicit POVM and an explicit NH dual point with the same cost. The dual point is a sum of squares, valid for all $t\in\mathbb R^3$. No grid is used.

**Theorem 2.** The same equality holds for the same prior when the weights $\frac12,\frac12$ in $\Lambda_\theta$ are replaced by $\eta,1-\eta$, for each $`\eta\in\{0.1,0.2,\dots,0.9\}`$.

`verify_all.py` (Python standard library only) checks each algebraic identity exactly. It checks each inequality with outward-rounded rational intervals.

## 1. The state in a real basis

Write $\theta=\varphi n$ with $|n|=1$, $c=\cos\varphi$, $s=\sin\varphi$. Then $`U_\theta=c-is\,n\cdot\sigma`$. Put

```math
E_0=|\Phi\rangle,\qquad E_j=-i(1\otimes\sigma_j)|\Phi\rangle\quad(j=1,2,3).
```

This is an orthonormal basis of one pair. In this basis

```math
(1\otimes U_\theta)|\Phi\rangle=v:=(c,\;s\,n)\in\mathbb R^4 .
```

The depolarized part of the channel gives $1/4$ on one pair. Hence, with $\eta=\frac12$,
$$\rho_\theta=\big(\eta\,vv^T+\tfrac{1-\eta}{4}1\big)^{\otimes2}
=w_2\,(vv^T)^{\otimes2}+w_1\,(vv^T\otimes1+1\otimes vv^T)+w_0\,1,$$

```math
w_2=\eta^2=\tfrac14,\qquad w_1=\tfrac{\eta(1-\eta)}4=\tfrac1{16},\qquad w_0=\tfrac{(1-\eta)^2}{16}=\tfrac1{64}.
```

All these matrices are real symmetric. A vector of $\mathcal H$ is a $4\times4$ array $X=(X_{\alpha\beta})$, the coefficients in $`E_\alpha\otimes E_\beta`$. I use real $X$ to define quadratic forms. A real symmetric matrix that is positive on real vectors is positive on complex vectors.

**Coordinates.** For $`i,j\in\{1,2,3\}`$:

- $a=X_{00}$ and $`u_i=X_{0i}+X_{i0}`$;
- $`S_{ij}=\frac12(X_{ij}+X_{ji})`$, $`\tau=\mathrm{tr}\,S`$, $d=S-\frac\tau31$;
- $`p_i=X_{0i}-X_{i0}`$ and $`q_i=\sum_{jk}\epsilon_{ijk}X_{jk}`$.

They satisfy

```math
|X|^2=a^2+\tfrac13\tau^2+\tfrac12|u|^2+|d|^2+\tfrac12|p|^2+\tfrac12|q|^2. \tag{1}
```

The part $(a,\tau,u,d)$ is the symmetric subspace, of dimension $1+1+3+5$. The part $(p,q)$ is the antisymmetric subspace, of dimension $3+3$.

## 2. The moments $A$ and $B_i$

Average first over $n\in S^2$, then over $\varphi$ with density $3\varphi^2/R^3$ on $[0,R]$. Put $m_{ij}=\langle c^is^j\rangle$ and $g_{ij}=\langle\varphi c^is^j\rangle$. Then

```math
X^TAX=A_{11}a^2+2A_{12}a\tau+A_{22}\tau^2+\tfrac{a_v}2|u|^2+a_d|d|^2+\tfrac{a_p}2|p|^2+\tfrac{a_q}2|q|^2,\tag{2}
```

```math
X^T(t\cdot B)X=2(t\cdot u)(b_1a+b_2\tau)+2b_d\,u\cdot dt+b_q\,t\cdot(p\times q).\tag{3}
```

The coefficients are
$$\begin{aligned}
A_{11}&=w_2m_{40}+2w_1m_{20}+w_0, & A_{12}&=\tfrac13w_2m_{22}, & A_{22}&=\tfrac19w_2m_{04}+\tfrac29w_1m_{02}+\tfrac13w_0,\\
a_v&=\tfrac23w_2m_{22}+w_1(m_{20}+\tfrac13m_{02})+w_0, & a_d&=\tfrac2{15}w_2m_{04}+\tfrac23w_1m_{02}+w_0,\\
a_p&=w_1(m_{20}+\tfrac13m_{02})+w_0, & a_q&=\tfrac23w_1m_{02}+w_0,\\
b_1&=\tfrac13(w_2g_{31}+w_1g_{11}), & b_2&=\tfrac19(w_2g_{13}+w_1g_{11}),\\
b_d&=\tfrac2{15}w_2g_{13}+\tfrac13w_1g_{11}, & b_q&=\tfrac13w_1g_{11}.
\end{aligned}$$

For $R=\pi/4$ set
$$C_2=\tfrac3{R^3}\big(\tfrac{R^2}2-\tfrac14\big),\quad C_4=-\tfrac3{8R^2},\quad
S_2=\tfrac3{R^3}\big(\tfrac{3R^2}4-\tfrac38\big),\quad S_4=\tfrac3{R^3}\big(\tfrac{R^3}4-\tfrac{3R}{32}\big).$$
These are the averages of $\cos2\varphi$, $\cos4\varphi$, $\varphi\sin2\varphi$, $\varphi\sin4\varphi$. Then

```math
m_{20}=\tfrac{1+C_2}2,\ m_{02}=\tfrac{1-C_2}2,\ m_{40}=\tfrac{3+4C_2+C_4}8,\ m_{04}=\tfrac{3-4C_2+C_4}8,\ m_{22}=\tfrac{1-C_4}8,
```

```math
g_{11}=\tfrac{S_2}2,\quad g_{31}=\tfrac{S_2}4+\tfrac{S_4}8,\quad g_{13}=\tfrac{S_2}4-\tfrac{S_4}8 .
```

All coefficients lie in $\mathbb Q(\pi)$. The verifier checks (2) and (3) as polynomial identities on all 16 dimensions.

## 3. Sums of squares give NH lower bounds

**Lemma 1.** Let $Y$ be a real symmetric $16\times16$ matrix. Suppose that

```math
X^T\big(|t|^2A-2\,t\cdot B+Y\big)X=\sum_k\Big(c_{k0}\cdot X+\sum_{i=1}^3t_i\,c_{ki}\cdot X\Big)^2\qquad\forall\,t\in\mathbb R^3,\ X\in\mathbb R^{16},\tag{4}
```

with real vectors $`c_{k0},\dots,c_{k3}\in\mathbb R^{16}`$. Then $`R_{\rm NH}\ge\frac{\pi^2}{80}-\frac13\mathrm{Tr}\,Y`$.

*Proof.* Put $`Z_{\alpha\beta}=\sum_kc_{k\alpha}c_{k\beta}^T`$ for $`\alpha,\beta\in\{1,2,3,0\}`$. Then $Z=(Z_{\alpha\beta})\succeq0$. Compare coefficients in (4). This gives

```math
\tfrac12(Z_{ij}+Z_{ji})=\delta_{ij}A,\qquad Z_{0i}+Z_{i0}=-2B_i,\qquad Z_{00}=Y.
```

Let $(L,X)$ be NH feasible, where $X_i$ now denotes the NH variables. Both block matrices are positive, so the trace of their product is nonnegative:

```math
0\le\sum_{ij}\mathrm{Tr}(Z_{ij}L_{ji})+\sum_i\mathrm{Tr}\big((Z_{0i}+Z_{i0})X_i\big)+\mathrm{Tr}\,Y .
```

Because $`L_{ij}=L_{ji}`$, the first sum equals $`\sum_{ij}\mathrm{Tr}\big(\frac12(Z_{ij}+Z_{ji})L_{ij}\big)=\sum_i\mathrm{Tr}(AL_{ii})`$. Hence $`\sum_i\mathrm{Tr}(AL_{ii}-2B_iX_i)\ge-\mathrm{Tr}\,Y`$. $\square$

## 4. The explicit sum of squares

Take $`\kappa>0`$ and define

```math
\mu=\frac{2b_d}{5\kappa}-\frac{a_d}2,\qquad \lambda=3a_v-10\mu,\qquad r_1=\frac{2b_q}{a_p+a_q}.\tag{5}
```

Let $`(\phi_1,\phi_2)`$ solve the linear system

```math
(A_{11}+\lambda)\phi_1+3A_{12}\phi_2=2b_1,\qquad A_{12}\phi_1+(3A_{22}+\lambda)\phi_2=2b_2 .\tag{6}
```

Write $`(t\odot u)_{ij}=\frac12(t_iu_j+t_ju_i)-\frac13\delta_{ij}t\cdot u`$. Write $`\mathrm{Sym}([t]_\times d)`$ for the symmetric part of the matrix whose columns are $t\times(\text{column of }d)$.

**Proposition 2.** With (5) and (6), for all real $t$ and $X$,
$$\begin{aligned}
X^T(|t|^2A&-2t\cdot B+Y)X=\;6\lambda\big(\phi_1a+\phi_2\tau-\tfrac16t\cdot u\big)^2+\tfrac52\mu\,\big|2\kappa d-t\odot u\big|^2+\tfrac14(2a_v-5\mu)\,|t\times u|^2\\
&+A_{11}|ta-\phi_1u|^2+2A_{12}(ta-\phi_1u)\cdot(t\tau-3\phi_2u)+A_{22}|t\tau-3\phi_2u|^2\\
&+\tfrac32a_d\big|dt-\tfrac53\kappa u\big|^2+a_d\big|\mathrm{Sym}([t]_\times d)\big|^2\\
&+\tfrac{a_p}2(t\cdot p)^2+\tfrac{a_q}2(t\cdot q)^2+\tfrac{a_p}2|t\times p-r_1q|^2+\tfrac{a_q}2|t\times q+r_1p|^2 ,
\end{aligned}\tag{7}$$
where $X^TYX$ is the value of the right side at $t=0$. Its trace is

```math
\begin{aligned}\mathrm{Tr}\,Y=\;&6\lambda(\phi_1^2+3\phi_2^2)+50\mu\kappa^2+6(A_{11}\phi_1^2+6A_{12}\phi_1\phi_2+9A_{22}\phi_2^2)\\&+25a_d\kappa^2+3r_1^2(a_p+a_q).\end{aligned}
```

*Proof.* Expand the right side and compare terms.

1. $(t\cdot u)a$ and $(t\cdot u)\tau$: the two equations (6).
2. $u\cdot dt$: $`10\mu\kappa+5a_d\kappa=4b_d`$, which is the first part of (5).
3. $|t|^2|u|^2$: use $|t\odot u|^2=\frac12|t|^2|u|^2+\frac16(t\cdot u)^2$ and $|t\times u|^2=|t|^2|u|^2-(t\cdot u)^2$. The coefficient is $`\frac54\mu+\frac14(2a_v-5\mu)=\frac{a_v}2`$.
4. $(t\cdot u)^2$: the coefficient is $`\frac\lambda6+\frac5{12}\mu-\frac14(2a_v-5\mu)=\frac16(\lambda+10\mu-3a_v)=0`$.
5. $|t|^2|d|^2$: use $`|t|^2|d|^2=\frac32|dt|^2+|\mathrm{Sym}([t]_\times d)|^2`$ for symmetric traceless $d$.
6. $t\cdot(p\times q)$: the coefficient is $`-r_1(a_p+a_q)=-2b_q`$.

The remaining terms match directly. The verifier checks (7) as an exact polynomial identity. $\square$

**Corollary 3.** Suppose that at some $`\kappa>0`$

```math
\lambda>0,\quad\mu>0,\quad2a_v-5\mu>0,\quad a_d,a_p,a_q>0,\quad A_{11}>0,\quad A_{11}A_{22}>A_{12}^2 .\tag{8}
```

Then the right side of (7) is a sum of squares, and $`R_{\rm NH}\ge\frac{\pi^2}{80}-\frac13\mathrm{Tr}\,Y(\kappa)`$.

## 5. The measurement

Take real $`f_1,F_2`$ with $`f_1^2+3F_2^2=1`$. For a unit vector $n$ let $\psi_n$ be the symmetric vector with coordinates

```math
a=f_1,\qquad\tau=3F_2,\qquad u=\sqrt6\,n,\qquad d=\sqrt{\tfrac{15}2}\,\big(nn^T-\tfrac131\big),\qquad p=q=0 .
```

By (1), $|\psi_n|^2=1+3+5=9$. Let $e$ be the unit vector in the $(a,\tau)$ plane with $a=\sqrt3F_2$, $\tau=-\sqrt3f_1$. It is orthogonal to every $\psi_n$.

Let $S_n$ be the projector on the two-dimensional antisymmetric subspace $`\{(p,q):p\perp n,\ q=n\times p\}`$. Define:

| outcome | operator | estimate |
|---|---|---|
| $0$ | $`\lvert e\rangle\langle e\rvert`$ | $t=0$ |
| $n\in$ icosahedron (12) | $`\frac1{12}\lvert\psi_n\rangle\langle\psi_n\rvert`$ | $t=r_0n$ |
| $n\in$ tetrahedron (4) | $\frac34S_n$ | $t=r_1n$ |

**Lemma 4.** These 17 operators are positive and sum to $1_{16}$.

*Proof.* The entries of $`|\psi_n\rangle\langle\psi_n|`$ are polynomials in $n$ of degree at most 4. The icosahedron is a spherical 5-design, so its average equals the average over $S^2$. The components of $\psi_n$ have angular momenta $0,1,2$. The sphere average is therefore block diagonal. It equals the projector on $`(f_1,F_2)`$ plus the identities on the $u$ and $d$ spaces. Adding $|e\rangle\langle e|$ completes the symmetric subspace.

For $S_n$, the degree is 2 and the tetrahedron is a 2-design. The average of $S_n$ is $\frac13$ times the identity on the antisymmetric subspace. The $p$–$q$ cross term is odd in $n$ and vanishes. The total weight is $4\cdot\frac34=3$. $\square$

**Lemma 5.** Let $`\kappa>0`$ satisfy (6) and

```math
G(\kappa):=6(\phi_1^2+3\phi_2^2)-5\kappa^2=0 .\tag{9}
```

Set $`r_0=\sqrt5\,\kappa`$ and $`(f_1,F_2)=\frac{\sqrt6}{r_0}(\phi_1,\phi_2)`$. Then $`f_1^2+3F_2^2=1`$. Every square in (7) vanishes on each outcome of the POVM, at its reported $t$.

*Proof.*

- **At $t=r_0n$ and $X=\psi_n$.** Here $`\phi_1a+\phi_2\tau=\frac{r_0}{\sqrt6}(f_1^2+3F_2^2)=\frac{r_0}{\sqrt6}=\frac16t\cdot u`$. Next, $`ta=r_0f_1n=\phi_1u`$ and $`t\tau=3r_0F_2n=3\phi_2u`$. Also $`2\kappa d=\sqrt{30}\,\kappa(nn^T-\frac13)=t\odot u`$. Also $`dt=\frac23\sqrt{\frac{15}2}\,r_0n=\frac53\kappa\sqrt6\,n=\frac53\kappa u`$. Finally $t\times u=0$ and $`\mathrm{Sym}([n]_\times nn^T)=0`$.
- **At $t=0$ and $X=e$.** The first square is proportional to $`(f_1,F_2)\cdot(\sqrt3F_2,-\sqrt3f_1)=0`$. Each other term contains only $t$, $u$, $d$, $p$ or $q$.
- **At $t=r_1n$ on the range of $S_n$.** Here $n\cdot p=n\cdot q=0$, $t\times p=r_1q$, and $`t\times q=r_1n\times(n\times p)=-r_1p`$. $\square$

## 6. Proof of Theorem 1

**Step 1: a good $\kappa$ exists.** On $[0.1258,0.1259]$ the determinant of (6) is positive, so $G$ is continuous. Interval arithmetic gives opposite signs of $G$ at the two ends. So $G$ has a root $`\kappa^*`$ there.

**Step 2: positivity.** Interval arithmetic on the whole bracket gives

```math
\lambda>0.1746,\quad\mu>0.0120,\quad2a_v-5\mu>0.1365,\quad A_{11}>0.2207,\quad A_{11}A_{22}-A_{12}^2>0.0025,
```

```math
a_d>0.0328,\quad a_p>0.0648,\quad a_q>0.0289 .
```

So (8) holds at $`\kappa^*`$. Corollary 3 gives $`R_{\rm NH}\ge\frac{\pi^2}{80}-\frac13\mathrm{Tr}\,Y`$.

**Step 3: matching cost.** Let $M_k$ and $t_k$ be the POVM of Section 5 at $`\kappa^*`$. By Lemma 5,

```math
0=\sum_k\mathrm{Tr}\big[M_k(|t_k|^2A-2t_k\cdot B+Y)\big].
```

By Lemma 4, $`\sum_k\mathrm{Tr}(M_kY)=\mathrm{Tr}\,Y`$. So the risk of this POVM is

```math
\frac{\pi^2}{80}+\frac13\sum_k\mathrm{Tr}\big[M_k(|t_k|^2A-2t_k\cdot B)\big]=\frac{\pi^2}{80}-\frac13\mathrm{Tr}\,Y .
```

The estimates satisfy $`0<r_1<r_0<\pi/4`$, so they lie in $D$.

**Step 4: conclusion.**

```math
\frac{\pi^2}{80}-\frac13\mathrm{Tr}\,Y\le R_{\rm NH}\le R_{\rm phys}\le\frac{\pi^2}{80}-\frac13\mathrm{Tr}\,Y .\qquad\blacksquare
```

### Values

| quantity | value |
|---|---|
| $`\kappa^*`$ | $0.125836127239183786571860365577\ldots$ |
| $`r_0=\sqrt5\kappa^*`$ | $0.281378134532127884601117386603\ldots$ |
| $r_1$ | $0.120595221436389516124782210473\ldots$ |
| $f_1$ | $0.841828687860512638073932316038\ldots$ |
| $\sqrt3F_2$ | $0.539744810345636933152431617713\ldots$ |
| $`R_{\rm phys}=R_{\rm NH}`$ | $0.104764107695067939126725015935\ldots$ |

An equivalent form of the risk uses

```math
D_0=A_{11}f_1^2+6A_{12}f_1F_2+9A_{22}F_2^2+3a_v+5a_d,\qquad N_0=2\sqrt6(b_1f_1+3b_2F_2)+4\sqrt5\,b_d .
```

The cost of the POVM for free $`r_0,r_1`$ is $`r_0^2D_0-2r_0N_0+3r_1^2(a_p+a_q)-12r_1b_q`$. The optimal radii are its stationary points $`r_0=N_0/D_0`$ and $`r_1=2b_q/(a_p+a_q)`$. Therefore

```math
R_{\rm phys}=\frac{\pi^2}{80}-\frac13\Big[\frac{N_0^2}{D_0}+\frac{12b_q^2}{a_p+a_q}\Big].
```

The relation $`r_0=N_0/D_0`$ follows from (5), (6) and (9). Contract (6) with $`(f_1,3F_2)`$ and use $`\lambda=3a_v+5a_d-4b_d/\kappa`$.

**The number is algebraic over $\mathbb Q(\pi)$.** Put $`\Lambda=(3a_v+5a_d)\kappa-4b_d=\kappa\lambda`$ and
$$\begin{aligned}
\Delta&=(A_{11}\kappa+\Lambda)(3A_{22}\kappa+\Lambda)-3A_{12}^2\kappa^2,\\
P_1&=b_1(3A_{22}\kappa+\Lambda)-3b_2A_{12}\kappa,\\
P_2&=b_2(A_{11}\kappa+\Lambda)-b_1A_{12}\kappa .
\end{aligned}$$
Then $`\phi_i=2\kappa P_i/\Delta`$, and (9) becomes a quartic equation for $\kappa$ with coefficients in $\mathbb Q(\pi)$:

```math
5\Delta^2=24(P_1^2+3P_2^2).
```

$`\mathrm{Tr}\,Y`$ is a rational function of $\kappa$ over $\mathbb Q(\pi)$. So $R_{\rm phys}$ has degree at most 4 over $\mathbb Q(\pi)$.

### A two-sided bound without the root

Corollary 3 holds at every $\kappa$ that satisfies (8). Lemma 4 holds for every unit $`(f_1,F_2)`$ and all radii. So one rational $\kappa$ and one rational POVM parameter set give independent bounds. The verifier obtains

```math
0.1047641076950679391267250159348454\le R_{\rm NH}\le R_{\rm phys}\le0.1047641076950679391267250159355704 .
```

This step does not use the existence of $`\kappa^*`$.

## 7. Proof of Theorem 2

Sections 1–5 hold for every $\eta\in(0,1)$. Only $`w_0,w_1,w_2`$ change. For each listed $\eta$ the verifier finds a certified sign change of $G$. It checks (8) and the positive determinant on the refined bracket. It checks that $r_0$ and $r_1$ are below $\pi/4$. The argument of Section 6 then applies. $\square$

| $\eta$ | $`R_{\rm phys}=R_{\rm NH}`$ | $\eta$ | $`R_{\rm phys}=R_{\rm NH}`$ |
|---|---|---|---|
| 0.1 | 0.122563869026351… | 0.6 | 0.097581376375765… |
| 0.2 | 0.120174792053992… | 0.7 | 0.089790663642526… |
| 0.3 | 0.116294907882151… | 0.8 | 0.081623924679151… |
| 0.4 | 0.111085311265901… | 0.9 | 0.073273811009227… |
| 0.5 | 0.104764107695067… | | |

## 8. Why there is no gap here

For a general state family, $R_{\rm phys}$ asks for $|t|^2A-2t\cdot B+Y\succeq0$ for all $t$. The NH bound asks for the stronger property that this form is a sum of squares in $(t,X)$. The two can differ for three parameters. In this experiment the optimal $Y$ is rotation invariant, and the optimal form splits into the squares in (7).

## 9. What is proved and what stays open

**Proved.**

- Equality for the stated problem, with an explicit optimal POVM of 17 outcomes and an explicit dual point.
- Equality for the nine listed visibilities $\eta$ at $R=\pi/4$.
- A sufficient condition for equality at any $\eta\in(0,1)$ and any radial prior with bounded support in a ball: (8) and (9) hold at some $`\kappa>0`$. The moments $`m_{ij},g_{ij}`$ must be recomputed for that prior. Radii outside the ball are projected onto it, which cannot raise the risk.

**Not proved here.**

- Equality for every $\eta$ or every radius $R$.
- Uniqueness of the optimal POVM, or that 17 is the smallest number of outcomes.
- Any statement about other probes, more channel uses, or $\eta=1$. At $\eta=1$ the antisymmetric block of $\rho_\theta$ is zero and (5) must be changed.

## 10. Comparison with the literature

- **Suzuki [2]** proved the lower bound $`R_{\rm NH}\le R_{\rm phys}`$. This proof uses that bound and does not extend it.
- **Bia and Gagatsos [1]** (arXiv v2, HTML version, Secs. V–VI) computed the NH bound and a collective strategy for this Bell probe with semidefinite programs. They already use rotational covariance: seed operators that commute with $J_z$, and an NH program split by total spin. Their estimates lie on a radial grid. The covariant reduction is therefore not new here.
- They report a difference of $9.6\times10^{-6}$ at 21 radial points and below $10^{-6}$ for at least 170 points. They write "we do not prove attainment" and call the coincidence numerical evidence. They print no value of the bound for this probe, so there is no printed number to compare with $0.1047641\ldots$.
- **New here, relative to [1] and [2]:** the explicit sum of squares (7), the explicit 17-outcome POVM, the matching of their costs, and the resulting equality proof. Theorem 1 agrees with the numerical evidence in [1]. The optimal strategy needs only the three radii $`0,r_1,r_0`$. A uniform radial grid does not contain them in general, which is consistent with a residual that shrinks as the grid is refined.
- I did not make an exhaustive literature search for later attainment results.

**Exploratory numerics (not part of the proof).** Floating-point semidefinite programs suggested the form of the solution. An NH program on the full $64\times64$ matrix, without symmetry reduction, gave $0.1047641077$. The risk of the 17-outcome POVM, computed from complex matrices in the computational basis with quadrature over $\theta$, gave $0.104764107695068$.

[1] L. Bia and C. N. Gagatsos, *Phys. Rev. A* **114**, 052401 (2026), arXiv:2607.15398v2.
[2] J. Suzuki, *IEICE Trans. Fundamentals* **E107.A** (3), 510–518 (2024), arXiv:2302.14223v2.

## 11. How to check

Run `python3 verify_all.py`. It uses one thread, a few MB of memory and a few seconds. It exits with status 0 only if all 50 checks pass. The checks include these negative controls:

- the opposite sign of the $p$–$q$ coupling;
- the identity (7) without the $|t\times u|^2$ term, and with $b_d$ changed by 0.1%;
- octahedral directions in place of icosahedral ones;
- the doubled radius $2r_0$;
- $\kappa=0.07$, which is not dual feasible, and $\kappa=0.127$, which is feasible but not optimal;
- a POVM with $f=(1,0)$, which is worse by more than $10^{-4}$;
- a claimed gap of $10^{-6}$.

The verifier does not re-prove Lemma 1, the use of the intermediate value theorem, or the standard fact $`R_{\rm NH}\le R_{\rm phys}`$. These are short written arguments.
