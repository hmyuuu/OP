# Sources and derivations

## 1. Sources and what was opened

| Source | Checked | Used for |
|---|---|---|
| Low, Yoder, Chuang, *Phys. Rev. A* **89**(2), 022341, 28 Feb 2014, [10.1103/PhysRevA.89.022341](https://doi.org/10.1103/PhysRevA.89.022341) | Crossref: `journal-article`, APS. DOI resolves to the APS abstract page. [MIT DSpace record](https://dspace.mit.edu/handle/1721.1/88731) opened. Main text read as arXiv:1307.2211v2 (15 Jan 2014). | Model, $L>n$, $L=2n$ sequences, the question of minimum $L$ |
| Low, Yoder, Chuang, *Phys. Rev. X* **6**(4), 041067, 28 Dec 2016, [10.1103/PhysRevX.6.041067](https://doi.org/10.1103/PhysRevX.6.041067) | Crossref: `journal-article`, APS. Section IV B read as arXiv:1603.03996v3. | $2n+1$ is optimal for the NOT gate |
| Gevorgyan, Vitanov, *Phys. Rev. A* **104**(1), 012609, 21 Jul 2021, [10.1103/PhysRevA.104.012609](https://doi.org/10.1103/PhysRevA.104.012609) | Crossref: `journal-article`, APS. Read in part as arXiv:2012.14692v1. | $2n+1$ pulses are still used for order $n$ |

**Limit of this check.** The APS site refused automated page reads (HTTP 403), and no open copy of the typeset PDFs could be downloaded. The text was read in the arXiv versions. The arXiv v2 of the first paper is dated six weeks before publication.

### Key passages (short quotes)

- PRA 89, 022341, Section III C: "With what minimum *L* is this possible, and is it of the linear length scaling *L* = O(*n*) suggested by our lower bound?"
- Same paper, Section III B: the lower bound is "tight to a constant factor". The argument there gives $L>n$. The paper counts $\lceil 3n/2\rceil$ independent real constraints, but does not state this as a lower bound.
- Same paper, Table I: length $2n$ is listed for $n\le12$ by analytic continuation, and as "conjectured" for $n>12$. Section IV C calls a proof for general angles "difficult".
- PRX 6, 041067, Section IV B: "This proves the *L* = 2*n* + 1 conjecture". The section treats only the target $`R_0(\pi)`$.

The 59 citing works that OpenAlex lists for the first paper were scanned by title. The two most relevant 2026 preprints were searched for a shorter length: arXiv:2612.18435 (universal π/2 pulses) and arXiv:2609.22728 (concatenation). Neither gives a bound on $L(n)$. Web searches on 28 December 2026 found none either.

## 2. Notation

$x=\pi\epsilon$, $y=\sin^2x$, $L=2m$, $0<\gamma<1$ (the proposal uses $\gamma=\frac14$). Write

```math
C(y)=\cos\gamma x,\qquad S(y)=\frac{\sin\gamma x}{\sin x\cos x},\qquad C'=-\tfrac\gamma2S,\qquad \gamma C=(1-2y)S+2y(1-y)S'.
```

A prime means $d/dy$. The two identities follow from $dy/dx=2\sin x\cos x$.

**From pulses to small rotations.** $`M_\phi(2\pi)=-e^{-ix\sigma_\phi}`$, and $`M_0(\pi/2)=e^{-i\pi X/4}e^{-ixX/4}`$. For even $L$ the signs cancel. Replacing $\phi$ by $\phi+\pi$ gives $`\prod_je^{ix\sigma_{\phi_j}}=e^{i\gamma xX}+O(x^{n+1})`$ with $\gamma=\frac14$. For odd $L$ the sign is wrong at $\epsilon=0$.

## 3. Lemma: pulses and polynomials

**Lemma.** Phases with $`\prod_{j=1}^{2m}e^{ix\sigma_{\phi_j}}=e^{i\gamma xX}+O(x^{n+1})`$ exist if and only if there are real polynomials $P$ (degree $\le m$) and $q$ (degree $\le m-1$) with

- (a) $P=\cos\gamma x+O(x^{n+1})$ and $\sin x\cos x\,q=\sin\gamma x+O(x^{n+1})$;
- (b) $R=1-P^2-y(1-y)q^2=O(y^{n+1})$;
- (c) $R\ge0$ on $[0,1]$.

*Pulses give polynomials.* Expand the product. It has the form $`U=P\,I+i[\sin x\cos x\,(qX+BY)+AZ]`$ with real polynomials $P,A$ of degree $\le m$ and $q,B$ of degree $\le m-1$ in $y$. Unitarity gives $R=A^2+y(1-y)B^2\ge0$. The $Y$ and $Z$ parts are $O(x^{n+1})$, so $R=O(x^{2n+2})$.

*Polynomials give pulses.* By the Markov–Lukács theorem, a polynomial of degree $\le2m$ that is non-negative on $[0,1]$ equals $A^2+y(1-y)B^2$ with $\deg A\le m$, $\deg B\le m-1$. Both terms are non-negative, so (b) makes $A$ and $\sin x\,B$ of size $O(x^{n+1})$. Define $U$ as above. It is unitary, $U(0)=I$, and $ZU(x)Z=U(-x)$. Write $`U=\sum_{|k|\le L}U_ke^{ikx}`$. If the top coefficient is zero, use a shorter product and add pairs of opposite phases. Otherwise unitarity gives $`U_L^\dagger U_{-L}=0`$, so $`U_L`$ has rank one with column space spanned by some $v$. The symmetry gives $`U_{-L}=ZU_LZ`$, so $v^\dagger Zv=0$. Hence $v$ is an eigenvector of some $`\sigma_{\phi_1}`$ with eigenvalue $+1$, and $Zv$ has eigenvalue $-1$. Then $`e^{-ix\sigma_{\phi_1}}U`$ has degree $L-1$ and the same symmetry. Repeat. The last matrix is constant and equals $I$. ∎

**(a) and (b) are linear.** Let $`F=P+i\sin x\cos x\,q`$ and $`G=e^{-i\gamma x}F`$. Condition (a) says $`\operatorname{Im}G=O(x^{n+1})`$ and $`\operatorname{Re}G=1+O(x^{n+1})`$. Then (b) is equivalent to $`\operatorname{Re}G=1+O(x^{2n+2})`$. In polynomials: $CP+y(1-y)Sq=1+O(y^{n+1})$. Condition (c) is convex, because $R$ is concave in $(P,q)$.

## 4. Upper bound: $L(n)\le2n$ for every $n$

Let $`P=\sum_{j\le n}C_jy^j`$ and $`q=\sum_{j<n}S_jy^j`$ be the truncated series. The identities in Section 2 give

```math
S_{j+1}=S_j\,\frac{4(j+1)^2-\gamma^2}{2(j+1)(2j+3)}>0 ,\qquad P'=-\tfrac\gamma2q .
```

The polynomial $E=\gamma P-(1-2y)q-2y(1-y)q'$ has degree $\le n$, and its coefficients below $y^n$ vanish. So $`E=\kappa_ny^n`$ with $`\kappa_n=S_{n-1}\left(2n-\frac{\gamma^2}{2n}\right)>0`$. Direct differentiation gives

```math
R'=q\,E=\kappa_n\,y^n\,q(y)\ge0\quad\text{on }[0,1],\qquad R(0)=0 .
```

Hence $R\ge0$ and $R=O(y^{n+1})$. The lemma gives $2n$ pulses. The proof works for $0<\gamma<2$. It also covers the lengths that [PRA 89, 022341] lists as conjectured, for existence of some $2n$-pulse sequence.

## 5. Lower bound: $L(n)\ge\frac32n$ for every $n$

Assume (a) and (b), with $L=2m$. Put $D=P'+\frac\gamma2q$ and $E=\gamma P-(1-2y)q-2y(1-y)q'$. Then $\deg D\le m-1$ and $\deg E\le m$. Differentiating (b) gives

```math
2PD-qE=O(y^{n}) .
```

$D$ and $E$ are not both zero. Otherwise $(P,q)$ solves the differential equations of $(C,S)$ with the same start, so $P=C$. But $C$ is not a polynomial.

*Even $n=2r$.* By (a), $D=y^rd$ and $E=y^re$, with $\deg d\le k-1$, $\deg e\le k$, $k=m-r$. Also $P=C+O(y^{r})$ and $q=S+O(y^{r})$. So $2Cd-Se=O(y^r)$. Put $w=\tan^2x$, so $y=w/(1+w)$. Divide by $C$ and clear denominators:

```math
2\tilde d(w)-T(w)\,\tilde e(w)=O(w^r),\qquad T(w)=\frac{\tan\gamma x}{\tan x},
```

with $\deg\tilde d\le k-1$ and $\deg\tilde e\le k$. Euler's continued fraction is

```math
T=\cfrac{\gamma}{1+\cfrac{(1-\gamma^2)w}{3+\cfrac{(4-\gamma^2)w}{5+\cdots}}} .
```

All its coefficients are non-zero, so all Hankel determinants of $T$ are non-zero. A non-zero pair then vanishes to order at most $2k$. So $r\le2(m-r)$, which is $3n/2\le L$.

*Odd $n=2r+1$.* Now $D=y^rd$ and $E=y^{r+1}e$ with both degrees $\le k=m-r-1$. The same steps give $2\tilde d-wT\tilde e=O(w^{r+1})$. So $\tilde d$ is divisible by $w$, and $r\le2k$. This gives $3r+2\le2m$, so again $L\ge3n/2$. ∎

This matches the number of constraints counted in [PRA 89, 022341]. The proof fails at $\gamma=1$, where $T=1$.

**Special case $\gamma=1$.** Write $`F=\sum_{|k|\le m}f_ke^{2ikx}`$ with real $`f_k`$. The linear form of (b) says $`\sum f_k\cos((2k-1)x)=1+O(x^{2n+2})`$. Only $m+1$ different values $(2k-1)^2$ occur, and none is zero. If $n\ge m+1$, a Vandermonde argument forces all grouped sums to vanish. This contradicts $`\sum f_k=1`$. So $L=2m\ge2n$, in agreement with PRX 6, 041067.

## 6. Exact table and numerical trend ($\gamma=\frac14$)

For fixed $(m,n)$ the pairs satisfying (a) and (b) form an affine space with free coefficients $t$. There $`R/y^{n+1}`$ is concave and quadratic in $t$.

- **Existence** is proved by rational $t$ and positive Bernstein coefficients of $`R/y^{n+1}`$ after bisection.
- **Exclusion** is proved by rational points $`y_i`$ and weights $`w_i>0`$ with $`\sup_t\sum_iw_iR(y_i)/y_i^{\,n+1}<0`$. The supremum of the quadratic is computed exactly.

Both kinds of certificate are inside `verify_proposal.py`. They prove $L(1),\dots,L(14)$ and $L(42)\le72$.

The thresholds with $j\ge3$ come from floating-point convex optimisation, started from exact rational data. The bounds on the optimum are positive at the listed $m$ and negative at $m-1$. The only one of these that is certified exactly is the existence at $j=6$ ($m=36$, order 42). A line through the first and last thresholds has slope $56/9\approx6.22$. This gives $\kappa\approx2/(1+9/56)\approx1.72$. The slope could still change, so this is evidence only. A scan at $\gamma=\frac12$ gives thresholds 6, 12, 19, 25, 31, 37, 44, 50, 56, 63, 69, with a similar slope.

**Explicit 12-pulse sequence, order 7** (form $`\prod e^{ix\sigma_{\phi_j}}`$; add $\pi$ to each phase for the pulse form):

`-0.160773, -1.042153, 0.405734, -1.046180, 0.290066, -2.146968, 0.926863, -2.797408, 1.868978, -2.618044, 2.267036, 2.771770`

The verifier holds 42-digit values. A separate 60-digit simulation of the original pulses gave gate errors 8.1e-9, 3.2e-11, 1.25e-13 and 4.9e-16 at $\epsilon=0.04,0.02,0.01,0.005$. The slope tends to 8, as expected for order 7.

## 7. Remarks

- Pulses of nominal angle $\pi$ lead to the same algebra with $\gamma=\theta_T/\pi$, plus one extra condition on the phases. The proposal uses $2\pi$ pulses to avoid it.
- The cost counted here is the number of pulses, as in the source. It is not the total time. A sequence built from $\pi$ pulses can be faster even if it has more pulses.
