# An upper bound on the relative distance of arbitrary qubit quantum codes

**Answer to PC-90464.** No. Put

```math
 H(a)=-a\log a-(1-a)\log(1-a)+a\log 3,\qquad
 g(a)=\frac{(\sqrt{3(1-a)}-\sqrt a)^2}{4},
```

where logs are base two and $0\log 0=0$. Let $\alpha$ be the unique root of $H(\alpha)=1$ in $(0,3/4)$. The uniqueness follows from $`H'(a)=\log(3(1-a)/a)>0`$ there.

**Theorem.** For any sequence of subspaces of $n$ qubits with dimension $K\ge2$, as $n\to\infty$, the minimum distance defined by scalar compression of Pauli operators satisfies

```math
 \boxed{\displaystyle \limsup \frac dn\le g(\alpha)
 <0.316099683371<\frac{3-\sqrt3}{4}.}
```

This includes nonadditive and degenerate codes, arbitrary variation of $K$ with $n$, and in particular $K=2$. The argument leaves attainability at the new ceiling undecided.

## Relation to previous bounds

The benchmark is [Rains, *New asymptotic bounds for self-dual codes and lattices*, §5, Theorem 5.6](https://arxiv.org/abs/math/0104145). Rains's ceiling is approximately $0.3169872981$. The paragraph after that theorem explains the rate restriction on the stronger comparison available there. The constant here is the formal zero of the first linear programming expression $H(g(\delta))-1$, since $g$ is an involution on $[0,3/4]$ by substitution. This connects to [Ashikhmin and Litsyn, *Upper bounds on the size of quantum codes*](https://doi.org/10.1109/18.761270) and to the annulus and overlap calculations in [Zhang and Chen, equations (2), (7), (8) and supplement, §§II–III](https://arxiv.org/abs/2611.35732v2). A rate bound of zero by itself would still permit fixed dimension two.

We use the shadow positivity of [Rains, *Quantum shadow enumerators*, Theorems 6–10](https://arxiv.org/abs/quant-ph/9611001) and the invariant expansion in his [asymptotic paper, Lemma 5.4 and equation (5.32)](https://arxiv.org/abs/math/0104145). The step that yields the strict improvement over the proposal's ceiling is to **test the difference of the two enumerators**, then use odd orders in the invariant expansion to bound the resulting high-weight sum. We choose the order according to a limiting weight carrying a large summand. The proof below derives all code and asymptotic estimates it uses.

The key comparison involves a nonnegative radial test $h$ and the invariant enumerator $C$. Section 1 forces at least half of their weighted sum onto weights $j\ge d$. Section 2 gives a family of linear inequalities for $C$ in which negative contributions can only come from weights $j\le n/4+o(n)$. Sections 3 and 4 build $h$ and compare its exponential size with the coefficients of these inequalities. Section 5 shows that one large summand at $j\ge d$ would overwhelm all the negative contributions combined.

## 1. A Fourier test that forces mass above the distance threshold

Use $G=(\mathbb F_2^2)^n$ to label the Hermitian Pauli representatives $W_u$, ignoring phases in label addition. Write $|u|$ for Hamming weight. The commutation signs $\chi_v(u)$, given by $`W_v W_u W_v=\chi_v(u)W_u`$, are symmetric in $u,v$ and form all characters of $G$. This follows on each coordinate from the three distinct nonidentity Paulis anticommuting in pairs. Thus

```math
 (Tf)(v)=2^{-n}\sum_{u\in G}\chi_v(u) f(u)
```

is a symmetric involution. With $P$ the code projector define functions

```math
 A(u)=\frac{\mathrm{tr}(PW_u)^2}{K^2},\qquad
 B(u)=\frac{\mathrm{tr}(PW_uPW_u)}K,\qquad
 F=B-A,\qquad C=\frac{KA+B}{K+1}.
```

The trace in $A$ is real. In the Hilbert–Schmidt norm,

```math
 F(u)=\frac1K\left\|PW_uP-\frac{\mathrm{tr}(PW_u)}{K}P\right\|_{\rm HS}^2.
```

Thus $F\ge0$ and $F(u)=0$ for $`|u|<d`$. Also $C\ge0$, $C(0)=1$, and $F\le (K+1)C$. Expanding $`P=2^{-n}\sum_u\mathrm{tr}(PW_u)W_u`$ gives $TA=B/K$. Consequently

```math
 TC=C,\qquad F+TF=(K-K^{-1})C. \tag{1}
```

Write $`C_j=\sum_{|u|=j}C(u)`$. Suppose a radial function $h(u)=h_{|u|}$ satisfies

```math
 h\ge0,\qquad h_0>0,\qquad (Th)(v)\le0\quad (|v|\ge d).
```

Set $`M=\sum_j C_j h_j>0`$. Since $\langle TF,h\rangle=\langle F,Th\rangle\le0$, equation (1) yields

```math
 (K+1)\sum_{j\ge d} C_j h_j\ \ge\ \langle F,h\rangle
 \ \ge\ (K-K^{-1})M.
```

In particular

```math
 \sum_{j\ge d} C_j h_j\ \ge\ (1-1/K)M\ \ge\ M/2. \tag{2}
```

This constant fraction is why the argument survives at fixed dimension. No vanishing of $A(u)$ for detectable nonidentity errors has been assumed.

## 2. The shadow inequalities

For any function $D$ write its polynomial as $D(X,Y)=\sum_u D(u)X^{n-|u|}Y^{|u|}$. The transform $T$ on the polynomial acts by the substitution

```math
 \tau(X,Y)=((X+3Y)/2,(X-Y)/2).
```

Indeed summing a coordinate character against $X,Y,Y,Y$ gives $X+3Y$ or $X-Y$. Write $\sigma(X,Y)=((X+3Y)/2,(Y-X)/2)$.

The polynomial $A\circ\sigma$ has nonnegative coefficients. To see this, set $`\widetilde P=Y_{\rm Pauli}^{\otimes n}\overline P Y_{\rm Pauli}^{\otimes n}`$, which is positive semidefinite. On each Hermitian Pauli the same operation contributes a sign $(-1)^{|u|}$, by checking the four one-qubit matrices. Thus the transform of $(-1)^{|u|}A(u)$ at $v$ equals
$`\mathrm{tr}(\widetilde P W_v P W_v)/K^2\ge0`$, a trace of a product of positive semidefinite matrices divided by $K^2$. Its polynomial is $A\circ\sigma$. Since $B=KTA$ and $\tau(\sigma(X,Y))=\sigma(-X,Y)$, the polynomial $C\circ\sigma$ is $2K/(K+1)$ times the even-in- $X$ part of $A\circ\sigma$. It too has nonnegative coefficients.

By $TC=C$, and since $\tau$ fixes $X+Y$ and negates $X-3Y$, we have

```math
 C(X,Y)=\sum_{i=0}^{\lfloor n/2\rfloor} c_i
 (X+Y)^{n-2i}\big[Y(X-Y)\big]^i.
```

Here $8Y(X-Y)=(X+Y)^2-(X-3Y)^2$, so this spans all invariants of degree $n$. Put $c_i=0$ for larger $i$. In the variable $Z=X^2$,

```math
 C(\sigma(X,1))=\sum_i 2^{n-3i}c_i(1-Z)^i.
```

All derivatives of the left side as a polynomial in $Z$ are nonnegative at $Z=1$. Hence $c_i\le0$ for every odd $i$.

Use $w=t(1-t)/(1+t)^2$ in $`C(1,t)/(1+t)^n=\sum_i c_i w^i`$. Taking the coefficient of $w^i$ by substituting in the residue at zero, with $dw/dt=(1-3t)/(1+t)^3$, gives

```math
 c_i=\sum_{j=0}^n C_j\, [t^{i-j}]
 (1-3t)(1+t)^{3i-n}(1-t^2)^{-i-1}.
```

Indeed the residue uses $w^{-i-1}dw$, and the substitution has linear coefficient one. For any odd $`i>n/3`$ write

```math
 p_m=[t^m](1+t)^{3i-n}(1-t^2)^{-i-1},\qquad
 q_j=p_{i-j}-3p_{i-j-1},
```

setting $p_m=0$ for $`m<0`$. The exact inequalities we will use are

```math
 \sum_j C_j q_j\le0,\qquad p_m>0\quad(m\ge0). \tag{3}
```

For $`i>n/2`$ the first holds with equality.

### Limits of the coefficients

Let $i/n\to\rho\in(1/3,1)$ through such odd orders. For $`0\le x<\rho`$ let $t_\rho(x)$ solve

```math
 (1-x)t^2+(3\rho-1)t=\rho-x.
```

The unique positive solution is less than 1. Define

```math
 \begin{split}
 L_\rho(x)&=(3\rho-1)\log(1+t)-\rho\log(1-t^2)-(\rho-x)\log t,
 \quad t=t_\rho(x),\\
 k_\rho(x)&=L_\rho(x)-L_\rho(0).
 \end{split} \tag{4}
```

For $j\le i$, $`j/n\to x<\rho`$, we claim

```math
 \frac{p_{i-j-1}}{p_{i-j}}\longrightarrow t_\rho(x),
 \qquad \frac1n\log\frac{p_{i-j}}{p_i}\longrightarrow k_\rho(x). \tag{5}
```

For the first limit logarithmically differentiate the generating function and multiply by $1-t^2$. This gives

```math
 m p_m=(3i-n)p_{m-1}+(n-i+m)p_{m-2}.
```

Thus $`r_m=p_{m-1}/p_m`$ starts at $r_0=0$ and satisfies $`r_m=m/(3i-n+(n-i+m)r_{m-1})`$. It is uniformly bounded for $0\le m\le i$. At $m=i-j$, any fixed number of final recursion maps converge uniformly on bounded nonnegative intervals to

```math
 f(v)=\frac{\rho-x}{3\rho-1+(1-x)v}.
```

The iterates of this decreasing map squeeze the whole nonnegative half-line to its positive fixed point. Indeed $f$ first maps into $`[0,f(0)]`$, and the images of this interval are nested. Their limiting endpoints $l,u$ satisfy $l=f(u)$, $u=f(l)$, whence $(3\rho-1)(l-u)=0$. Applying any fixed number of final maps and then increasing that number proves the first limit. If $j/n\to\rho$ with $j\le i$, the bound $r_{i-j}\le (i-j)/(3i-n)$ gives limit zero.

For the second limit in (5) evaluate the generating function at $t=t_\rho(x)$ to upper bound $p_m$ for $m=i-j$, obtaining exponent $L_\rho(x)$. For the matching lower bound take a single term

```math
 \binom{3i-n}{m-2b}\binom{i+b}{b},\qquad
 b=\left\lfloor n\frac{\rho t^2}{1-t^2}\right\rfloor .
```

In fact

```math
 \rho-x=\frac{(3\rho-1)t}{1+t}+\frac{2\rho t^2}{1-t^2},
```

so $(m-2b)/(3i-n)\to t/(1+t)$ and $b/(i+b)\to t^2$. These are interior fractions, and Stirling's formula gives the stated exponent by substitution. Subtract the exponent at $j=0$ to obtain (5).

Equivalently, $x=X_\rho(t)$ with

```math
 X_\rho(t)=\frac{\rho+(1-3\rho)t-t^2}{1-t^2}
 =\rho-\frac{(3\rho-1)t}{1+t}-\frac{2\rho t^2}{1-t^2}.
```

This decreases strictly for $`0<t<1`$, and $X_\rho(1/3)=1/4$. It follows that every limiting weight fraction of indices with $`q_j<0`$ is at most $1/4$. For $`1/4<x<\rho`$, $`q_j>0`$ eventually and $`q_j/p_i`$ has exponent $k_\rho(x)$. At $x\le1/4$, $`|q_j|/p_i`$ has upper exponent at most $k_\rho(x)$, including possible cancellation at $1/4$.

## 3. Building the Fourier test

Fix $`0.18928\le a<\alpha`$. Suppose along a sequence we have $`d/n\ge\delta>g(a)`$. We build $h$ as in Section 1 supported on weights $\le 2\lfloor an\rfloor+1$. Its size is described by the function

```math
 E_a(x)=\inf_{y>0}\left\{(1-x)\log(1+3y^2)+x\log(2y+2y^2)
                    -2a\log y-H(a)\right\},\qquad 0\le x\le 2a. \tag{6}
```

For any indices $j/n\to x$ in this support range, the test will satisfy

```math
 \limsup\frac1n\log h_j\le E_a(x),\qquad
 \lim\frac1n\log h_j=E_a(x)\quad\text{if }0\le x\le1/4, \tag{7}
```

with $\log 0=-\infty$ for zero entries. In the second range $h_j$ is eventually positive.

Let $D$ average translations by the $3n$ words of weight one. Then $TDv(u)=(1-4|u|/(3n))Tv(u)$. Write

```math
 s=1-4\delta/3,\qquad
 \lambda(a)=\frac{2a+2\sqrt{3a(1-a)}}3=1-4g(a)/3>s .
```

Set $r=\lfloor an\rfloor$, $V_k=\binom nk 3^k$. Take $v$ supported on the layers $r-L+1,\ldots,r$, with value

```math
 v_k=\frac{\sin(\pi(k-r+L)/(L+1))}{\sqrt{V_k}}
```

on these layers. The integer $L$ is large but fixed. In the layer coordinates $`\sqrt{V_k}v_k`$, the operator $D$ has diagonal $2k/(3n)$ and off-diagonal between $k,k+1$ equal to $\sqrt{3(n-k)(k+1)}/(3n)$. This follows from the $k,2k,3(n-k)$ neighbors decreasing, preserving and increasing weight. On the indicated layers the ratios $`(Dv)_k/v_k`$ therefore converge uniformly to

```math
 \frac{2a+2\sqrt{3a(1-a)}\cos(\pi/(L+1))}{3},
```

using the sine addition formula with zero boundary values. Choose $L$ so this exceeds $s$. For some fixed $`\eta>0`$ and all large $n$, $w=(D-sI)v\ge\eta v$ everywhere, since outside the layers $Dv\ge0$.

Take $`h=w*v`$, with convolution given by the sum over all translations, without a normalization factor. This is radial by coordinate and letter symmetries, is nonnegative, and has $`h_0>0`$. Its support has the claimed upper limit. Also

```math
 Th(u)=2^n \big(1-4|u|/(3n)-s\big)(Tv(u))^2\le0\qquad (|u|\ge d),
```

as required.

### Counting intersections of layers

Both $v,w$ are bounded above by a constant times $V_r^{-1/2}$, since the ratios of layer sizes a fixed number of steps from $r$ stay bounded above and below. Both are at least a positive constant times $V_r^{-1/2}$ on layer $r$. For a displacement $u$ of weight $j$, count pairs $z,z+u$ by their two weights. The generating function is

```math
 (1+3YZ)^{n-j}(Y+Z+2YZ)^j. \tag{8}
```

This counts all four choices on each coordinate. Summing the coefficients with both weights within $L+1$ of $r$, multiplying by a constant times $1/V_r$, gives an upper bound on $h_j$. Evaluate (8) at $`Y=Z=y>0`$ to bound each coefficient by this value times $y^{-2r+O(1)}$. Since $n^{-1}\log V_r\to H(a)$, taking the infimum after the limsup proves the upper bound in (7), also at $x=2a$.

For $`x<2a`$ the minimizing $y=y(a,x)$ is characterized by

```math
 a=(1-x)\frac{3y^2}{1+3y^2}+x\frac{1+2y}{2+2y}. \tag{9}
```

The right side strictly increases from $x/2$ to 1. For the lower bound when $x\le1/4$, we need only the coefficient with both weights $r$. Among the $j$ displaced positions take $b=\lfloor j/(2+2y)\rfloor$ of each of the two single-letter choices $Y,Z$, leaving $j-2b$ occurrences of $2YZ$. Among the other positions take $l=r-j+b$ occurrences of $3YZ$. Then $l/(n-j)\to 3y^2/(1+3y^2)$ by (9), so the chosen counts are feasible. Their contribution is

```math
 \binom{n-j}{l}3^l\frac{j!}{b!^2(j-2b)!}\,2^{j-2b}.
```

The proportions in each factor are exactly the limiting proportions of the terms of (8) evaluated at $y,y$, whenever the corresponding block has positive limiting fraction. Thus Stirling's formula gives the log of (8) at $y,y$ minus $2r\log y+o(n)$ for the logarithm of this contribution. If $j=o(n)$, the entire displaced block changes the log by $o(n)$, including $j=0$. The lower bound after division by $V_r$ proves (7).

## 4. Comparing the exponents

We need the following two inequalities. All terminating decimals below denote exact rationals. Put $\rho_0=0.357$. For $`0.18928\le a<\alpha`$,

```math
 \begin{array}{ll}
 k_\rho(x)\le E_a(x)
   & (0\le x\le1/4,\quad \rho_0\le\rho<1),\\[2mm]
 k_\rho(x)>E_a(x)\ \text{for some }\rho\ge\rho_0,\ x<\rho<1
   & (0.316\le x\le2a).
 \end{array} \tag{10}
```

The order in the second line may depend on $x$.

### Weights from 0.328 upwards

For $`0.328\le x\le2a<0.379`$, put $z=1-4x/3$, $\rho=z(1-z)/(3z-1)$. This increases as a function of $x$ since its derivative in $z$ is $-(3z^2-2z+1)/(3z-1)^2$. It starts above $0.357$ and stays below 1 (even at $x=0.379$). Substitution gives

```math
 X_\rho(z)=0,\qquad
 X_\rho(t)=x,\quad t=\frac{1-z}{1+3z}=\frac{x}{3(1-x)}.
```

In particular $`x<\rho`$. Rewrite (4) as

```math
 L_\rho(x)=\rho\log\frac{(1+t)^2}{t(1-t)}-\log(1+t)+x\log t.
```

The fraction in the first log is the same at $z$ and $t$. Since $(1+z)/(1+t)=2(1-x)$, subtraction gives

```math
 k_\rho(x)=1-H(x).
```

On the other hand $E_a(x)+H(x)\le H(a)$. In (6) use $`y=a/[3(1-a)]`$ and the inequality

```math
 (1-x)\log U+x\log V+H(x)\le\log(U+3V)
```

from concavity of log. Here $U=1+3y^2,\ V=2y+2y^2$, so $U+3V=(1+3y)^2$. This proves the desired strict comparison because $`H(a)<1`$.

### The two remaining intervals

The expressions defining $L_\rho(x)$ and $E_a(x)$ are stationary in $t,y$ at the specified solutions. Differentiation therefore gives

```math
 k_\rho'(x)=\log t_\rho(x),\qquad E_a'(x)=\log \phi(y),
 \qquad \phi(y)=\frac{2y+2y^2}{1+3y^2}.
```

We have $`k_\rho(0)=E_a(0)=0`$, the latter by substituting $y=\sqrt{a/(3(1-a))}$ in (6). For $x\le1/4$, $t_\rho(x)\ge1/3$ and

```math
 \partial_\rho t_\rho(x)=\frac{1-3t_\rho(x)}{2(1-x)t_\rho(x)+3\rho-1}\le0.
```

Integration shows $`k_\rho(x)\le k_{\rho_0}(x)`$ there.

For $a$ in $`[a_0,a_1]=[0.18928,0.18929]`$ and $0\le x\le0.328$, the solution $y$ decreases with $x$ and is at most $`y(a,0)=\sqrt{a/(3(1-a))}<1`$. Indeed at $`0<y<1`$ the second fraction in (9) exceeds the first, and at $y=1$ the right side is $3/4$. Thus

```math
 \partial_a E_a(x)=\log\frac{a}{3(1-a)y^2}\ge0.
```

It suffices to prove $`W_a(x)=k_{\rho_0}(x)-E_a(x)`$ is nonpositive on $[0,1/4]$ at $a=a_0$, and positive on $[0.316,0.328]$ at $a=a_1$.

Here is a small algebraic certificate for the extrema. Since $`X_{\rho_0}`$ decreases, the sign of $W_a'(x)$ is the sign of $`X_{\rho_0}(\phi(y))-x`$. Solving (9) for $x$ gives

```math
 x=\frac{2(1+y)(a-3(1-a)y^2)}{1+2y-3y^2}.
```

Put $N=2y+2y^2,\ D=1+3y^2$. Clearing positive denominators for $`0<y<1`$ yields the sign of

```math
 P_a(y)=
 [\rho_0D^2+(1-3\rho_0)ND-N^2](1+2y-3y^2)
 -2(1+y)[a-3(1-a)y^2](D^2-N^2). \tag{11}
```

At each of $`a_0,a_1`$ its coefficients in ascending order have signs
$(- ,+,+,-,-,-,-,+)$, and its values at $0.095,0.10,0.20,0.23,1$ have signs
$(-,+,+,-,0)$. Descartes' rule of signs gives at most three positive roots with multiplicities. Hence the roots in $(0.095,0.10)$, $(0.20,0.23)$ and at $1$ exhaust them.

At $a_0$, $y$ decreases from a value in $(0.27,0.28)$ to one in $(0.15,0.16)$ as $x$ goes from 0 to $1/4$. Thus $`W_{a_0}`$ first decreases and then increases. At $a_1$, $`y(a_1,0.316)<0.095`$, so $`W_{a_1}`$ decreases on $[0.316,0.328]$. The only endpoint comparisons needed besides $`W_{a_0}(0)=0`$ are

```math
 \begin{split}
 -0.001227 &< W_{a_0}(1/4)< -0.001226,\\
  0.000109 &< W_{a_1}(0.328)< 0.000110.
 \end{split} \tag{12}
```

Section 6 specifies rational checks of these numbers, as well as $`a_0<\alpha<a_1`$. This proves (10).

## 5. Contradiction

Suppose the limsup exceeds $g(\alpha)$. By continuity we can fix $a\in(0.18928,\alpha)$ so close to $\alpha$ that along a subsequence $`d/n\ge\delta>g(a)`$. We have $`g(a)>g(\alpha)>0.316`$ since $g$ decreases in this range. Use the test $h$ of Section 3.

By (2) there is some $j\ge d$ with

```math
 C_j h_j\ge M/[2(n+1)].
```

Pass to a further subsequence with $j/n\to x$. The support of $h$ gives $\delta\le x\le 2a$. By (10) fix $\rho\ge\rho_0$ with $`x<\rho<1`$ and $`k_\rho(x)>E_a(x)`$. For each $n$ on this subsequence take an odd $i$ within one of $\rho n$. Thus $`i>n/3`$ eventually, and (3) applies even if $`i>n/2`$. All limits below are along this subsequence.

By (5) and (7), $`q_j>0`$ eventually and

```math
 \liminf\frac1n\log\frac{C_j q_j}{M p_i}
 \ \ge\ k_\rho(x)-E_a(x)>0. \tag{13}
```

Indeed $`C_j q_j/(M p_i)=(C_j h_j/M)(q_j/p_i)/h_j`$. But every negative term in (3) has a much smaller total possible contribution. More precisely,

```math
 \sum_{\ell:\,q_\ell<0} C_\ell |q_\ell|
 \ \le\ M p_i\,2^{o(n)}. \tag{14}
```

To see this, all $\ell$ with $`q_\ell<0`$ have $`h_\ell>0`$ for large $n$. Otherwise one could take a subsequential limit $u$ of $\ell/n$, necessarily in $[0,1/4]$ by Section 2, contradicting the lower bound in (7). Now maximize $`|q_\ell|/(p_i h_\ell)`$ among negative indices, ignoring lengths with none. Along any further subsequence where the maximizing $\ell/n$ converges to $u$, its normalized logarithm has limsup at most $`k_\rho(u)-E_a(u)\le0`$, by (5), (7), and the first line of (10). Compactness gives the same upper bound for the limsup of the normalized log of the maximum. Multiplying by $`\sum_\ell C_\ell h_\ell=M`$ proves (14).

Equation (3) requires the left side of (14) to be at least $`C_j q_j`$. This contradicts (13) and proves the theorem. In particular the possible approach of $H(a)$ to 1 causes no uniformity problem. We fixed $`a<\alpha`$ before taking any limit in $n$.

## 6. Reproducible rational checks

For completeness the following bounds suffice for the decimals in the proof. They can all be obtained using the instructions below.

```math
 \begin{gathered}
 0.1892896249152<\alpha<0.1892896249153,\\
 0.316099683370<g(\alpha)<0.316099683371
 <0.31698<(3-\sqrt3)/4 .
 \end{gathered}
```

* To check the first bracket, evaluate $H(a)-1$ at the two rational endpoints and obtain negative and positive signs, respectively. For the second, use monotonicity and compare $(3-2a-4c)^2$ with $12a(1-a)$ at the bounding pairs of $a,c$, where $`3-2a-4c>0`$. The Rains comparison follows by squaring $`3-4(0.31698)>\sqrt3`$.
* For (12) enclose $`t_{\rho_0}(x),t_{\rho_0}(0)`$ by 64 bisections on $[0,1]$ of the quadratic in Section 2 and $y(a,x)$ by 64 bisections of (9) there. Substitute the enclosing endpoints into the log arguments in (4) and (6), using monotonicity of each argument separately, then sum lower and upper bounds with the indicated signs. For example, the interval for $1-t^2$ uses the upper bound on $t$ at its lower end. The checks of (11) use only rational polynomial operations.
* For each positive rational log argument write it as $2^e v$ with $1\le v\le2$. Put $u=(v-1)/(v+1)$. By integrating the geometric series, the natural log of $v$ lies between

```math
    S=2\sum_{m=0}^{19}\frac{u^{2m+1}}{2m+1}
    \quad\text{and}\quad S+\frac{2u^{41}}{41(1-u^2)} .
```

  One may round these two bounds outwards to multiples of $10^{-22}$. Divide by the corresponding positive interval for $\ln 2$ and add $e$. These precisions yield the displayed strict brackets.

Run `python3 -B verify_all.py` for the exact arithmetic checks. The verifier uses only the Python standard library. It checks the identities for the variable order in Section 4 by polynomial arithmetic, compares the coefficient recurrence with binomial sums, derives a degenerate example from the five-qubit stabilizer generators and one fixed qubit, tests the Fourier and shadow identities on that example, and rejects an incorrect order $\rho_0=0.34$ in the low endpoint test. Those finite examples are diagnostics. The asymptotic argument is in Sections 1–5.
