# Opposite order-three twists of an icosahedral quotient

**PC-13029 (PC-013029) · Proposed Full Solution by counterexample**

**Theorem.** There exist rational maps $f,g$ over $\mathbb Q(\sqrt5)$ of degree 11 such that

1. $f^3=g^3$, and at **every** $n\ge1$ the multiplier multisets of the fixed points of $f^n$ and $g^n$, with fixed-point multiplicities, agree.
2. They are not Möbius conjugate over $\mathbb C$.
3. Neither is Lattès, and they are not elementarily equivalent.

Thus the proposed dichotomy is false. Here positive superscripts on maps mean iteration, and juxtaposition of maps means composition, rightmost first. For polynomials in the explicit formulas, powers and products have their ordinary ring meanings.

The key is a symmetry upstairs which reverses a rotation. It identifies fixed points of the two twists upstairs. For iterates not divisible by three, each fixed point downstairs has a **unique fixed lift**. The reversing symmetry need not act on the quotient itself.

## 1. The pair

Put $r=\sqrt5>0$, $i^2=-1$, and use the following functions on the complex projective line.

$$
\begin{aligned}
 P(z)&=5z^{12}+22rz^{10}-165z^8-44rz^6-165z^4+22rz^2+5,\\
 F(z)&=z-12P(z)/P'(z),\qquad
 q(z)=\frac{z^4+1}{2z^2},\\
 S(z)&=\frac{z+i}{z-i},\qquad
 \sigma(t)=\frac{t-3}{t+1}.
\end{aligned}
$$

Define $R$ by $Rq=qF$, and set

$$
 \boxed{\quad f=\sigma R,\qquad g=\sigma^{-1}R.\quad}
$$

We prove the descent below. Section 7 gives a formula for $R$ without implicit definitions and a second calculation of the critical fibers. The proof in Sections 2–6 is independent of that calculation.

We use elementary polynomial algebra, the orbit-stabilizer and Lagrange theorems for finite groups, stereographic identification of sphere rotations with Möbius maps, and the usual degree and local-coordinate facts for maps of compact Riemann surfaces. Specifically, degrees and local degrees multiply, the local degrees in each fiber sum to the degree, and the total ramification of a degree-$d$ sphere map is $2d-2$. For a degree-$m$ torus-to-sphere map the total is $2m$. Both totals follow by triangulating the target with the branch values among the vertices and lifting. Edges and faces lift $d$ times (respectively $m$ times), and the vertex count loses $\sum_x(e_x-1)$ from the unbranched count. Here $e_x$ is the local degree, and the Euler characteristics of the sphere and torus are 2 and 0. No classification of finite rotation groups or rigidity theorem is needed.

## 2. The symmetries of the polar map

Write $\phi=(1+r)/2$, so $\phi^2=\phi+1$. On the sphere of radius $\rho=\sqrt{1+\phi^2}$ use the coordinate $z=(X+iY)/(\rho-Z)$. Consider the twelve vertices

$$
 V=\{(0,\pm1,\pm\phi),\ (\pm\phi,0,\pm1),\ (\pm1,\pm\phi,0)\},
$$
with independent signs. We identify these points with their stereographic coordinates.

The four rotations consisting of the identity and the half-turns about the coordinate axes act as

$$
 H=\{z,\ -z,\ 1/z,\ -1/z\}.
$$

Each of the three displayed blocks of $V$ is an $H$-orbit. Substitution gives their respective $q$-values $-4-r,4-r,-1/r$. Indeed, for the first two blocks the absolute values of $z$ are $\rho\pm\phi$ and $(\rho\pm1)/\phi$ respectively, with $z$ imaginary in the first block and real in the second. The third lies on the unit circle. Thus the three quartic factors of $P$ are

$$
 (z^4+(8+2r)z^2+1)(z^4+(-8+2r)z^2+1)(5z^4+2rz^2+5).
$$

In particular $P$ has precisely the twelve distinct roots $V$. The numerator $zP'-12P$ has degree at most 10 and is coprime to the degree-11 denominator $P'$. Hence $F$ has degree 11, sends infinity to zero, and has fixed set precisely $V$.

**Equivariance.** Every Möbius map preserving $V$ commutes with $F$. To see this, homogenize $P$ to $p(u,v)=v^{12}P(u/v)$. The pair $(-p_v,p_u)$ represents $F$ by Euler's identity. For a matrix $M$ representing such a Möbius map, $p(Mw)=c p(w)$ for a nonzero constant $c$, since the simple zero sets agree. Differentiating gives $\nabla p(Mw)=cM^{-\mathsf T}\nabla p(w)$. With $J_0=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)$, the identity $J_0M^{-\mathsf T}=MJ_0/\det M$ proves the claim projectively.

The cycle $(X,Y,Z)\mapsto(Z,X,Y)$ acts as $S$. For instance it sends the positive coordinate axes, represented by $1,i,\infty$, to $i,\infty,1$, respectively. It preserves $V$ and cyclically permutes the three nonidentity elements of $H$ by conjugation. In particular $F$ commutes with $H$ and $S$.

There is a further rotation we need. Put
$$
 a=(\phi-1,-\phi,1),\qquad T(v)=\tfrac12(a\cdot v)a-v.
$$
Since $a\cdot a=4$, this is a half-turn. For a direct check of invariance, take $v_1=(0,1,\phi)$, $v_4=(0,1,-\phi)$ and let $v_2,v_3$ and $v_5,v_6$ be their successive images under $S$. The images by $T$ in order are
$$
 (-v_1,-v_3,-v_2,-v_6,-v_5,-v_4).
$$
These six points and their negatives exhaust $V$. Also $a\cdot(1,1,1)=0$, so $T$ reverses the oriented axis of $S$. Consequently
$$
 TF=FT,\qquad TST^{-1}=S^{-1}.
$$
Equivalently the half-turn has Möbius matrix
$\left(\begin{smallmatrix}2&r-1-i(1+r)\\r-1+i(1+r)&-2\end{smallmatrix}\right)$,
and these identities can be checked by substitution.

## 3. The quotient and the fixed lifts

The fibers of $q$ are exactly the $H$-orbits. Indeed $q(z)=q(w)$ for nonzero finite arguments means $z^2=w^2$ or $z^2=w^{-2}$, and the pole fiber is $\{0,\infty\}$. Its ramification points and branch values are
$$
 A=\{0,\infty,1,-1,i,-i\},\qquad B=\{\infty,1,-1\}.
$$
Each point of $A$ has local degree two, as seen from the poles and $q(z)\mp1=(z^2\mp1)^2/(2z^2)$. These six points exhaust the ramification degree $2\cdot4-2$. Elsewhere the action is free and $q$ is unramified.

Since $F$ commutes with $H$, $qF$ is $H$-invariant. Such rational functions are rational in $q$. In fact invariance under negation first gives a rational function of $u=z^2$, by separating even and odd terms after rationalizing the denominator. Over $\mathbb C(q)$, the relation $u^2-2qu+1=0$ then reduces any such function to $a(q)+u b(q)$. Inversion replaces $u$ by $2q-u$, forcing $b=0$. This proves existence and uniqueness of $R$, and degree multiplication gives $\deg R=11$. The same reduction works over $\mathbb Q(r)$.

Direct substitution gives $qS=\sigma q$. Hence $R\sigma=\sigma R$ by surjectivity of $q$. On $A$, $F$ sends every point to its antipode. This follows from $F(\infty)=0$ and commutation with $H,S$, which together act transitively on the six axis endpoints. Therefore $R$ fixes $B$ pointwise, and $\sigma$ acts on it by the cycle $(\infty,1,-1)$.

Fix any $n\ge1$. If $3\mid n$, then $f^n=R^n=g^n$. Otherwise write
$$
 L_+=S^n F^n,\qquad L_-=S^{-n} F^n,\qquad
 q L_+= f^n q,\qquad q L_-= g^n q.
$$
Neither downstairs iterate has a fixed point in $B$. Consider either sign, write $L$ for the lift and $D_0$ for the corresponding downstairs iterate. At a fixed point $y$ of $D_0$, choose $x\in q^{-1}(y)$. Then $L(x)=b(x)$ for a unique $b\in H$. In the identification of the fiber with $H$ by $h\mapsto h(x)$, the action is
$$
 h\longmapsto \alpha(h)b,\qquad \alpha(h)=S^{\pm n}hS^{\mp n}.
$$
The homomorphism $h\mapsto h\alpha(h)^{-1}$ of the abelian group $H$ has trivial kernel because $\alpha$ cycles the three nonidentity elements. It is bijective. Exactly one $h$ therefore gives a fixed lift. Conversely, every fixed point of $L$ projects to a fixed point of $D_0$.

At each such lift $q$ is a local biholomorphism which conjugates the two fixed-point germs. Their derivatives coincide, as do the vanishing orders of the germ minus the identity in local coordinates. For the latter, a coordinate change $k$ factors $k(w)-k(z)$ as $(w-z)$ times a unit near the fixed point. This also covers multiplier one and all possible multiple fixed points.

Finally $T L_+ T^{-1}=L_-$. The two fixed-lift bijections and this conjugacy identify the downstairs multiplier multisets, including multiplicities. The argument uses $T$ only upstairs. No descent of $T$ is assumed. This proves equality for every period, hence equality under the morphism of the question for any valid cutoff.

## 4. Recognizing the three branch values from either map

Let $G$ be the rotation group generated by $H,S,T$. It is finite since it acts faithfully on $V$. We first show every orbit on the sphere has size at least 12, and those meeting $A$ have size at least 30.

* The subgroup generated by $H,S$ has order 12 since $S$ has order three and normalizes $H$. The product of the half-turn about the $Y$-axis and $T$ has trace $\phi^2-1=\phi$, by their matrices in three dimensions. Its two eigenvalues besides the axial 1 satisfy $x^2-(\phi-1)x+1=0$. Multiplication by $x^2+\phi x+1$ gives $x^4+x^3+x^2+x+1$, so the product has order five. Thus $60$ divides $|G|$.
* A point stabilizer is a finite group of rotations around one axis. It is cyclic of order $m$, generated by a turn of $2\pi/m$ (take the smallest positive angle for a nontrivial stabilizer). The normalized inner product of two distinct vertices is at most $\phi/(1+\phi^2)=1/\sqrt5<1/2$, by the coordinate list. If $m\ge6$, an off-axis vertex would move to a distinct vertex with normalized inner product at least $\cos(2\pi/m)\ge1/2$, impossible. Thus $m\le5$.
* At an axis endpoint in $A$, the two vertices maximizing the projection in that direction are permuted by its stabilizer. Both are off the axis. The action on this pair is faithful, so the stabilizer has order at most two.

These bounds prove the orbit claims. Equivariance makes the ramification divisor of $F$ invariant under $G$. Its degree is $2\cdot11-2=20$. Since every orbit has size at least 12, there is a single orbit of 20 simple critical points. Its image is one orbit, of size dividing 20 by equivariance (the fibers on this orbit all have the same size). The lower bound of 12 forces the image size to be 20 as well. Both sets avoid $A$, since any orbit meeting $A$ has size at least 30.

For $x$ upstairs the local degrees satisfy
$$
 e_R(q(x))\,e_q(x)=e_q(F(x))\,e_F(x).
$$
Over each $b\in B$, the two points of $q^{-1}(b)$ have 22 distinct preimages in total under $F$, since neither is a critical value of $F$. Exactly two of the 22 are in $A$, forming the one unramified preimage $b$ for $R$. The other 20 form five free $H$-orbits, each yielding a simple critical point over $b$.

Away from $B$, critical preimages for $R$ come exactly from critical points of $F$, since $F(A)=A$. The bijection from the 20 critical points to their 20 images is $H$-equivariant, and both actions are free. Thus there are five further critical values downstairs, each with one simple critical preimage. This accounts for all 20 units of ramification of $R$.

Postcomposing with either twist preserves these counts and permutes $B$. For both $f$ and $g$, **$B$ is precisely the set of values having five distinct critical preimages**.

## 5. The twists are not conjugate

If a Möbius map $u$ satisfied $ufu^{-1}=g$, it would permute $B$ by Section 4. On $B$ it would conjugate the cycle $\sigma$ to its inverse. Equality on three points determines a Möbius map, so $u\sigma u^{-1}=\sigma^{-1}$ globally. Cancelling in the conjugacy equation now gives $uRu^{-1}=R$.

Put $j(t)=-t$. The three permutations reversing the cycle on $B$ are represented by $\sigma^k j$, $0\le k<3$. Since $\sigma$ commutes with $R$, we would have $jR=Rj$.

But $j q=q M$ for $M(z)=iz$. Thus $q M F M^{-1}=q F$. The fiber description implies $M F M^{-1}=h F$ for a **single** $h\in H$. Indeed the sphere is covered by the four equality sets, each finite unless the corresponding rational maps are identical. The rotation $M$ preserves $A$ and commutes with the antipodal operation. Hence both $M F M^{-1}$ and $F$ act as the antipodal operation on $A$, forcing $h$ to fix all of $A$ and so to be the identity. Then $M$ preserves the fixed set $V$ of $F$, which is impossible. Its quarter-turn sends $(0,1,\phi)$ to $(-1,0,\phi)$, outside $V$. This contradiction excludes all conjugacies.

## 6. The two exceptions

For any Lattès presentation $D_0\pi=\pi L$ as in the question, the affine torus endomorphism $L$ is unramified. Thus $e_{D_0}(\pi x)e_\pi(x)=e_\pi(Lx)$, so every critical **value** of $D_0$ is a branch value of $\pi$. Each branch fiber of this finite group quotient has constant local degree at least two, since it is a group orbit. For $m=\deg\pi$ each contributes at least $m/2$ to the total ramification $2m$. There are at most four branch values. Our maps each have eight critical values, excluding this case.

Every factor swap preserves degree. In prime degree 11 one factor must have degree one and hence be Möbius. Such a swap is a Möbius conjugacy, so any chain would give a conjugacy, contrary to Section 5. This proves the theorem.

## 7. Explicit quotient and independent algebraic checks

Here is a direct formula for reproducing the example. Use $r=\sqrt5$ as before and put

$$
\begin{aligned}
 D(t)&=747+693rt+638t^2-726rt^3+55t^4+33rt^5,\\
 E(t)&=(-342+297r)+(489-792r)t+(-340-990r)t^2\\
     &\quad +(186+264r)t^3+(-38+165r)t^4+45t^5,\\
 J(t)&=(342+297r)+(489+792r)t+(340-990r)t^2\\
     &\quad +(186-264r)t^3+(38+165r)t^4+45t^5,\\
 N(t)&=D(t)^2+(t-1)E(t)^2,\qquad U(t)=D(t)^2.
\end{aligned}
$$
Then $R=N/U$, so the pair can also be written as
$$
 f=\frac{N-3U}{N+U},\qquad g=\frac{N+3U}{U-N}.
$$

To derive the formula, write $u=z^2$, $t=(u+u^{-1})/2$, and
$$
 C(u)=15+55ru-330u^2-66ru^3-165u^4+11ru^5,\qquad C^*(u)=u^5 C(1/u).
$$
From $P$ one gets $F(z)=-C(u)/(z C^*(u))$. Expanding with $2t=u+1/u$ gives
$$
\begin{aligned}
 C C^*&=160u^5 D(t),\\
 C^2-u(C^*)^2&=160u^5(1-u)E(t),\\
 C^2+u(C^*)^2&=160u^5(1+u)J(t).
\end{aligned}
$$
Indeed one may divide the last two left sides by $1-u,1+u$ respectively, then express the symmetric Laurent polynomials after division by $u^5$ using $s_0=2,s_1=2t,s_{k+1}=2ts_k-s_{k-1}$ for $s_k=u^k+u^{-k}$. Substitution into $q(F(z))\mp1$ yields
$$
 R-1=(t-1)E^2/D^2,\qquad R+1=(t+1)J^2/D^2.
$$
In particular $R(0)=2508r/6889$, finite and nonzero, giving a second immediate obstruction to commutation with $j$.

For an algebraic check of Section 4, set
$$
 W_2=t^2+3,\qquad W_3=-3t^3+19rt^2+27t-19r.
$$
The following identities are obtained by polynomial multiplication and division using $r^2=5$.
$$
 \begin{aligned}
 N'U-NU'&=-11r\,DEJ W_2W_3,\\
 N+tU&\equiv0\pmod{W_2},\qquad N-tU\equiv0\pmod{W_3}.
 \end{aligned}
$$
The product $K=(t^2-1)DEJ W_2W_3$ is squarefree. One small certificate is to reduce modulo 31 with $r\mapsto6$, valid since $6^2\equiv5$. Starting with $K,K'$, the ordinary Euclidean algorithm without rescaling has successive degrees $22,21,\ldots,0$ and leading coefficients
$$
 12,16,1,29,21,16,8,12,15,9,10,7,8,9,8,27,9,9,19,19,22,23,27.
$$
The degrees of both inputs are preserved and the resultant is nonzero modulo 31, hence nonzero in characteristic zero. Alternatively the verifier computes coprimality directly in characteristic zero.

It follows that $N,U$ are coprime, since a root of $D$ is neither 1 nor a root of $E$. The three fibers of $R$ above $\infty,1,-1$ have five double points each from $D,E,J$ respectively and a single simple point each. Infinity itself is unramified since the degrees of $N,U$ differ by one. The remaining critical points, from $W_2W_3$, have distinct images off $B$. Indeed $R$ interchanges the two roots of $W_2$ and fixes the three roots of $W_3$. This reproduces the distinguishing fiber counts without a group-order argument.

### Verification scope

The accompanying Python program represents coefficients as integer quadruples in the basis $1,r,i,ri$. It compares rational functions by homogeneous substitution and cross multiplication. Coprimality and divisibility over $\mathbb Q(r)$ use pseudo-remainders. Each leading-term elimination multiplies by a nonzero coefficient and subtracts a multiple of the divisor. Removing integer content and multiplying by the quadratic conjugate of a nonzero leading coefficient only rescale by field units. No floating-point comparisons are used.

The program checks the symmetry, quotient and critical-fiber identities, enumerates both nontrivial actions with all four possible translations on a fiber, and tests the six Möbius candidates preserving $B$. Eight negative controls must fail at their designated checks. The argument for unbounded $n$, including the preservation of multiplicities, is the fixed-germ proof in Section 3. The program checks the arithmetic. It does not formalize the analytic argument.

### Context and scope of the conclusion

The pair refutes the dichotomy in [Physics Commons PC-013029](https://openrsi.foundation/openrsi-physics/commons/p/PC-013029/) and [arXiv:2309.15382, Conjecture 1.7 in the linked preprint](https://arxiv.org/pdf/2309.15382). It answers the existence question in [arXiv:1810.11797, Problem 3.1](https://arxiv.org/pdf/1810.11797) affirmatively. The degree-11 equivariant map used upstairs is classical. See [Solving the quintic by iteration, §5, Proposition 5.3](https://math.dartmouth.edu/~doyle/docs/icos/icos.pdf) for the icosahedral construction in other coordinates. We derived the properties needed here directly.

I find no remaining gap in the counterexample argument. It disproves the proposed universal implication. A replacement classification of all isospectral pairs is beyond this conclusion.
