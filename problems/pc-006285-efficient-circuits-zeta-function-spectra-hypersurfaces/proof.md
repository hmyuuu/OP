# Local Gauss phases for zeta spectra of twisted chain and loop hypersurfaces

**PC-6285 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

We construct a weighted permutation on exactly the primitive middle dimension of a smooth degree-$d$ hypersurface in $N$ variables presented by $N$ monomials over a splitting field, allowing Frobenius to permute the coordinates. The weights use individual character orbits. The simultaneous splitting degree can be superpolynomial. A separate dyadic phase formula handles some individual orbits of exponential length, including all smooth quartic chains in characteristic two. For these families the unitary is efficient at arbitrary bit precision. Without either period restriction, a circuit of cost polynomial in $R$ and the input size matches the first $R$ power traces exactly in the ideal gate model. It matches the entire spectrum with multiplicity within angular error $\pi/(R+1)$. We prove the statements by computing all extension counts, including the coordinate strata and the signs from descent.

## 1. Statement and input

Write $q=p^f$, $N=n+1\ge3$, $d\ge3$, $a=d-1$, $w=N-2$, and
$L=\lceil\log_2 q\rceil+N\lceil\log_2 d\rceil$. Use $K_j=\mathbb F_{q^j}$ in a common algebraic closure. All logarithmic size bounds count bits.

On a set $V$ of $N$ vertices let $\tau$ be a disjoint union of the following directed graphs.

* A chain of length $l$ has $\tau(i)=i+1$ for $i<l$ and $\tau(l)=l$. A singleton represents a pure power.
* A loop of length $l\ge2$ has $\tau(i)=i+1$ cyclically.

Give a permutation $\sigma$ commuting with $\tau$. In split coordinates the polynomial and descent data are

$$
 F(X)=\sum_{v\in V} c_v X_v^a X_{\tau v},\qquad
 c_{\sigma v}=c_v^q,\quad c_v\ne0,\qquad
 x_{\sigma^r v}=x_v^{q^r}\quad (x\text{ rational over }K_r).
 \tag{1}
$$

For a cycle of $\sigma$ of length $s$ give one coefficient in $K_s$. The other coefficients are its conjugates. In a basis of $K_s/K_1$, the $s$ coordinate forms are the conjugate linear forms obtained by applying the embeddings to the basis elements. The change of basis is invertible by separability. This realizes (1) over $K_1$ and justifies the rationality condition on **affine** vectors. Equivalently use the finite étale algebra with one $K_s$ per cycle. The endomorphism on coordinates induced by $\tau$ is defined over $K_1$. Multiplication, powering and the sum over embeddings give a polynomial-size arithmetic description, even when expanding the form would be expensive. We assume this presentation is given. No recognition algorithm for a hidden change of coordinates is needed.

Assume the projective hypersurface $H$ is smooth. Section 2 gives a test. For each component $B$ put

$$
 D_B=\begin{cases}d a^{l-1}&\text{chain},\\ a^l-(-1)^l&\text{loop},\end{cases}
 \qquad
 M_B=\begin{cases}D_B/d &\text{if there is only one component},\\
 D_B &\text{otherwise}.\end{cases}
 \tag{2}
$$

The $M_B$ are prime to $p$. Set $\operatorname{ord}_1(q)=1$.

**Theorem 1 (exact spectrum).** Suppose that for each component one of the following holds, with the indicated bounds polynomial in $L$.

1. $\operatorname{ord}_{M_B}(q)\le B_0$, where $B_0$ is polynomially bounded.
2. A positive integer $b$ of polynomial bit length is given with $p^b\equiv -1\bmod M_B$.

The alternatives can vary between components. Use the same choice and witness for components exchanged by $\sigma$. Then there is a uniform efficient unitary $U$ of dimension

$$
 B_{\rm prim}=\frac{a^N+(-1)^N a}{d}
 \tag{3}
$$

satisfying

$$
 Z_H(T)=\frac{\det(I-q^{w/2}TU)^{(-1)^{N-1}}}
 {\prod_{j=0}^{w}(1-q^jT)} .
 \tag{4}
$$

In particular its eigenvalues are exactly the normalized reciprocal roots of the primitive factor, with multiplicities. There is no simultaneous period bound. The theorem covers arbitrary nonzero coefficients in (1).

**Theorem 2 (finite resolution).** For every smooth input (1) and integer $R\ge1$, there is a unitary $U_R$ of dimension (3), uniform at cost polynomial in $L,R$, with

$$
 \operatorname{Tr}(U_R^j)=\sum_i(\alpha_i/q^{w/2})^j
 \quad(1\le j\le R).
$$

Its eigenvalues admit a bijection to the normalized reciprocal roots with maximum circular angle distance at most $\pi/(R+1)$. This bound concerns multisets. It does not assert operator-norm closeness in any specified eigenbasis.

**Circuit convention.** The ideal circuit uses elementary gates with efficiently computable parameters, including the exact arbitrary-length cyclic Fourier transform of [Q] implemented by such gates. It acts on an explicitly ranked logical space with clean ancillas. For a fixed inverse-closed finite universal gate set one can approximate its clean-input isometry, also in controlled form, within norm $\eta$ at extra cost polynomial in $\log(1/\eta)$. The exact spectral assertions refer to the logical ideal circuit. Binary padding and work states are excluded. Section 7 specifies polynomial-size marked field descriptions for deterministic circuit generation and also a uniform high-success quantum setup from ordinary finite-field presentations. All description, setup and arithmetic costs are included. There is no oracle for algebraic numbers or for eigenphases.

### 1.1. Context and scope

The split diagonal circuit is Theorem 3 of [V]. The character-state Fourier identity there is used below. Classical diagonal power sums and the lifting relation are reviewed in [K], §1.4. For non-split diagonal surfaces compare [F], §2.3, and for forms of Fermat equations compare [T], §§3–4. Character expansions on tori and separation of coordinate strata are classical, as in [D], §§7–8. The single chain with characteristic dividing the degree is a Gabber hypersurface after reversing the coordinates. Compare [D], §6 and the classical $p$-adic computation in [G], §6, equation (6.5). The approximation algorithm of [A], §3.3 and Appendices B–C, uses a character expansion for torus counts. Its error and its output differ from (4).

Our contribution is to assemble the strata as actual basis states, including the two states for an even loop, and to distribute the extension-field Gauss sums and coefficients over a single step of a permutation. This yields the circuit, the long-period shortcut and the finite-resolution guarantee. We make no claim of priority for the classical identities or a classification of every efficiently realizable hypersurface.

## 2. Geometry and the characteristic

In $N$ split coordinates any smooth degree-$d$ form having at most $N$ monomials must have exactly one term $c_v X_v^{d-1}X_{\tau v}$ for every $v$. Indeed, the coordinate point $e_v$ must either be off the hypersurface or have some nonzero first derivative. These required terms are distinct since $d\ge3$. Two different non-self predecessors of the same vertex would give a singular point supported on just those two predecessors. Choose their nonzero coordinates so that the two contributions to the derivative at the common target cancel. All other derivatives and the form vanish. This proves the chain and loop decomposition, since a tail entering a nontrivial cycle would also give two non-self predecessors.

Here is the full smoothness check for (1).

* If $p\nmid d$, every chain of length at least two requires $p\nmid a$, and each loop requires $p\nmid D_B$. These conditions suffice.
* If $p\mid d$, there must be a single component. Any single chain works. A single loop works precisely when $p\nmid l$.

To see this, on a chain with $a$ invertible a nonzero coordinate before the last forces its successor to be nonzero at a critical point. Otherwise the next derivative is nonzero. Applying the derivative at the first nonzero coordinate then gives a contradiction. Only the last coordinate can remain and its derivative is $dc_l X_l^a$. If $p\mid a$ on a nonsingleton chain, taking just the last two coordinates nonzero allows cancellation in the last derivative and kills all others. When $p\nmid d$, Euler's identity places a nonzero critical vector on the hypersurface.

On a loop a zero coordinate at a critical point forces its predecessor to vanish, so a nonzero critical vector lies on the torus. Write $y_i=c_i X_i^a X_{i+1}$. The equations are $a y_i+y_{i-1}=0$. The monomial map on the geometric torus is surjective by the integer adjugate formula and extraction of roots, since its integral determinant $D_B$ is nonzero. Thus a nonzero critical vector exists precisely when $p\mid D_B$. If $p\mid d$, the $y_i$ at such a vector are equal and their sum vanishes precisely when $p\mid l$. Every component then has a nonzero critical vector. If there are two, either one is on the zero locus already or the two values can be canceled by rescaling over the algebraic closure. Finally for a single loop $D_B/d\equiv (-1)^{l-1}l\bmod p$ when $p\mid d$, by expanding $a=d-1$. This proves all assertions about (2).

## 3. A basis and its permutation

All fractions are in $\mathbb Q/\mathbb Z$, represented in $[0,1)$. Call the sum of the entries on a component its charge, recording it by the residue $c\bmod d$ if it equals $c/d$. A marking below is additional data, independent of the fractions.

**Chain.** Delete an initial even number of vertices, setting their fractions to zero. On the remaining suffix of length $h$ use the following possibilities, indexed locally from 1 to $h$.

* If $h=0$, there is one empty choice.
* If $h=1$, use $\theta_1=k/d$, $1\le k<d$.
* If $h\ge2$, set $\theta_h=k/(d a^{h-1})$, $\theta_{h-1}=-d\theta_h$, and $\theta_{i-1}=-a\theta_i$ for $2\le i<h$. Use $0\le k<d a^{h-1}$ with $a\nmid k$.

All entries of a nonempty suffix are nonzero. For $h\ge2$ these are exactly the solutions with nonzero entries to the displayed recurrences and $a\theta_1=0$. Summing gives charge $(-1)^{h-1} k\bmod d$ for $h>0$.

**Loop.** Use $\theta_l=k/D_B$, $\theta_{i-1}=-a\theta_i$ cyclically, for $1\le k<D_B$. These have all entries nonzero, with charge $(-1)^{l+1}k\bmod d$. For even $l$ add **two** all-zero choices, each marked by one of the two alternating vertex classes. A rotation through one vertex exchanges them.

Let $\mathcal S$ consist of all tuples of component choices of total charge zero. In the single-component case $d\mid k$ for every nonempty choice. Thus each denominator divides $M_B$, even in characteristic dividing $d$. The other cases follow directly from (2). Write $P$ for the permutation

$$
 (P\theta)_v=q\theta_{\sigma v},\qquad
 \text{marks of }P\theta=\sigma^{-1}(\text{marks of }\theta).
 \tag{5}
$$

Indeed all local relations and nonvanishing conditions are preserved by transport and multiplication by $q$, which is invertible on the denominators. For chains this also follows from the suffix characterization. The inverse transports in the opposite direction and multiplies by the modular inverse of $q$ on each denominator.

### 3.1. Ranking without a table of size $d$

For a component of length $l$ the number of choices of charge $c$ is

$$
 A_l(c)=\frac{a^l-(-1)^l}{d}+(-1)^l[\,c=0\,].
 \tag{6}
$$

For loops count residues of $k$ and add the two markings when appropriate. For a chain and $h\ge2$ the number in every residue is $a^{h-2}(a-1)$, since $a$ and $d$ are coprime. The remaining empty or singleton suffix gives the indicated correction. Equivalently the counts obey the two-step recurrence adding $a^{l-2}(a-1)$ to $A_{l-2}$. These are formal counts before imposing total charge zero, also when $p\mid d$.

Under cyclic convolution $A_l*A_m=A_{l+m}$, by expanding the constant and point-mass terms, with $A_0$ the unit point mass. This proves (3). To rank or unrank a tuple with target charge $t$, group choices for the next length $l$ by $c$. If the remaining lengths total $m$, the group size is $A_l(c)A_m(t-c)$. Separate $0$ and $t$ without duplication. All other groups have identical size, so quotient and remainder index them with the excluded residues skipped. Discard zero-size groups. Inside a group use the Cartesian product order and recurse on target $t-c$.

Locally the loop indices form a progression with zero removed and at most two extra choices. On a chain first select the suffix by its count. For $h\ge2$ write $k=b+di$ with $b$ the least residue of $(-1)^{h-1}c$. In $0\le i<a^{h-1}$ skip $i\equiv-b\bmod a$ by dividing the local rank by $a-1$ and skipping that residue in each block of $a$. All operations have polynomial cost on $O(L)$-bit integers. Store a rank in $[0,B_{\rm prim})$, use reversible decoding and encoding, and use $P^{-1}$ to clear temporary inputs after permutation. Outside the rank interval the circuit may act by the identity.

## 4. Computing the additive sums over every extension

Choose primitive generators $g_j$ of $K_j^\times$ compatible under norms. They exist by taking compatible roots of unity in the algebraic closure. More explicitly, for a finite set of degrees a generator in their common multiple degree gives all generators by norms. A compatible infinite family follows by compactness of the product of finite choice sets. Section 7 avoids building this common field.

For $(q^j-1)x=0$ define $\chi_{j,x}(g_j^t)=\exp(2\pi \mathrm{i}\,t x)$, and let $\psi_j$ use the absolute trace to $\mathbb F_p$ and the positive complex exponential. Put

$$
 G_j(x)=\sum_{y\ne0}\chi_{j,x}(y)\psi_j(y),\qquad
 H_j(x)=-G_j(x)/q^{j/2}\quad(x\ne0).
$$

We use $G_j(0)=-1$. For $x\ne0$, $|H_j(x)|=1$ and

$$
 H_j(qx)=H_j(x),\qquad H_{kj}(x)=H_j(x)^k .
 \tag{7}
$$

The first identity follows by a Frobenius substitution, the second is the signed Davenport–Hasse lifting relation [K, Theorem 1.4.4]. Our generators make the lift the same fraction, since the character lifts by norm. Restriction in the reverse direction multiplies a fraction by $(q^{kj}-1)/(q^j-1)$.

Fix $r\ge1$, write $Q=q^r$, $\rho=\sigma^r$, and let $\mathcal C$ be the cycles of $\rho$. For $t\in K_r^\times$ define

$$
 S_r(t)=\sum_{x\text{ satisfying }(1)}\psi_r(t F(x)).
$$

Before projection to total charge zero allow all formal labels of §3. Use only $P^r$-fixed labels in the following computation, meaning $\theta_v=Q\theta_{\rho v}$ with transported marks fixed. Even if $p\mid d$, such labels have denominators prime to $p$ because $(Q^{|C|}-1)\theta_v=0$ for $v\in C$. Here $P$ on formal labels can just be read as the fixed equations.

**Lemma 3.** With one representative $v$ of each $C\in\mathcal C$, and $m=|C|$ in the corresponding factor,

$$
 \frac{S_r(t)}{Q^{N/2}}
 =
 (-1)^{|\mathcal C|}
 \sum_{\text{fixed formal labels}}
 \prod_{\substack{C\in\mathcal C\\\theta_v\ne0}}
 H_{rm}(\theta_v)\,\chi_{rm,\theta_v}(t c_v)^{-1}.
 \tag{8}
$$

Each term is independent of the choices of representatives.

**Proof.** On each cycle $C$, the variable at its representative is free in $K_{rm}$, and the other variables are its successive $Q$-powers. The sum of conjugate monomials is a relative trace. Thus there is one additive-character factor per cycle with absolute character $\psi_{rm}$. Frobenius transport of the fraction by $Q^{-1}$ compensates for taking $Q$-powers of the coefficient and variable, proving representative independence. On a torus we use the identity

$$
 \psi_j(z)=\frac{1}{q^j-1}\sum_{(q^j-1)x=0}G_j(x)\chi_{j,x}(z)^{-1},
 \qquad z\ne0,
 \tag{9}
$$

which follows by character orthogonality.

**Chains.** An orbit of $m$ chains under $\rho$ collapses to a chain on $l$ variables over $E=K_{rm}$ of size $Z=Q^m$. Choose representatives on one chain. For $l\ge2$ split on whether the second variable is zero. If it is, the first variable is free and we obtain $Z$ times the sum for the chain starting at the third vertex. This is exactly deletion of a pair. Otherwise summing over the first variable yields

$$
 \sum_{\substack{a x=0\\x\ne0}}
 G_{rm}(x)\chi_{rm,x}(t c_1 X_2)^{-1},
$$

where only characters of $E^\times$ are included. The zero variable cancels the trivial-character term of (9). An incoming nontrivial character on a nonzero variable forces its successor to be nonzero, since if that successor vanishes the sum of the incoming character is zero. Expanding the next monomial then forces $\theta_{i-1}+a\theta_i=0$, or $\theta_{h-1}+d\theta_h=0$ at the end. Orthogonality cancels every denominator in (9). The singleton case similarly gives the nontrivial $d$-torsion characters. The empty case contributes 1. Each surviving suffix contributes $Z^{(l-h)/2}$ times $h$ Gauss factors with inverse coefficient characters. Normalization gives sign $(-1)^h=(-1)^l$, one minus per collapsed vertex.

**Loops.** Consider an orbit of $u$ loops of length $l$. On the first loop $\rho^u$ rotates by $k$ vertices. Put $b=\gcd(k,l)$, including $b=l$ for $k=0$. There are $b$ vertex cycles, each of length $m=ul/b$. Following successors on the quotient gives a loop of length $b$, possibly 1. Over $E=K_{rm}$ each monomial now has the form
$C_i Y_i^a Y_{i+1}^{Q^{j_i}}$, since the target may differ from the next representative by $\rho^{j_i}$. Here $C_i=t c_{v_i}$. On the full torus (9) forces

$$
 a\theta_{i+1}+Q^{j_i}\theta_i=0 .
$$

This is precisely the original relation at the next representative because its predecessor is $\rho^{-j_i}v_i$. One zero forces all fractions to vanish by going backwards. The nonzero solutions yield the factors in (8), with sign $(-1)^b$.

It remains to combine the trivial torus term $(-1)^b$ with the proper coordinate strata. In a proper nonzero run of $j$ consecutive vertices the last variable occurs only in its incoming edge. Summing over it gives $-1$ when there is an incoming edge, since the power of $Q$ is a field automorphism. Repetition gives $(Z-1)(-1)^{j-1}$, where $Z=Q^m$. Runs are independent. For a binary support word the transition weights $00,01,10,11$ are respectively $1,Z-1,1,-1$. The all-ones word accounts for the trivial torus term. Thus the combined contribution is

$$
 \operatorname{Tr}\left(\begin{pmatrix}1&Z-1\\1&-1\end{pmatrix}^{b}\right)
 =(1+(-1)^b) Z^{b/2},
$$

since the matrix squares to $ZI$. This includes $b=1$. There are two fixed choices of alternating marks precisely when $l$ and $k$ are both even, equivalently when $b$ is even. Then $(-1)^b=1$. In all other cases the residual contribution is zero. This proves the loop rule and, multiplying over component orbits, (8). $\square$

Call a cycle active when its fractions are nonzero. For an active cycle the restriction of its character to $K_r$ has fraction
$\theta_v(1+Q+\cdots+Q^{m-1})=\sum_{u\in C}\theta_u$, since the fixed fractions run through the same powers in reverse. Averaging (8) over $t\ne0$ therefore selects precisely the fixed labels in $\mathcal S$. The affine zero count is $Q^{N-1}+Q^{-1}\sum_{t\ne0}S_r(t)$. Remove the origin and divide by $Q-1$. With $\operatorname{Fix}_r$ denoting the fixed set of (5) on $\mathcal S$, we get

$$
 N_r=\sum_{j=0}^{w}Q^j+
 Q^{w/2}(-1)^N\operatorname{sgn}(\sigma)^r
 \sum_{\theta\in\operatorname{Fix}_r}
 \prod_{C\ {\rm active}}
 H_{rm}(\theta_v)\chi_{rm,\theta_v}(c_v)^{-1},
 \tag{10}
$$

using $(-1)^{|\mathcal C|}=(-1)^N\operatorname{sgn}(\sigma)^r$.

## 5. One step of the unitary

Fix one distinguished vertex $v_s$ in each $\sigma$-cycle of length $s$ (the notation is local to the cycle). For each nonzero fraction $x$ let $e(x)$ be its period under multiplication by $q$. Choose a unit complex number $h(x)$ subject to

$$
 \prod_{i=0}^{e(x)-1}h(q^i x)=H_{e(x)}(x).
 \tag{11}
$$

The rule may depend on the component orbit under $\sigma$, consistently along that orbit. Set $h(0)=1$. For example, place $H_{e(x)}(x)$ at the smallest representative of the fraction orbit and 1 elsewhere. This always works by (7).

At the distinguished vertex put $A=q^s$ and use the coefficient phase

$$
 C_s(x)=\chi_{s,\,\lfloor Ax\rfloor/(A-1)}(c_{v_s})^{-1}.
 \tag{12}
$$

At zero this is 1. Use the representative of $x$ in $[0,1)$ before taking the floor. Our step is

$$
 U|\theta\rangle=\operatorname{sgn}(\sigma)
 \left(\prod_{v\in V}h(\theta_v)\right)
 \left(\prod_{\sigma\text{-cycles}}C_s(\theta_{v_s})\right)
 |P\theta\rangle .
 \tag{13}
$$

It is unitary because (5) is a bijection and all weights have modulus one.

**Lemma 4 (local products).** For $\theta\in\operatorname{Fix}_r$ the product of weights along $r$ steps is the sign and product inside (10), excluding the universal $(-1)^N$.

**Proof.** Follow a fraction and its location by
$(v,x)\mapsto(\sigma^{-1}v,qx)$. The $r$-step trajectories starting in a single $\rho$-cycle of length $m$ concatenate to a closed path of length $rm$, because at time $r$ each entry agrees with the original entry at its new vertex. A zero fraction gives no phase on this path. Otherwise $e(x)\mid rm$ and equations (11) and (7) give $H_{rm}(x)$.

Start the path at a visit to the distinguished vertex of the containing $\sigma$-cycle, with fraction $y$. Since $s\mid rm$, there are $k=rm/s$ visits with fractions $y_i=\{A^i y\}$ for $0\le i<k$, where braces denote fractional part. In particular $y_k=y_0$. Then

$$
 \sum_{i=0}^{k-1}\frac{\lfloor A y_i\rfloor}{A-1}
 =\sum_{i=0}^{k-1}y_i
 \equiv y\frac{q^{rm}-1}{q^s-1}\pmod{1} .
 \tag{14}
$$

This is exactly the restriction fraction from $K_{rm}$ to $K_s$. If the path started originally at $v$ and reached $v_s$ in $j$ steps, then $c_v=c_{v_s}^{q^j}$ and $y=q^j x\bmod 1$. Consequently the coefficient product is $\chi_{rm,x}(c_v)^{-1}$, even when $v_s$ lies outside the starting $\rho$-cycle. The sign contributes $\operatorname{sgn}(\sigma)^r$. $\square$

Only fixed labels contribute to the trace of a weighted permutation. We have now proved, without a period bound,

$$
 N_r=\sum_{j=0}^{w}q^{jr}+(-1)^N q^{rw/2}\operatorname{Tr}(U^r).
 \tag{15}
$$

Taking formal exponentials with weights $T^r/r$ yields (4), using
$\log\det(I-zU)=-\sum_{r\ge1}\operatorname{Tr}(U^r)z^r/r$.
The ambient factors are divided out as prescribed, including any coincidence in even middle dimension. Equality of the resulting polynomials gives equality of the multisets, including repeated roots. Equation (14) is useful computationally because the coefficient gates never need a field larger than the one specifying the coefficient.

## 6. Efficient choices of Gauss phases

### 6.1. Short individual periods

When the first alternative of Theorem 1 holds, iterate multiplication by $q$ on the fraction for at most $B_0$ steps. This finds its minimum and its period $e$, which divides $\operatorname{ord}_{M_B}(q)$. Implement the example after (11) using a single normalized signed Gauss phase on $K_e$ at the minimum. One can loop over all possible $e\le B_0$ with mutually exclusive controls. There is no search over the possible fractions or the orbit of a full basis vector.

### 6.2. A dyadic phase for long periods

Assume $p^b=-1\bmod M_B$. Treat order-two characters by §6.1 with $e=1$. For a fraction of reduced denominator $m>2$ define

$$
 \delta_m =
 \begin{cases}
 -1 & p\text{ odd and }(p^b+1)/m\text{ odd},\\
 1 & \text{otherwise}.
 \end{cases}
 \qquad
 h(x)=
 \begin{cases}
 1 & \delta_m=-1,\\
 \exp\!\big(2\pi i f/2^{\,2+\nu_2(b)}\big)&\delta_m=1 .
 \end{cases}
 \tag{16}
$$

Here $\nu_2$ denotes the exponent of 2 in a positive integer. Neither the period nor a factorization of the witness is required. Compute the parity test by modular powering modulo $2m$.

To prove the rule, let $u$ be least positive with $p^u=-1\bmod m$. The cyclic group generated by $p$ modulo $m$ has order $2u$ and $b/u$ is odd, since $-1$ has order two. Set $P_0=p^u$. Over $\mathbb F_{P_0^2}$ each character $\chi$ of order $m$ is trivial on $\mathbb F_{P_0}^\times$. For a nonzero trace-zero element $z$, the sum of $\chi$ on the nonzero part of the relative trace-zero fiber is $(P_0-1)\chi(z)$. All nonzero trace fibers have equal character sum by scaling, hence each has sum $-\chi(z)$. Summing against the canonical additive character gives $G=P_0\chi(z)$.

In characteristic two $z$ belongs to the subfield. For odd $p$, $z^{P_0-1}=-1$ gives an exponent congruent to $(P_0+1)/2$ modulo $P_0+1$ in a primitive generator. Hence $\chi(z)=(-1)^{(P_0+1)/m}$, since an odd quotient implies even $m$ and the numerator of the fraction is then odd. The quotient $(p^b+1)/(P_0+1)$ is odd in odd characteristic. This proves $\chi(z)=\delta_m$.

Now $2u\mid f e(x)$. Norm lifting from this quadratic field over $\mathbb F_{P_0}$ to $K_{e(x)}$ yields

$$
 H_{e(x)}(x)=(-\delta_m)^{f e(x)/(2u)}.
$$

Indeed any character of order $m$ there is a norm lift, and the computation holds for every character of that order. Since $\nu_2(b)=\nu_2(u)$, the integers $f e(x)/2^{1+\nu_2(b)}$ and $f e(x)/(2u)$ have the same parity. Raising (16) to the $e(x)$-th power proves (11). This is how a single step can handle a field degree exponential in the input length. The circuit implements a dyadic angle on each visit, without choosing a distinguished fraction on that long orbit.

### 6.3. Truncation and proof of Theorem 2

For a vertex in a $\sigma$-cycle of length $s$, test whether any $1\le j\le R$ satisfies $q^{sj}x=x$. If so, the period $e$ is at most $sR$. Use the minimum rule of §6.1. Otherwise set $h(x)=1$. Keep (12), (5), and the permutation sign unchanged. Equivalently we retain precisely the nonzero fractions with $e/\gcd(e,s)\le R$. Using just $e\le R$ can discard required phases when variables are permuted.

Consider any whole-label orbit of length $t\le R$. Returning after $t$ applications of (5) implies $q^{st}x=x$ at the original vertex, by repeating the return $s$ times. Thus on this entire orbit the truncated operator agrees with the exact operator that uses the minimum rule everywhere. Orbits longer than $R$ contribute zero to every positive power trace through $R$. For a length-$t$ weighted cycle the characteristic polynomial is $X^t-\omega$ with $\omega$ the product of its weights. If that product changes, the two regular $t$-gons can be paired by a rotation of angle at most $\pi/t$, taking the principal angle of the ratio divided by $t$. Pair orbit by orbit. This proves the trace and matching claims. The field degree required is at most $NR$, so §7 gives the asserted cost. In particular the dependence on desired angular error here is polynomial in its reciprocal. This last argument alone gives no polynomial bound in the number of requested precision bits.

## 7. Uniformity and cost

### 7.1. Field data

Let $J=\max(N,B_0,1)$ in Theorem 1, using $B_0=1$ if only (16) and quadratic characters are needed, and $J=NR$ in Theorem 2. For marked input take explicit arithmetic presentations of $K_j$, $1\le j\le J$, inclusions for degrees dividing one another, and compatible primitive generators. All are independent of the spectrum. Coefficients in (1) are given in these fields. A fixed finite table of such data extends to the convention of §4. To see this, embed the fields compatibly and choose any generator in a common multiple degree. The given generators differ from its norm images by unit exponents modulo $q^j-1$. These exponents agree modulo $q^{\gcd(i,j)}-1=\gcd(q^i-1,q^j-1)$ by compatibility. The generalized Chinese remainder theorem gives a simultaneous unit modulo the lcm, which extends to a unit modulo the large group order by avoiding its other prime factors. Compactness gives the extension to all degrees. This argument proves existence only and incurs no large-field computation.

Here are explicit size and setup details so the markings need not be treated as advice. Present $K_1$ in a polynomial basis over the prime field. For each prime $\ell\le J$ form a tower of degree-$\ell$ extensions up to the largest power $\ell^j\le J$. Form each required $K_h$ by tensoring the indicated tower levels over $K_1$. These degrees are pairwise coprime, so the factors are linearly disjoint and the tensor product is a field. The natural inclusions are consistent by construction. One can embed all towers in an algebraic closure at once. The multiplication structure constants in these bases and the inclusion matrices have total size polynomial in $J,\log q$. All arithmetic, trace matrices and variable powering use polynomial time.

In the unmarked model use one common field presentation per coefficient degree $s$ with the indicated Frobenius conjugates. Transfer it by finding one root of its defining polynomial over $K_1$ in the tower model of $K_s$. Use the same embedding for all those coefficients. Vertices joined by an edge have equal $\sigma$-cycle lengths. On chains the permutation transports whole chains in order, and on loops it commutes with the invertible successor. Thus changing the embedding at degree $s$ only reindexes all vertices of that degree by the same power of $\sigma$, preserving (1) up to isomorphism. There is a uniform bounded-error setup producing a marked description. It is run **once**, with the classical output then fixed for the circuit and its controlled uses. We detail how to synchronize the generators.

Construct $g_h$ in increasing degree. Let $M=q^h-1$, $M_i=q^i-1$, $D=\operatorname{lcm}_{i\mid h,\ i<h} M_i$, taking the empty lcm to be 1. From the previously constructed generators obtain an element $y$ of order $D$ whose $(D/M_i)$-th powers are $g_i$. Indeed, take integers $b_i$ with $\sum_i b_i D/M_i=1$ and put $y=\prod_i g_i^{b_i}$. Existence of a simultaneous primitive $D$-th root with the prescribed powers follows by the same Chinese remainder argument as above, and the Bézout expression must equal it. Use $y=1$ for the empty list.

Split $M/D=C_0 C_1$ with $C_1$ containing exactly the prime powers in $M/D$ supported on primes dividing $D$. Any such prime $\ell$ divides $h$. In fact it divides some $M_i$ but has higher valuation in $M$, and $M/M_i$ is congruent to $h/i\bmod\ell$. Thus trial division through $h$ suffices. Take a primitive element of $K_h$ by the standard finite-field generator routine [A, Lemma C.3]. Its $(M/C_0)$-th power has order $C_0$. Multiply this by $y^{C_0^{-1}\bmod D}$, interpreting the latter as 1 when $D=1$. The result has order $DC_0$ and $C_0$-th power $y$. For each prime factor $\ell$ of $C_1$, with repetitions, take any $\ell$-th root in $K_h$. It exists by cyclicity since $\ell$ times the current order divides $M$, and has exactly $\ell$ times the current order since $\ell\mid D$. The output has order $M$ and $(M/D)$-th power $y$.

These small-degree root operations and construction of the towers use only elementary randomized polynomial arithmetic. For example, a random monic polynomial of prime degree $\ell$ over a field of size $Z$ is irreducible with probability $(Z^\ell-Z)/(\ell Z^\ell)\ge1/(2\ell)$ by counting elements of degree $\ell$. Test by Frobenius powers and gcd. To find a root of a split squarefree polynomial, a random residue polynomial takes independent uniform values at its roots by interpolation. In odd characteristic split by the test $z^{(Z-1)/2}=1$ via modular powering and gcd, and in even characteristic by absolute trace zero. For any two distinct roots the probability of separation is bounded below by a positive constant. Recurse until a linear factor is found. The root polynomials above split and are separable. These bounds allow a polynomial trial cap with total failure probability at most $\xi$ at cost polynomial in $J,\log q,\log(1/\xi)$, including the generator calls by a union bound. On success any compatible choices give the same spectrum by (15). For deterministic uniformity with marked input all this setup may be omitted. Reading the markings still counts in the cost.

### 7.2. Coherent character and Gauss phases

We give implementation details because a procedure that merely estimates separate Gauss sums to additive accuracy would not immediately give the claimed coherent precision. We use positive Fourier signs. Fix $E=K_j$, $Z=|E|$, $M=Z-1$, $g=g_j$. Write

$$
 |\gamma_k\rangle=M^{-1/2}\sum_{t=0}^{M-1}\exp(2\pi\mathrm{i}\, kt/M)|g^t\rangle .
$$

If $M=1$ only trivial coefficient phases occur and these gates are skipped.

The following preparation gives clean ideal gates without knowing the prime factors of $M$. Prepare a uniform exponent, compute $g^t$ for exponent $t$ in a second register, and Fourier transform the exponent modulo $M$. This yields $M^{-1/2}\sum_k |k\rangle|\gamma_k\rangle$. We prepare a list of such references coherently with the gcd of their indices and $M$ equal to 1. Start with current gcd $D=M$. For $D>1$, append a fresh pair and two uniform bits encoding $t\in\{0,1,2,3\}$. Mark

$$
 u=k\bmod D,\qquad u\ge1,\qquad 4(u-1)+t<D .
$$

Exactly $D$ of the $4D$ residue pairs are marked. The good probability is $1/4$ for every previous branch. One ordinary amplitude amplification step, reflecting the marked part and then reflecting about the fresh prepared state, maps to its normalized good part. Indeed the initial good amplitude is $\sin(\pi/6)$ and the resulting one is $\sin(3\pi/6)=1$. Compute the new gcd $\gcd(D,k)$, a proper divisor at most $D/2$. Pad finished branches with idle operations. After $\lceil\log_2 M\rceil$ rounds the gcd is 1 on all branches. This uses exact cyclic transforms [Q, §§2, 4, 5.1] and reversible classical arithmetic only.

Given a desired index $k$ coherently, use the extended Euclidean algorithm to compute coefficients $b_i$ such that $\sum_i b_i k_i=k\bmod M$ for the reference indices $k_i$. On a field register $x\ne0$ the permutation
$y_i\mapsto y_i/x^{b_i}$ on each reference multiplies amplitudes by $\chi_{j,k/M}(x)$ and otherwise leaves the reference unchanged. Extend it as the identity for $x=0$. This phase is independent of the reference branch, so all auxiliary computations and reference preparation can be inverted. It directly implements (12) with the negative index.

On a fresh uniform nonzero field register it creates $|\gamma_k\rangle$. For $k\ne0\bmod M$ the additive Fourier transform

$$
 |x\rangle\longmapsto Z^{-1/2}\sum_{y\in E}\psi_j(xy)|y\rangle
$$

takes $|\gamma_k\rangle$ to $(G_j(k/M)/\sqrt Z)|\gamma_{-k}\rangle$. This follows by substituting $xy$ for $x$ in every nonzero output coefficient. The zero output amplitude vanishes. Apply the same character phase again to obtain the uniform nonzero state, undo its preparation and include the minus sign of $H_j$. The transform is a tensor product of prime cyclic transforms followed by an invertible change of basis using the trace pairing [A, Proposition B.2]. Uniform interval states can be prepared by an arbitrary-length Fourier transform on zero followed by a reversible encoding of the interval. This also prepares the uniform nonzero field state by indexing the nonzero digit strings.

All exact transform conventions here include the phase. If a transform implementation supplies a fixed global phase, one may cancel it by using its inverse on a separate uniform state whose exact image under the ideal inverse is the computational basis state $|0\rangle$, then reprepare that uniform state with real rotations. Equivalently use the phase-fixed compute, copy and uncompute implementation in the exact Fourier construction. For the former convention the auxiliary uniform state can be prepared directly by successive interval bisection with real square-root amplitudes. For a fixed interval starting at zero, at each depth there is at most one partially filled prefix, so the other occupied prefixes use Hadamards. This costs polynomially many gates.

### 7.3. Cost and precision

All integer moduli for labels divide numbers with $O(L)$ bits. Loop over the at most $N$ vertices and polynomially many possible short degrees with reversible controls. Field registers have at most $O(J\log q)$ bits. The phase (16) can be selected by testing the denominator, the parity test and the fixed witness. Its binary angle has polynomial description length. A bound for a given family can be used directly as $B_0$, or short return witnesses can be supplied and checked by modular powering. No iteration to a large $b$ is needed. Classical circuit generation on marked data, gate count and space are polynomial in $L,J$ and the lengths of the witnesses. In particular the ideal operation returns all scratch space to zero on the entire logical space, including inputs entangled with other registers.

For a circuit of $G$ elementary gates approximate phase-sensitive controlled gates to error at most $\eta/G$ each. The telescoping norm bound is $\eta$. Standard inverse-closed universal gate synthesis [S] gives polynomial overhead in $\log(G/\eta)$ per gate. Relative phases can be retained by compiling special-unitary extensions, placing compensating determinants on an unused ancilla sector. Controlled versions can be formed before compilation. This proves the resource claims of both theorems.

## 8. Consequences and examples

**Point counts.** A uniform rank and a controlled Hadamard test give the real part of $\operatorname{Tr}(U)/B_{\rm prim}$ in expectation, using a random classical rank or a purified uniform mixture. A pure uniform superposition without a copy would in general give a different matrix element. By (15) an error $\epsilon$ in the normalized real trace costs at most
$\epsilon B_{\rm prim}q^{w/2}$ in $N_1$. Theorem 2 with $R=1$ suffices for this application on every smooth input (1). For failure probability $\delta$, independent bounded trials give sampling error at most $\epsilon/2$ with $O(\epsilon^{-2}\log(1/\delta))$ trials. Choose controlled isometry error at most $\epsilon/4$ to bound the bias by $\epsilon/2$, and budget setup failure separately.

**Non-split diagonal forms.** For singleton chains the condition is on $d$, with arbitrary descent permutations and coefficients. In particular $d\mid q^j-1$ for polynomial $j$ suffices. For $q=2$, $d=3^k$ the order is $2\cdot3^{k-1}$, but the witness $b=3^{k-1}$ works. Indeed $\nu_3(2^{3^i}+1)=i+1$ by cubing and factoring $X^3+1$ at $X\equiv-1\bmod 3$. The second factor $X^2-X+1$ has valuation exactly one there. Together with the order modulo 3 this proves the order formula. A three-variable label with numerators $1,1,d-2$ already exhibits the long period without twisting.

**Smooth quartics with exponentially long periods.** Take $p=q=2$, $d=4$, and the chain

$$
 X_1^3 X_2+\cdots+X_{N-1}^3X_N+X_N^4 .
$$

It is smooth by §2 even though every diagonal quartic in characteristic two has vanishing gradient. Now $M_B=3^{N-1}$ and $b=3^{N-2}$ works. The full suffix with $k=4$ has last fraction $1/3^{N-1}$, so the longest individual character period is exponential in $N$. Formula (16) gives the phase $\mathrm{i}$ for each nonzero entry. More generally Theorem 1 covers this chain over every $q=2^f$ with nonzero coefficients, using the same witness and (12).

**Corollary 5 (exact finite gate family).** Over $\mathbb F_2$ the quartic chain above has the following primitive polynomial, with $t_j=2\cdot3^{j-2}$ for $j\ge2$.

$$
 \det(I-2^{w/2}TU)=
 (1-2^{w/2}T)^{[2\mid N]}
 \prod_{\substack{2\le j\le N\\ j\equiv N\bmod2}}
 \left(1-(-1)^N 2^{w t_j/2} T^{t_j}\right).
 \tag{17}
$$

For an active suffix of length $j\ge2$ the possible last fractions are $z/3^{j-1}$ with $z$ a unit modulo $3^{j-1}$. Every earlier fraction is determined by it. Multiplication by 2 is a single cycle of length $t_j$ on these units by the order formula above. Its step phase is $\mathrm{i}^j$ and the cycle product is $(-1)^j=(-1)^N$. The singleton suffix cannot have charge zero. The empty suffix occurs once for even $N$. These observations give (17). For $N=3$ the primitive numerator is $1+8T^6$, giving $N_6=113$.

This provides an especially simple circuit. Concatenate intervals of lengths $t_j$ with the optional singleton for the empty suffix. On each nonsingleton interval increment cyclically and apply phase $\mathrm{i}^j$. Acting on this orbit index avoids any conversion between the residue $z$ and its position in the orbit. Endpoints have $O(N)$ bits. Reversible comparison, modular increment and two phase bits suffice. Thus even a fixed finite library of NOT, CNOT, Toffoli and the phase gate $\operatorname{diag}(1,\mathrm{i})$ realizes the spectrum exactly with polynomially many gates and clean ancillas. No field table, Fourier transforms or rotation approximations enter this corollary.

**Large simultaneous degree.** For $q=2,d=3$ take one loop of each even length $2,4,\ldots,2k$, with $k\ge2$. All are smooth and $M_B=2^l-1$ has order $l$ for each length. The common order is $2\operatorname{lcm}(1,\ldots,k)$ with $N=k(k+1)$. It grows faster than every polynomial in $N$. For instance every $\binom{k}{i}$ divides $\operatorname{lcm}(1,\ldots,k)$ by the factorial valuation formula, since each prime power at most $k$ contributes at most one to the valuation difference. The maximum binomial coefficient is at least $2^k/(k+1)$. The circuit needs only degrees at most $2k$ for the Gauss phases.

**Limits.** The construction uses the supplied chain and loop presentation. It leaves open the general spectral synthesis question, including bit-efficient exact-spectrum synthesis for arbitrary diagonal degrees with long periods lacking the shortcut. The estimates do not imply a classical speedup separation or efficient exact recovery of all integer point counts.

## References

* [V] [Quantum Computing and Zeroes of Zeta Functions](https://arxiv.org/abs/quant-ph/0405081), §§4–6, especially Theorem 3.
* [A] [Quantum Algorithms and Hardness for Point-Count Approximation over Finite Fields](https://arxiv.org/abs/2608.23929), §3.3 and Appendices B–C.
* [K] [Prehistory of the Weil conjectures](https://kskedlaya.org/weil-cohom/chapter-1.html), Theorems 1.4.4–1.4.5.
* [D] [A note on RH for curves and hypersurfaces over finite fields](https://web.math.princeton.edu/~nmk/baby16.pdf), §§7–8.
* [G] [Computing zeta functions of nondegenerate hypersurfaces with few monomials](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/F003342AAF6ABD0BD4EC0D2235051656/S1461157012001179a.pdf/computing_zeta_functions_of_nondegenerate_hypersurfaces_with_few_monomials.pdf#page=32), §6.
* [T] [On the Zeta Function of Forms of Fermat Equations](https://arxiv.org/abs/math/0301186), §§3–4.
* [F] [A Brauer–Siegel theorem for Fermat surfaces over finite fields](https://arxiv.org/abs/1612.08721), §2.3.
* [Q] [Exact quantum Fourier transforms](https://arxiv.org/abs/quant-ph/0301093), §§2, 4, 5.1.
* [S] [The Solovay–Kitaev algorithm](https://arxiv.org/abs/quant-ph/0505030), §§2–4.
