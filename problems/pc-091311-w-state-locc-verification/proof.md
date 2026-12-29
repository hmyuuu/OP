# LOCC verification of W states at the separable limit (OP-0061)

**Contributor**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Status: partial.** Equality is proved for n = 3, …, 12. A lower bound 0.555 is proved for all n ≥ 3. Equality for every n ≥ 13 stays open.

## 1. Results

Let $s=s_n=\sqrt{2n/(n-1)}$, $\beta=1/(1+s)$, $\nu_*(n)=1-\beta=s/(1+s)$.

**Theorem A.** For every $n\in\{3,4,\dots,12\}$ there is a finite LOCC protocol, with shared randomness, whose gap is exactly $\nu_*(n)$. So $\nu_{\rm LOCC}(n)=\nu_*(n)$, and the supremum is attained.

**Theorem B.** For every $n\ge3$, $\nu_{\rm LOCC}(n)\ge0.555$.

The upper limit for large $n$ is $2-\sqrt2\approx0.5858$. The lower bound quoted in the problem was $1/(1+e)\approx0.269$. So Theorem B closes most of that range.

**Theorem C (criterion).** Let $n\ge4$, and take a "balanced" protocol as in Section 3. Let $A$ be its pass probability on $|0\cdots0\rangle$.
Mixing it with the Z test gives gap exactly $\nu_*(n)$ when three conditions hold:

1. $A\ge\beta$;
2. $\lambda_{21}=\lambda_{22}$;
3. $\lambda_{kj}\le A$ for all $k\ge3$.

Condition 2 is equivalent to $\mathbb E_{\rm rej}[e_4(y)]=0$ over the all-$|0\rangle$ reject leaves. For $n=3$ only conditions 1 and 3 are needed.

Theorems A and B are computer-assisted. Sections 2–6 give the full mathematical argument. The remaining finite checks are done by `verify_all.py`. Section 7 states what it checks and how its errors are bounded.

## 2. Units and the upper bound

Put $\kappa=\sqrt{n(n-1)/2}$. Then $s(n-1)/2=\kappa$ and $n/\kappa=s$.

A product vector $\bigotimes_i(|0\rangle+z_i|1\rangle)$ is written with $z_i=\sqrt\kappa\,y_i$. Let $S=\sum y_i$, $P=\sum|y_i|^2$, $e_2=\sum_{i<j}y_iy_j$.

**Lemma 1 (saturation).** With $E=|e_2|$,
$$(E-1)^2+(2E+P-|S|^2)\ \ge\ 0 .$$
*Proof.* $2e_2=S^2-\sum y_i^2$ gives $|S|^2\le 2E+P$. ∎

Expand the left side. It reads $|S|^2\le P+1+E^2$. In sector weights this is the inequality of the problem statement. Summed over the product terms of a separable pass operator that fixes $W_n$, it gives $\lambda_2\ge\beta$. So $\nu_{\rm LOCC}(n)\le\nu_*(n)$.

Equality for a pass vector needs $E=1$ and $|S|^2=2E+P$. So saturating pass vectors are of two kinds, up to a common phase:

- **flight leaves:** real $y$ with $e_2(y)=1$;
- **one-leaves:** $|1\rangle_p\otimes\bigotimes_{i\ne p}(|0\rangle+z_i|1\rangle)$ with $\sum_{i\ne p}y_i=0$ (the limit $y_p\to\infty$).

A reject vector must be orthogonal to $W_n$. We use two kinds: $\sum y_i=0$, or at least two factors $|1\rangle$.

## 3. Balanced LOCC protocols

**State.** At each time the effect that has been applied to party $i$ is proportional to
$$E_i=\begin{pmatrix}1&\sqrt\kappa\,b_i\\ \sqrt\kappa\,b_i&\kappa d_i\end{pmatrix},\qquad V_i=d_i-b_i^2\ge0 .$$
The branch weight $w$ is the probability of the branch on input $|0\cdots0\rangle$. The start is $E_i=1$, so $b_i=0$, $d_i=\delta_n=1/\kappa$, $w=1$. A party with $V_i=0$ is *finished*; then $y_i=b_i$.

**Local moves.** Let $E_p=qE_p^++(1-q)E_p^-$ with $E_p^\pm\ge0$ and $0<q<1$. While $V_p>0$ the matrix $E_p$ is invertible. The Kraus operators $\sqrt{q_\pm}\,(E_p^\pm)^{1/2}E_p^{-1/2}$ are then a legal two-outcome measurement of party $p$. So any splitting of $(b_p,d_p)$ as a mean of two points in $\{d\ge b^2\}$ is allowed. An outcome $|1\rangle$ is also allowed: it removes mass from $d_p$ only, and its weight is the removed mass times $w$.

**Balance function.** Let $S,P,e_3$ now refer to $b$, and define
$$M=\sum_i d_i(S-b_i)+3e_3(b)-S .$$

**Lemma 2.** With $X=\sum_iV_i+e_2(b)-1$ we have $M=XS-\sum_ib_iV_i$.

*Proof.* Insert $d_i=V_i+b_i^2$ and $3e_3=\tfrac12(S^3-3SP)+\sum b_i^3$. ∎

**Lemma 3 (line move).** Fix a party $p$. Let $B=S-b_p$, $D=\sum_{i\ne p}d_i$, $e=e_2$ of the other $b_i$. If $B\ne0$, moving $(b_p,d_p)$ along the direction $(1,\sigma)$ with $\sigma=(1-D-3e)/B$ keeps $M$ fixed.

*Proof.* $M$ is affine in $(b_p,d_p)$. Its $b_p$-coefficient is $D-1+3e$. Its $d_p$-coefficient is $B$. ∎

The line through $(b_p,d_p)$ with slope $\sigma$ meets the parabola $d=b^2$ on both sides, at displacements $u_+>0>u_-$. At displacement $u$ the new value is $V_p=(u_+-u)(u-u_-)$.

**The moves.** A *balanced protocol* uses these moves only. "Fresh" means $b_p=0$, $V_p>0$. A *leader* is a party with $b_p\neq0$ and $V_p>0$. At most one leader exists.

- **L** (line move): replace $(b_p,d_p)$ by two points on the line of Lemma 3, at displacements $f_1u_+$ and $f_2u_-$, $0<f_1,f_2\le1$. If $f=1$ the party is finished.
- **V** (split, only when $S=0$ and no leader exists): a fresh party goes from $d_p$ to $d'<d_p$ or $d''>d_p$, with the same mean.
- **B** (burn, only when $S=0$ and no leader exists): measure whether a fresh party is $|1\rangle$, with strength $d_p-d_p'$. If $|1\rangle$ is found, measure all unfinished parties in the Z basis. Pass iff none of them gives $|1\rangle$.
- **S** (launch, only when $S=0$ and no leader exists): a fresh party $p$ gets $b_p=\pm x\sqrt{d_p}$ with probability ½ each, $0<x\le1$, and $d_p$ unchanged. It is allowed only if
$$\sum_{i\ne p}V_i=1+\tfrac12P .\tag{1}$$
- **Stop.** If all parties are finished and $S\ne0$: pass. If $S=0$: measure all unfinished parties in the Z basis, and pass iff exactly one gives $|1\rangle$.

**Lemma 4.** A balanced protocol always passes $W_n$. All pass vectors are flight leaves or one-leaves. All reject vectors are orthogonal to $W_n$.

*Proof.*
(i) $M=0$ holds in every state. At the start $b=0$, so $M=0$. If $S=0$ and there is no leader, all $b_iV_i=0$, so $M=0$ by Lemma 2; moves V and B keep $b$. After a launch, $S=b_p$, and $e_2(b)=-P'/2$, where $P'$ is the old $P$. Lemma 2 gives $M=S\,(\sum_{i\ne p}V_i-P'/2-1)$, which is 0 by (1). Move L keeps $M$ by Lemma 3.
(ii) If no leader exists, $M=0$ and Lemma 2 give $XS=0$. So $S=0$ or $X=0$. When all parties are finished and $S\ne0$, then $e_2=1$: a flight leaf.
(iii) If $S=0$ and there is no leader, an outcome $|1\rangle$ of one party with all other unfinished parties in $|0\rangle$ is a one-leaf. An outcome with no $|1\rangle$ has $\sum y_i=0$. The other outcomes have two or more factors $|1\rangle$.
(iv) The reject effects annihilate $W_n$, so $\Omega W_n=W_n$. ∎

**Symmetrization.** Before the protocol we apply a random permutation of the parties, and undo it by relabelling. We also apply a random common phase $\mathrm{diag}(1,e^{i\phi})^{\otimes n}$. A finite set of more than $n$ equally spaced phases is enough. Both leave $W_n$ fixed up to a phase.

**Launch signs.** Call the parties finished between two launches a *block*. At a launch, earlier parties satisfy $\sum b_i=0$. All later moves depend on them only through $P$. So the later moves are the same for both signs after a global reflection. Hence the relative signs of the blocks are independent and uniform. A leaf value is the average over these signs.

## 4. Sector values

After symmetrization $\Omega$ commutes with $S_n$ and with the excitation number. The weight-$k$ space is the multiplicity-free sum of the irreps $[n-j,j]$, $0\le j\le\min(k,n-k)$. So $\Omega$ is a scalar $\lambda_{kj}$ on each sector. $W_n$ is sector $(1,0)$.

For $T,T'$ of size $k$ with $|T\cap T'|=i$, let $c_i(n)$ be the projector entry divided by the dimension of $[n-j,j]$. The highest-weight vector (a product of $j$ singlets and a Dicke state) gives, with $l=k-j$, $r=n-2j$,
$$c_i=\sum_{a+q=i}\frac{\binom ja(-1)^{j-a}\binom lq\binom{r-l}{l-q}}{\binom nk\binom ki\binom{n-k}{k-i}} .$$
Then
$$\lambda_{kj}=\kappa^k\sum_{i=0}^kc_i(n)\,G_{k,i},\qquad
G_{k,i}=\sum_{\rm leaves}w\,[s^{k-i}t^{k-i}u^i]\prod_m\bigl(1+(s+t)y_m+u\,y_m^2\bigr).\tag{2}$$
A one-leaf with factor $|1\rangle_p$ of burned mass $\mu$ contributes $\mu w\,[s^{k-i}t^{k-i}u^{i-1}]\prod_{m\ne p}(\cdots)$.

**Lemma 5.** For a balanced protocol $\lambda_{00}=\lambda_{20}=A$, $\lambda_{10}=1$ and $\lambda_{11}=1-sA$.

*Proof.* A flight leaf of weight $w$ has $|e_2|=1$. So it adds $w$ to $\lambda_{00}$ and $w$ to $\lambda_{20}$. It adds $\kappa(2+P)w/n$ to $\lambda_{10}$. It adds $\kappa(P-(2+P)/n)w/(n-1)$ to $\lambda_{11}$. The difference is $2\kappa w/(n-1)=sw$. A one-leaf of mass $\mu$ adds $0$ to $\lambda_{00}$ and $\lambda_{20}$, and $\kappa\mu w/n$ to both $\lambda_{10}$ and $\lambda_{11}$. Lemma 4 gives $\lambda_{10}=1$. ∎

**Lemma 6 (sum rule).** For $n\ge4$, $(n-1)\lambda_{21}+(n-3)\lambda_{22}=2(n-2)A$. For $n=3$, $\lambda_{21}=A$. Moreover $\lambda_{21}=\lambda_{22}$ iff $\mathbb E_{\rm rej}[e_4(y)]=0$, summed over reject leaves without a factor $|1\rangle$.

*Proof.* Pass and reject values add up to 1 in each sector, and $(n-1)+(n-3)=2(n-2)$. So it is enough to check reject leaves. For $\sum z_i=0$, let $p_m=\sum z_i^m$. From (2):
$$\lambda_{20}=\frac{p_2^2}{2n(n-1)},\quad \lambda_{21}=\frac{np_4-p_2^2}{n(n-1)(n-2)},\quad \lambda_{22}=\frac{(n^2-3n+3)p_2^2-n(n-1)p_4}{n(n-1)(n-2)(n-3)} .$$
The sum rule is an identity in $p_2,p_4$. Also $\lambda_{21}-\lambda_{20}=(p_4-\tfrac12p_2^2)/((n-1)(n-2))$, and $p_4-\tfrac12p_2^2=-4e_4$ when $p_1=0$. A reject leaf with exactly two factors $|1\rangle$ adds the same amount to $\lambda_{20},\lambda_{21},\lambda_{22}$. A reject leaf with more factors $|1\rangle$ adds nothing for $k=2$. For $n=3$, $e_4=0$. ∎

For $n=4$, $e_4(y)=0$ holds as soon as every reject leaf has a zero entry.

## 5. Mixing with the Z test: Theorems C and A

The **Z test** measures every party in the Z basis and passes iff exactly one gives $|1\rangle$. It has $\lambda_{10}=\lambda_{11}=1$ and all other values 0.

Use the Z test with probability $q$ and a balanced protocol with probability $1-q$. Let $(1-q)A=\beta$, which is possible iff $A\ge\beta$. Then

- $\lambda_{00}=\lambda_{20}=\beta$;
- $\lambda_{11}=q+(1-q)(1-sA)=1-s\beta=\beta$;
- $\lambda_{21}=\lambda_{22}=\beta$, by the sum rule and condition 2 (for $n=3$, by Lemma 6);
- $\lambda_{kj}=(1-q)\lambda_{kj}^{\rm bal}\le(1-q)A=\beta$ for $k\ge3$.

So $\lambda_2(\Omega)=\beta$. This proves Theorem C.

**Two protocols.** Shared randomness can mix two balanced protocols with weights $t,1-t$. All sector values are affine in $t$. If $\lambda_{22}-\lambda_{21}$ has opposite strict signs at the two ends, there is an exact $t^*$ where it is zero. If $A>\beta$ and $A>\lambda_{kj}$ ($k\ge3$) at both ends of an interval that contains $t^*$, they hold at $t^*$.

**Proof of Theorem A.** `verify_all.py` contains explicit balanced protocols: one for $n=3$, one for $n=4$, and two for each $n=5,\dots,12$.

The $n=3$ protocol is short. Burn party 1 until parties 1 and 2 have total mass 1. Launch party 0 with $x=\tfrac12$. Then finish parties 1, 2, 0 in this order with L moves. If $S=0$, all parties are finished and the run rejects.

For $n=4$ the script checks exactly that every reject leaf has at most three nonzero $y_i$. So $e_4=0$ and $\lambda_{21}=\lambda_{22}$. For $n\ge5$ it encloses $t^*$ in an interval of width $2\cdot10^{-6}$. The certified values are:

| $n$ | $\nu_{\rm LOCC}=\nu_*$ | weight $t^*$ | $A-\beta\ge$ | $A-\lambda_{k\ge3}\ge$ |
| --- | --- | --- | --- | --- |
| 3 | 0.633974596 | 1 | 5.3e-2 | 2.0e-1 |
| 4 | 0.620204103 | 1 | 7.8e-3 | 2.4e-2 |
| 5 | 0.612574113 | 0.7291 | 2.5e-4 | 1.2e-1 |
| 6 | 0.607719044 | 0.9909 | 1.5e-2 | 2.9e-2 |
| 7 | 0.604356076 | 0.9276 | 3.1e-3 | 1.9e-2 |
| 8 | 0.601888306 | 0.5279 | 5.2e-3 | 2.0e-2 |
| 9 | 0.600000000 | 0.9530 | 1.8e-3 | 1.9e-2 |
| 10 | 0.598508376 | 0.0022 | 1.2e-3 | 1.4e-2 |
| 11 | 0.597300252 | 0.4294 | 1.1e-3 | 9.4e-3 |
| 12 | 0.596301784 | 0.2814 | 1.1e-3 | 1.5e-2 |

All numerical errors are below $10^{-10}$ (Section 7). With the upper bound of Section 2 this proves Theorem A. ∎

## 6. Theorem B: all $n\ge3$

**Reduction.** Let $G=0.555$ and $\rho=(1-G)/G$. Suppose a balanced protocol has
$$sA\ge G\quad\text{and}\quad \lambda_{kj}\le\rho\,sA\ \text{ for }(k,j)=(0,0)\text{ and all }k\ge2 .\tag{3}$$
Use it with probability $1-q=G/(sA)\le1$, and the Z test otherwise. Then $\lambda_{11}=1-(1-q)sA=1-G$, and all other values are at most $(1-q)\rho sA=1-G$. So the gap is at least $G$. It remains to give a protocol with (3) for each $n$.

**The family.** The protocols use fresh parties of three types: many equal *pieces*, and at most two *chunks*. A chunk mass is taken from a fixed grid $C$. Masses are measured in units of the current rest mass $k=1+P/2$. The levels are $\theta_i=\delta_3g^{-i}$, $g=1.015$. The state is (level $i$, number $m$ of pieces of mass $\theta_i$, chunks $x,y\in C$). The moves at $S=0$ are:

- burn a piece or a chunk;
- fan a piece out into a chunk (move V with lower value 0);
- split a chunk between two grid values;
- launch a chunk $X$ fully ($x=1$ in move S), after burning the surplus, so that (1) holds.

After a launch the pieces are finished one by one, and the other chunk last. With no leader $X=0$ holds in Lemma 2, and a party of mass $c$ has two outcomes: $y=c/S$ with probability $S^2/(S^2+c)$, and $y=-S$. The second outcome is a *failure*, and gives $S=0$.

After a failure the new rest mass is $k'=k+S^2/2$, where $k$ and $S$ are the values just before the failure. Choose the least $q$ with $k'\le g^q$. Burn the fraction $1-k'/g^q$ of each mass. In the new units every piece then has mass $\theta_{i+q}$, exactly one of the levels. The remaining chunk falls between two grid values; one split move brings it to the grid. Since $k'>1$ we have $q\ge1$. So the recursion moves strictly down the levels and ends. At the last level everything is burned.

**Recursion.** A balanced sub-protocol is described by the numbers $\sum w[s^at^bu^c]\prod(1+(s+t)y+uy^2)$ over flight leaves, and the same with the burned mass over one-leaves, for degree $k\le4$. The finished parties before a failure multiply these generating functions. Block signs are independent, so only products of even parts survive. A change of units by $k'$ multiplies a coefficient by $k'^{(a+b)/2+c}$, with one more power for one-leaves. The table therefore gives $A$ and all $\lambda_{kj}$, $k\le4$, as finite sums. The policy maximizes $A$ greedily. Its optimality is not needed: every policy is a legal protocol.

**Sectors $k\ge5$.** Before the first launch all effects are diagonal. At the first launch the state is $w\bigotimes_i\mathrm{diag}(1,\kappa\hat d_i)$. The pass effect of the later protocol is at most this effect. Pass outcomes before the first launch have exactly one excitation. The symmetrized diagonal effect is a scalar on the whole weight-$k$ space. So for all $j$
$$\lambda_{kj}\le\kappa^k\,\frac{k!}{n(n-1)\cdots(n-k+1)}\ \mathbb E[e_k(\hat d)] .\tag{4}$$
For $5\le k\le12$ the table computes $\mathbb E[e_k(\hat d)]$.

For $k\ge13$ (so $n\ge13$) we bound (4) pointwise. The launched chunk has mass $X\le1.4$, and the other $n-1$ masses add up to 1. Maclaurin's inequality gives $e_j\le\binom{n-1}j(n-1)^{-j}$ for them. With $r=\kappa/(n-1)=\sqrt{n/(2(n-1))}$ and $\kappa/n<1/\sqrt2$ we get
$$\lambda_{kj}\le r^{k-1}\Bigl(\frac{1.4\,k}{\sqrt2}+r\Bigr).$$
For $n\ge13$, $r\le0.7360$. The bound decreases in $k\ge13$ and in $n$. So its value at $k=13$ covers all $k\ge13$.

**Range $3\le n\le N_0=118$.** Take the lowest $i$ with $\theta_i\le\delta_n$. Burn each party from $\delta_n$ to $\theta_i$, and start in the state $(i,m=n)$ without chunks. The program checks (3). The smallest margin is $3.1\cdot10^{-3}$.

**Range $n>N_0$.** Let $\theta^*=\theta_{i^*}\approx0.012$ be the fixed level with $\delta_n<\theta^*$ for all $n>N_0$. First fan every party out: $\delta_n\to\theta^*$ with probability $\delta_n/\theta^*$, else $\to0$. The number $m$ of pieces is binomial with mean $\mu_n=s_n/\theta^*\in[\sqrt2/\theta^*,s_{N_0+1}/\theta^*]$. Then use the table at level $i^*$ with $m$ pieces. If $m$ is above the table size $m_{\max}$, burn the extra pieces; this changes only sectors with $k=1$.

Let $A(m)$ be the pass value. Let $\Lambda(m)$ be an upper bound of the sector value under (2) or (4) for given $m$, valid for all $n>N_0$. To get it, the program encloses $\kappa^kc_i(n)$ over 60 subintervals of $1/n\in[0,1/(N_0+1)]$. It is enough to show $\mathbb E\,\varphi(m)\ge0$ for $\varphi=\rho\sqrt2A-\Lambda$, because $s_n\ge\sqrt2$.

Let $\psi\le\varphi$ be concave. A binomial variable is smaller in convex order than the Poisson variable $N$ of the same mean. So $\mathbb E\,\varphi(m)\ge\mathbb E\,\psi(m)\ge\mathbb E\,\psi(N)$. The derivative of $\mathbb E\,\psi(N)$ in the mean is $\mathbb E[\psi(N+1)-\psi(N)]$. This is at most the largest slope of $\psi$ in absolute value. So one Poisson sum at each end of the short mean interval, minus a Lipschitz term, bounds all $n>N_0$. The program builds explicit $\psi$ and checks all inequalities (3). The smallest margin is $5.2\cdot10^{-4}$. ∎

## 7. What the program checks, and its error bounds

`verify_all.py` needs Python 3.9+ and numpy. It is single-threaded and deterministic. All protocols are inside the file.

**Exact algebra.** Lemmas 2, 3 and 6 and the $k=2$ polynomials are evaluated in rational arithmetic at random points. This guards against typing errors; the proofs are above. The sector projectors of Section 4 are checked exactly as orthogonal idempotents for $n=3,\dots,8$.

**Theorem A.**

- Each protocol is a list of moves with float parameters. Floats are exact rationals.
- The burn before a launch is not read from the list. It is computed from (1), so (1) holds exactly. The script checks that the burn is legal. A launch without such a burn is accepted only if (1) holds in rational arithmetic.
- The replay uses integer intervals with 256 binary digits and outward rounding. It checks every move of Section 3.
- "$S=0$" is never decided by a tolerance. Without a leader, $XS=0$ holds exactly. The script shows that the interval of $X$ excludes 0. Then $S=0$ exactly.
- Leaf values $y_i$ and $w$ are converted to doubles with relative error below $2^{-50}$. The moments (2) are sums of monomials. Each monomial meets fewer than $10^4$ relative errors of size $2^{-52}$: at most 100 from the input data, 200 from products, and 5000 from sums. So the error is at most $10^4\cdot2^{-52}$ times the same sum with absolute values. The script computes that second sum. The final combination uses exact fractions.

**Theorem B.**

- The table uses doubles. Beside each coefficient it carries the same coefficient with $|y|$ in place of $y$.
- The relative error of a monomial is below $\eta=10^{-5}$. The reason is as follows. One level causes fewer than $10^4$ roundings, and there are 304 levels. The only cancellation is in the partial piece $p_0=1-C_y-f\theta_i$. The program checks $p_0\ge4\cdot10^{-5}\theta_i$. So its relative error is below $2\cdot10^{-9}$, and it enters a monomial at most 9 times per launch. A path has at most 304 launches.
- The allowance is $\eta$ times the absolute sum. For $n\le118$ it is at most $4.9\cdot10^{-5}$ in any $\lambda_{kj}$. For $n>118$ the same rule is applied to each table entry. The stated margins already contain it.
- For all $3\le n\le118$ the table reproduces $\lambda_{10}=1$, Lemma 5 and Lemma 6 to $10^{-9}$. It also reproduces the symmetries between its moments.

**Independent check.** For $n=3,4$ the script builds the full $2^n\times2^n$ operators from the leaves. It confirms that all effects add up to 1, that $W_n$ always passes, and that the second eigenvalue is $\beta$.

**Negative controls.** The script must reject all of these: one protocol instead of two; exchanged protocols; a truncated tree; a missing balancing burn; a slope that is wrong by $10^{-6}$; an illegal split; block signs that are ignored; a changed projector entry; no Z test; Theorem B with 0.56 and with 0.58.

## 8. What stays open

- Equality for $n\ge13$ is not proved and not disproved.
- The limit of $\nu_{\rm LOCC}(n)$ is only known to lie in $[0.555,\,2-\sqrt2]$ (as liminf and limsup).
- By Theorem C, a proof for all $n$ needs a balanced family with $A\ge\beta$, $\mathbb E_{\rm rej}[e_4]=0$ and $\lambda_{kj}\le A$ for $k\ge3$. The protocols here come from a numerical search. They show no formula in $n$.
- No obstruction was found. The value 0.555 comes from one simple policy, and is not claimed to be optimal.
