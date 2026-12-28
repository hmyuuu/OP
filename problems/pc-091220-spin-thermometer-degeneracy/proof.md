# PC-91220: the star maximizes the degeneracy of the first excited level

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Answer.** The conjecture is true for every $N\ge2$. The maximizers are also determined completely.

## 0. Results

Setting: $H=\sum_i h_iZ_i+\sum_{i<j}J_{ij}Z_iZ_j$ on $N\ge2$ spins, with real coefficients and a unique ground configuration. $E_1$ is the next distinct energy, $\Delta=E_1-E_0$, and $g_1=\#\{s:E(s)=E_1\}$.

**Theorem 1.** $g_1\le 2^{N-1}+N-1$.

**Theorem 2.** Equality holds if and only if $H$ is the star up to symmetry. In detail, add a ghost spin $Z_0\equiv1$ and write $H=\sum_{0\le i<j\le N}J_{ij}Z_iZ_j$ with $J_{0i}=h_i$. Equality holds exactly when there are signs $\sigma_0=1,\ \sigma_i=\pm1$ and two points $a\ne b$ in $\{0,\dots,N\}$ with
$$H=\frac{\Delta}{4}\Big[(N-3)\,\sigma_a\sigma_bZ_aZ_b+\sum_{l\ne a,b}(\sigma_aZ_a+\sigma_bZ_b)\,\sigma_lZ_l\Big].\tag{0}$$

For $\{a,b\}=\{0,1\}$ and $\sigma\equiv1$ this is $H_\star$ with $b=\Delta/4$. For $a,b\ne0$ the ghost is a leaf. An example is $(Z_1+Z_2)(1+\sum_{i\ge3}Z_i)+(N-3)Z_1Z_2$. Its fields act on two spins only.

**Plan.** Excitations become cuts of $n=N+1$ points with signed weights. Section 2 gives a forbidden triple of cuts. Section 3 counts the remaining triples. Section 4 uses Fourier analysis on $\mathbb F_2^{N}$ to find a pair structure in every large family. Section 5 removes all exceptions.

## 1. Cuts

Let $V=\{0,1,\dots,N\}$ and $n=|V|=N+1\ge3$. A *cut* is an unordered partition $\{S,V\setminus S\}$. There are $2^{n-1}$ cuts, including the trivial cut $\{\emptyset,V\}$. Symmetric difference $X+Y$ makes them a group isomorphic to $\mathbb F_2^{\,n-1}$. The trivial cut is $0$. An $s$-point cut has a side of size $s$; so it is also an $(n-s)$-point cut.

Let $\sigma$ be the ground configuration, $\sigma_0=1$. A configuration $s$ (with $s_0=1$) corresponds to the cut that separates $\{i:s_i=\sigma_i\}$ from $\{i:s_i\neq\sigma_i\}$. This is a bijection, and $\sigma\mapsto0$.

**Lemma 1.** Put $c_{ij}=-2J_{ij}\sigma_i\sigma_j/\Delta$. For the cut $X$ of $s$,
$$D(X):=\frac{E(s)-E_0}{\Delta}=\sum_{\{i,j\}\text{ separated by }X}c_{ij}.$$

*Proof.* The term $J_{ij}s_is_j$ equals $J_{ij}\sigma_i\sigma_j$ if $X$ does not separate $i,j$. It equals $-J_{ij}\sigma_i\sigma_j$ otherwise. $\square$

So $D(0)=0$ and $D(X)\ge1$ for all $X\ne0$. Let $\mathcal F=\{X:D(X)=1\}$. Then $|\mathcal F|=g_1$ and $0\notin\mathcal F$. Put
$$g(n)=2^{n-2}+n-2=2^{N-1}+N-1 .$$
Theorem 1 says $|\mathcal F|\le g(n)$.

For disjoint $A,B\subset V$ write $c(A,B)=\sum_{i\in A,j\in B}c_{ij}$, and $c(A)=c(A,V\setminus A)=D(\{A,V\setminus A\})$.

## 2. The forbidden triple

Two cuts $\{S,S^c\}$ and $\{R,R^c\}$ *cross* if the four cells $S\cap R,\ S\cap R^c,\ S^c\cap R,\ S^c\cap R^c$ are all nonempty.

**Lemma 2.** If $X,Y\in\mathcal F$ cross, then $X+Y\notin\mathcal F$.

*Proof.* Let $A,B,C,E$ be the cells. The cuts $X,Y,X+Y$ are the three ways to pair the cells. A pair of points in two different cells is separated by exactly two of these three cuts. It is also separated by exactly two of the four cuts $\{A,A^c\},\dots,\{E,E^c\}$. A pair inside one cell is separated by none. Hence
$$D(X)+D(Y)+D(X+Y)=c(A)+c(B)+c(C)+c(E)\ge4,$$
because the four cells are nonempty proper subsets. So the three values cannot all be $1$. $\square$

**Lemma 2′.** Let $n\ge5$. View the 2-point cuts $\{\{i,j\},\{i,j\}^c\}$ in $\mathcal F$ as edges $ij$ of a graph on $V$. This graph has no triangle.

*Proof.* The cuts of $ij$ and $ik$ have cells $\{i\},\{j\},\{k\},V\setminus\{i,j,k\}$. They cross, and their sum is the cut of $jk$. For $n\ge5$ distinct edges give distinct cuts. $\square$

By Mantel's theorem, a triangle-free graph on $m$ vertices has at most $\lfloor m^2/4\rfloor$ edges.

## 3. Counting the allowed triples

For $X\in\mathcal F$ let $E_X$ be the number of unordered pairs $\{Y,X+Y\}\subset\mathcal F$. Neither $Y$ nor $X+Y$ is $0$ or $X$.

**Lemma 3.** Let $X=\{S,S^c\}\in\mathcal F$, $|S|=s$. Then $E_X\le e(s)+e(n-s)$, where $e(1)=0$ and $e(m)=2^{m-2}$ for $m\ge2$.

*Proof.* By Lemma 2, $Y$ does not cross $X$. So one cell is empty. Then $Y$ has a side $A$ with $\emptyset\ne A\subsetneq S$ or $\emptyset\neq A\subsetneq S^c$. In the first case $Y$ is the cut of $A$ and $X+Y$ is the cut of $B=S\setminus A$. Take this case. We have
$$c(A,B)+c(A,S^c)=1,\qquad c(A,B)+c(B,S^c)=1,\qquad c(A,S^c)+c(B,S^c)=D(X)=1 .$$
So $\ell(A):=\sum_{j\in A}c(\{j\},S^c)=\tfrac12$. The function $\ell$ is additive on subsets of $S$ and $\ell(S)=1$. So some $j\in S$ has $\ell(\{j\})\ne0$. The involution $A\mapsto A+\{j\}$ on subsets of $S$ never maps a solution of $\ell=\frac12$ to a solution. So at most $2^{s-1}$ subsets $A$ are solutions, which gives at most $2^{s-2}$ unordered pairs $\{A,S\setminus A\}$. For $s=1$ no proper nonempty $A$ exists. The case of $S^c$ is the same. $\square$

Write $w_s=e(s)+e(n-s)$ for $1\le s\le n/2$. So $w_1=2^{n-3}$, and $w_s=2^{s-2}+2^{n-s-2}$ for $s\ge2$. These numbers decrease with $s$.

For $\mathcal G\subseteq\mathcal F$, Lemmas 2 and 3 hold with $\mathcal G$ in place of $\mathcal F$, because $E_X$ can only decrease. Put $\Sigma=\sum_{X\in\mathcal G}E_X$. The number of ordered pairs $(X,Y)\in\mathcal G^2$ with $X+Y\in\mathcal G$ is $2\Sigma$.

Two bounds for $\Sigma$ follow.

* **(S1)** Fill $|\mathcal G|$ places greedily with the weights $w_1\ge w_2\ge\cdots$. The capacity of level $s$ is the number of $s$-point cuts: $\binom ns$, or $\frac12\binom ns$ if $2s=n$. By Lemma 2′, one may replace the capacity of level 2 by $\lfloor n^2/4\rfloor$ for $n\ge5$.
* **(S2)** Sum over all nontrivial cuts: $\Sigma\le\sum_{s=2}^{n-1}\binom ns2^{s-2}<3^n/4$.

## 4. A large family has a dominant character

Let $G=2^{n-1}$ be the number of cuts. The characters of the cut group are $\chi_T(\{S,S^c\})=(-1)^{|S\cap T|}$ for $T\subseteq V$ with $|T|$ even. A cut is *$T$-odd* if $|S\cap T|$ is odd, and *$T$-even* otherwise. For $T\neq\emptyset$ exactly $2^{n-2}$ cuts are $T$-odd.

For $\mathcal G\subseteq\mathcal F$ let $\mathcal G_1$ and $\mathcal G_0$ be its $T$-odd and $T$-even parts. Put $\alpha=|\mathcal G|/G$ and $\tau=2\Sigma/G^2$.

**Lemma 4.** If $0<\alpha<1$ and $\alpha^3>\tau$, then some nonempty even $T$ satisfies
$$\frac{|\mathcal G_1|-|\mathcal G_0|}{G}\ \ge\ q:=\frac{\alpha^3-\tau}{\alpha(1-\alpha)},\qquad\text{so}\qquad |\mathcal G_0|\le\frac{(\alpha-q)G}{2}.$$

*Proof.* Let $\hat f(T)=G^{-1}\sum_{X\in\mathcal G}\chi_T(X)$. Then $\hat f(\emptyset)=\alpha$. Parseval gives $\sum_T\hat f(T)^2=\alpha$. Orthogonality gives
$$\sum_T\hat f(T)^3=G^{-2}\,\#\{(X,Y)\in\mathcal G^2:X+Y\in\mathcal G\}=\tau.$$
Let $M=\max_{T\ne\emptyset}(-\hat f(T))$. Since $\sum_{T\neq\emptyset}\hat f(T)^3=\tau-\alpha^3<0$, we have $M>0$. Also $\hat f(T)^3\ge-M\hat f(T)^2$ for $T\ne\emptyset$. So $\tau-\alpha^3\ge-M(\alpha-\alpha^2)$, that is $M\ge q$. For the maximizing $T$, $-\hat f(T)=(|\mathcal G_1|-|\mathcal G_0|)/G$. Combine with $|\mathcal G_1|+|\mathcal G_0|=\alpha G$. $\square$

**Lemma 5 (loss).** Let $T\neq\emptyset$ be even, and let $Z=\{S,S^c\}\in\mathcal G_0$ with $|S|=s$, $2\le s\le n-2$. Then
$$|\mathcal G_1|\le2^{n-2}-\lambda,\qquad \lambda=2^{n-3}-[S\cap T\ne\emptyset]\,2^{s-2}-[S^c\cap T\neq\emptyset]\,2^{n-s-2}.$$

*Proof.* $Z$ is $T$-even. So $X\mapsto X+Z$ splits the $2^{n-2}$ $T$-odd cuts into $2^{n-3}$ pairs. If $X$ crosses $Z$, then $X$ and $X+Z$ are not both in $\mathcal G$ by Lemma 2. If $X$ does not cross $Z$, the pair consists of the cuts of $A$ and $S\setminus A$ with $A\subset S$, or the same with $S^c$. Here $|A\cap T|$ is odd. The number of such $A\subset S$ is $2^{s-1}$ if $S\cap T\ne\emptyset$, and $0$ otherwise. That gives at most $2^{s-2}$ pairs, and at most $2^{n-s-2}$ pairs for $S^c$. So at least $\lambda$ pairs contain a cut outside $\mathcal G$. $\square$

Convexity of $2^{s-2}+2^{n-s-2}$ gives
$$\lambda\ge2^{n-4}-1\ \ (2\le s\le n-2),\qquad \lambda\ge3\cdot2^{n-5}-2\ \ (3\le s\le n-3,\ n\ge6).\tag{1}$$

## 5. Proof of Theorem 1

**Small sizes.** $n=3$: there are only $3=g(3)$ nontrivial cuts. $n=4$: there are four 1-point cuts and three 2-point cuts. The three 2-point cuts form a forbidden triple. So $|\mathcal F|\le6=g(4)$. $n=5$: there are five 1-point cuts, and at most $\lfloor25/4\rfloor=6$ 2-point cuts by Lemma 2′. So $|\mathcal F|\le11=g(5)$.

**Case $n\ge6$.** Suppose $|\mathcal F|>g(n)$. Choose $\mathcal G\subseteq\mathcal F$ with $|\mathcal G|=g(n)+1=2^{n-2}+n-1$. Suppose Lemma 4 applies, and take its $T$.

*Step 1: what an even cut costs.* If $\mathcal G_0$ contains a cut $Z$ with $2\le s\le n-2$, Lemma 5 gives $|\mathcal G_0|=|\mathcal G|-|\mathcal G_1|\ge\lambda+n-1$. Hence:

* $|\mathcal G_0|\ge2^{n-4}+n-2$ in every such case;
* $|\mathcal G_0|\ge3\cdot2^{n-5}+n-3$ if some $Z\in\mathcal G_0$ has $3\le s\le n-3$.

*Step 2: for $n\ge7$ the second case always holds once $\mathcal G_0$ contains a cut that is not 1-point.* Suppose instead that $\mathcal G_0$ contains only 1-point and 2-point cuts, with at least one 2-point cut. Let $t=|T|\ge2$. A $T$-even 1-point cut is a point outside $T$. A $T$-even 2-point cut is an edge inside $T$ or an edge inside $V\setminus T$. By Lemma 2′ and Mantel,
$$|\mathcal G_0|\le(n-t)+\frac{t^2}4+\frac{(n-t)^2}4\le\max\Big\{n-1+\frac{(n-2)^2}4,\ \frac{n^2}4\Big\}.\tag{2}$$
The last step uses convexity in $t\in[2,n]$; the value at $t=2$ is $n-1+\frac{(n-2)^2}{4}$. For $n=7$ the right side is $12.25<13=2^{3}+5$. From $n$ to $n+1$ the quantity $2^{n-4}+n-2$ grows by $2^{n-4}+1$. The two terms on the right grow by $\frac{2n+1}4$ and $\frac{2n+1}{4}$. So (2) is below $2^{n-4}+n-2$ for all $n\ge7$. This contradicts Step 1.

So if $\mathcal G_0$ contains a cut that is not 1-point, then
$$|\mathcal G_0|\ge R_n,\qquad R_6=8,\qquad R_n=3\cdot2^{n-5}+n-3\ \ (n\ge7).\tag{3}$$

*Step 3: $|\mathcal G_0|<R_n$.* For $6\le n\le10$ use (S1) with the full capacities $\binom ns$, and Lemma 4. The arithmetic is exact in `verify_all.py`; decimals are rounded in the safe direction.

| $n$ | $\lvert\mathcal G\rvert$ | $\Sigma\le$ | $q\ge$ | $\lvert\mathcal G_0\rvert\le$ | $R_n$ |
|---|---|---|---|---|---|
| 6 | 21 | 123 | 0.1879 | 7.494 | 8 |
| 7 | 38 | 361 | 0.1370 | 14.616 | 16 |
| 8 | 71 | 1082 | 0.1562 | 25.503 | 29 |
| 9 | 136 | 3360 | 0.1903 | 43.640 | 54 |
| 10 | 265 | 10085 | 0.2471 | 69.231 | 103 |

(For example $n=6$: $\Sigma\le6\cdot8+15\cdot5=123$, $\alpha=\frac{21}{32}$, $\tau=\frac{246}{1024}$.) In every row $q>0$, so $\alpha^3>\tau$.

For $n\ge11$ use (S2): $\tau\le2(3/4)^n$. Put $\varepsilon=\alpha-\frac12=(n-1)/2^{n-1}$. Then $\alpha^3>\frac18>\tau$. Further
$$\frac{\alpha^2}{1-\alpha}\ge2\Big(\frac14+\varepsilon\Big)=\frac12+2\varepsilon,\qquad \alpha(1-\alpha)=\frac14-\varepsilon^2,$$
$$\frac{|\mathcal G_0|}G\le\frac{\alpha-q}2\le\frac12\Big(-\varepsilon+\frac{\tau}{\frac14-\varepsilon^2}\Big)<\frac12\cdot\frac38=\frac3{16}.$$
The last inequality holds because $\tau/(\frac14-\varepsilon^2)\le0.3381$ at $n=11$, and the bound decreases with $n$. Finally $\frac3{16}G=3\cdot2^{n-5}<R_n$.

*Step 4: conclusion.* By (3) and Step 3, $\mathcal G_0$ contains only 1-point cuts. They are points outside $T$, so $|\mathcal G_0|\le n-|T|\le n-2$. Also $|\mathcal G_1|\le2^{n-2}$. So $|\mathcal G|\le2^{n-2}+n-2$. This contradicts $|\mathcal G|=2^{n-2}+n-1$. $\blacksquare$

## 6. Proof of Theorem 2

For $a\ne b$ let $\mathcal S_{ab}$ be the *star family*: all $2^{n-2}$ cuts that separate $a$ from $b$, and the 1-point cuts of the $n-2$ other points. So $|\mathcal S_{ab}|=g(n)$.

**Proposition 6.** If $|\mathcal F|=g(n)$, then $\mathcal F=\mathcal S_{ab}$ for some $a\neq b$.

*$n=3$.* $\mathcal F$ is the set of all three nontrivial cuts, and this is $\mathcal S_{ab}$ for every $a\ne b$.

*$n=4$.* $\mathcal F$ has all four 1-point cuts and two of the three 2-point cuts. Let $ad|bc$ be the missing one. The two others separate $a$ from $d$. So $\mathcal F=\mathcal S_{ad}$.

*$n=5$.* $\mathcal F$ has all five 1-point cuts and six 2-point cuts. By the equality case of Mantel's theorem the six edges form $K_{2,3}$. Let $\{a,b\}$ be the part of size 2. The six edges, $\{a\}$ and $\{b\}$ are the 8 cuts that separate $a$ from $b$. So $\mathcal F=\mathcal S_{ab}$.

*$n=6$.* Here $|\mathcal F|=20$. Let $\mathcal F$ have $s\le6$ 1-point, $p\le9$ 2-point and $t\le10$ 3-point cuts (*splits* $3|3$). So $t\ge5$. Two distinct splits have cells of sizes $2,1,1,2$. They cross, and their sum is the 2-point cut $\{c,d\}$ of the two singleton cells. Conversely fix a pair $\{c,d\}$. The six splits that separate $c$ from $d$ form three disjoint couples with sum $\{c,d\}$. So:

> (∗) If the cut of $\{c,d\}$ is in $\mathcal F$, each of the three couples of $\{c,d\}$ contains a split outside $\mathcal F$.

* $t\ge8$: at most two splits are missing, so (∗) gives $p=0$. But $p\ge20-6-10=4$. Contradiction.
* $t=7$: three splits are missing. By (∗) every edge of $\mathcal F$ is separated by all three. Two distinct splits with cells $A,B,C,E$ of sizes $2,1,1,2$ both separate only $2\cdot2+1=5$ pairs. So $p\le5$. But $p\ge20-6-7=7$. Contradiction.
* $t\in\{5,6\}$: then $p\ge8$. The graph is triangle-free. It is bipartite: otherwise it contains a 5-cycle, which has no chord, and the sixth vertex has at most 2 neighbours on it, so $p\le7$. So it is $K_{3,3}$, $K_{3,3}$ minus an edge, or $K_{2,4}$.
  * *$K_{3,3}$ or $K_{3,3}$ minus an edge*, parts $P,Q$. The splits are $P|Q$ and the nine $X_{xy}$ with one side $P-x+y$ ($x\in P$, $y\in Q$). First, $X_{xy}+P|Q=\{x,y\}$. Second, if $x\ne x'$ and $y\ne y'$, then $X_{xy}+X_{x'y'}$ is the cut of $\{x,x',y,y'\}$, which is the cut of $\{x'',y''\}$, the third elements.
    For $K_{3,3}$: $P|Q$ excludes every $X_{xy}$. Without $P|Q$, any two chosen cells $(x,y)$ of the $3\times3$ grid share a row or a column, so at most 3 are chosen. So $t\le3$, a contradiction.
    For $K_{3,3}$ minus the edge $x_1y_1$: then $p=8$, so $t\ge6$. If $P|Q\in\mathcal F$, only $X_{x_1y_1}$ can be added, so $t\le2$. Otherwise two cells in different rows and columns can both be chosen only if the third cell is $(1,1)$, that is, both lie in the block $\{2,3\}^2$. If $(1,1)$ is chosen, no cell of the block is chosen. The cells $(1,2),(1,3)$ exclude the cells $(2,1),(3,1)$, so $t\le3$. If $(1,1)$ is not chosen, let $k$ be the number of chosen cells among $(1,2),(1,3),(2,1),(3,1)$. The case $k=0$ gives $t\le4$. Each of these four cells excludes two cells of the block: $(1,2)$ excludes $(2,3),(3,3)$, and the others are analogous. Cells from row 1 and column 1 exclude each other, so $k\le2$. So $t\le4$. Contradiction.
  * *$K_{2,4}$* with parts $\{a,b\}$ and $L$, $|L|=4$. Then $p=8$, so $t=6$ and $s=6$. Suppose $\mathcal F$ contains a split $X$ with side $\{a,b,l\}$. For $l'\in L\setminus l$, the split with side $\{a,l,l'\}$ has sum $\{b,l'\}\in\mathcal F$ with $X$, so it is not in $\mathcal F$. The same holds with $a,b$ exchanged. These are all six splits that separate $a$ from $b$. The other splits are the four of type $\{a,b,l\}$. So $t\le4$, a contradiction. Hence $\mathcal F$ contains exactly the six splits that separate $a$ from $b$. So $\mathcal F=\mathcal S_{ab}$.

*$n\ge7$.* Use Section 5 with $\mathcal G=\mathcal F$ and $|\mathcal G|=2^{n-2}+n-2$. All lower bounds in Step 1 drop by 1.

Step 2 again. Suppose $\mathcal G_0$ contains only 1- and 2-point cuts, with at least one 2-point cut $\{S,S^c\}$, $|S|=2$.
If $|T|=2$, then $S=T$ or $S\cap T=\emptyset$. Lemma 5 gives $\lambda\ge2^{n-4}$. So $|\mathcal G_0|\ge2^{n-4}+n-2$, which contradicts (2) as before.
If $|T|\ge4$, then $|\mathcal G_0|\ge2^{n-4}+n-3$. For $n=7$ this is $12$, but the upper bound $(n-t)+\lfloor t^2/4\rfloor+\lfloor(n-t)^2/4\rfloor$ is $9$ for $t=4$ and $10$ for $t=6$. For $n=8$ it is $21$, and the right side of (2) is $16$. For $n>8$ the growth argument of Step 2 applies. Contradiction.
So a cut in $\mathcal G_0$ that is not 1-point forces $|\mathcal G_0|\ge R'_n:=3\cdot2^{n-5}+n-4$.

Step 3 again. For $7\le n\le10$ use (S1) with capacity $\lfloor n^2/4\rfloor$ at level 2:

| $n$ | $\lvert\mathcal G\rvert$ | $\Sigma\le$ | $q\ge$ | $\lvert\mathcal G_0\rvert\le$ | $R'_n$ |
|---|---|---|---|---|---|
| 7 | 37 | 328 | 0.1355 | 14.162 | 15 |
| 8 | 70 | 988 | 0.1733 | 23.908 | 28 |
| 9 | 135 | 3012 | 0.2195 | 39.394 | 53 |
| 10 | 264 | 9165 | 0.2689 | 63.156 | 102 |

For $n\ge11$ the estimate of Section 5 holds with $\varepsilon=(n-2)/2^{n-1}$. It gives $|\mathcal G_0|<3\cdot2^{n-5}<R'_n$.

So $\mathcal G_0$ consists of 1-point cuts outside $T$, and $2^{n-2}+n-2=|\mathcal G_1|+|\mathcal G_0|\le2^{n-2}+n-|T|$. This forces $|T|=2$, all $T$-odd cuts in $\mathcal F$, and all points outside $T$ in $\mathcal F$. With $T=\{a,b\}$, $\mathcal F=\mathcal S_{ab}$. $\square$

**The couplings.** Let $D=1$ on $\mathcal S_{ab}$ and $L=V\setminus\{a,b\}$. For $U\subseteq L$ write $D_U$ for $D$ on the cut of $\{a\}\cup U$. All $D_U=1$.

* For distinct $l,l'\in L$: $0=D_{\{l,l'\}}-D_{\{l\}}-D_{\{l'\}}+D_\emptyset=-2c_{ll'}$. So $c_{ll'}=0$.
* Then $0=D_{\{l\}}-D_\emptyset=c_{lb}-c_{la}$, and the 1-point cut of $l$ gives $c_{la}+c_{lb}=1$. So $c_{la}=c_{lb}=\frac12$.
* $1=D_\emptyset=c_{ab}+\frac{n-2}2$. So $c_{ab}=\frac{4-n}2=\frac{3-N}2$.

Lemma 1 gives $J_{ij}=-\frac\Delta2\sigma_i\sigma_jc_{ij}$. So $J_{la}=-\frac\Delta4\sigma_l\sigma_a$, $J_{lb}=-\frac\Delta4\sigma_l\sigma_b$, $J_{ab}=\frac\Delta4(N-3)\sigma_a\sigma_b$. Now reverse all signs $\sigma_i$ on that one of the sets $\{a,b\}$, $L$ which does not contain $0$. This gives (0).

**Converse.** Let $H$ have the form (0). Reverse the same sign change. Then Lemma 1 defines the weights above from $H$ and the new $\sigma$, and $E(s)-E(\sigma)=\Delta D(X)$. If a cut separates $a$ from $b$, each $l\in L$ contributes $\frac12$, so $D=\frac{4-n}2+\frac{n-2}2=1$. If it does not separate them, and $k$ points of $L$ are on the side without $a,b$, then $D=k$. So $D=0$ only for the trivial cut $k=0$. The next value is $1$, attained by $2^{n-2}$ cuts of the first kind and $n-2$ of the second. So $g_1=g(n)=2^{N-1}+N-1$ and the ground state is unique. $\blacksquare$

## 7. Consequence and scope

For a fixed probe with a unique ground state, $\lim_{T\downarrow0}T^4e^{\Delta/T}F_T/\Delta^2=g_1$ (cited in the problem statement). So at fixed gap the sharp constant for all diagonal two-body probes is $2^{N-1}+N-1$. Only (0) attains it.

The two hypotheses are needed.

* *Unique ground state.* $H=-Z_1-Z_2-Z_1Z_2$ on $N=4$ has a 4-fold ground level and a 12-fold excited level, and $12>11$.
* *Two-body terms only.* The projector energy $D(X)=1$ for all $X\neq0$ needs higher-order terms. It has $g_1=2^N-1$.

## 8. What the verifier does

`verify_all.py` uses only the standard library, integers and `Fraction`.

* It recomputes both tables, the tail inequality at $n=11$, and the elementary inequalities for $n<40$.
* It tests Lemmas 1–5 and the Fourier identities exactly on 895 Hamiltonians and on stars.
* It checks attainment for both forms of the star.
* For $N\le5$ it does a complete branching search over families without a forbidden triple. This search does not use Sections 3–6. It finds maxima $3,6,11,20$. It finds that the maximum families are exactly the star families, including the case $n=6$ treated by hand above.
* Its negative controls must all be rejected.

The proof for all $N$ is the text above. The code supports only the finite arithmetic of the two tables and the constant at $n=11$; the other tests are cross-checks.
