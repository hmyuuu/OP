# Circuit lower bounds for the Ettinger–Høyer support measurement

**Partial Result for [PC-5147](https://openrsi.foundation/openrsi-physics/commons/p/PC-005147/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Write $N=n!$, $m=\lceil\log_2 N\rceil+3$, $G=(S_n\times S_n)\rtimes C_2$, and $k_g=(g,g^{-1},1)$. Let $R(h)|x\rangle=|xh^{-1}\rangle$ and define

$$
Q_g=(I+R(k_g))/2,\qquad S_0=\sum_{g\in S_n}Q_g^{\otimes m},\qquad P=\mathbf 1_{(0,\infty)}(S_0).
$$

Each $Q_g$ projects onto the span of normalized pair sums. The kernel of a sum of positive operators is the intersection of their kernels, so $P$ is exactly the requested projector. The maximum probability error of a binary effect $E$ on all states equals $\|E-P\|_{\rm op}$ by the variational characterization of eigenvalues.

Use a partition of the whole registers into two sides, each containing at least $m/3$ registers. The operator Schmidt rank $\operatorname{OSR}(E)$ is the least number of product operators summing to $E$. Let $\Gamma$ be transpose on the second side in product bases. A binary measurement has positive partial transpose (PPT) across this cut if $0\le E^\Gamma\le I$. Set

$$
K=\left\lfloor\frac{\log_2\log_2 n}{64}\right\rfloor .
$$

All claims with $K$ are for sufficiently large $n$. The constants favor simple uniform estimates.

**Theorem 1 (approximation across a cut).** Uniformly over these cuts and all effects,

$$
\operatorname{OSR}(E)\le N^K
\quad\Longrightarrow\quad
\|E-P\|_{\rm op}\ge 1/4-o(1).
$$

**Theorem 2 (partial transpose).** Uniformly over the same cuts, any PPT binary measurement satisfies

$$
\|E-P\|_{\rm op}\ \ge
\sqrt{\frac{24006400}{1960711659}}-o(1) > 0.11
$$

eventually. This excludes even arbitrary joint operations on each side with local ancillas and unlimited classical communication, without shared entanglement. Indeed, each complete local protocol branch has a product Kraus operator, so the effects of both outcomes are sums of positive products. The PPT inequalities persist under limits.

**Theorem 3 (spectrum at the card's register count).** Put $\lambda=N/2^m\in(1/16,1/8]$ and let $\tau$ denote trace divided by dimension. Then

$$
\tau(P)=\lambda+o(1),\qquad
\tau(S_0^\ell)=\sum_{\pi\in NC(\ell)}\lambda^{|\pi|}+O(n^{-1/4})
\quad(1\le\ell\le 8K).
$$

Here $NC(\ell)$ consists of noncrossing partitions of the ordered positions, with $|\pi|$ blocks. A crossing means four positions in order alternating between two distinct blocks. These are the free Poisson (Marchenko–Pastur) moments in the convention with mean $\lambda$. In particular the rigid, trivial-subgroup false positive probability on any product of group basis vectors asymptotically saturates the dimension bound. All diagonal entries of $P$ agree by independent left translations, which commute with every summand.

### Circuit consequences

In a unitary circuit with product ancillas, a single final output qubit and two-qubit gates, put each ancilla on either side. With $q$ gates crossing the cut, the unitary has operator Schmidt rank at most $4^q$ by expanding each crossing gate. Conjugating the local output effect and taking the ancilla matrix element gives rank at most $16^q$. Local encoding isometries can only decrease this rank. Thus at error $1/10$ **every such cut requires more than $K\log_2 N/4$ crossing gates**, even with unrestricted local processing. A coherent single pass from one side to the other with a $w$-qubit memory and no other channel gives rank at most $4^w$ by expanding the backwards effect in matrix units on the memory. It requires $w>K\log_2 N/2$. Free classical transcripts are outside this memory bound.

For a line of nearest-neighbor qubits with registers in order, the gate lower bound strengthens to $\Omega(m^3\log\log n)$ under the contiguous binary encoding of each register by integers $0,\ldots,|G|-1$. Section 7 gives the argument for cuts *inside* registers. The general polynomial-size question stays open.

### Relation to earlier work and proof idea

The [original observable, §2](https://arxiv.org/pdf/quant-ph/9901029) gives the dimension upper bound. The [collective sampling bounds](https://arxiv.org/abs/quant-ph/0511148) and [multiregister Fourier sampling bounds](https://arxiv.org/abs/quant-ph/0511149) constrain how many states must be measured together. The [sieve lower bound](https://arxiv.org/abs/quant-ph/0612089) treats a specific representation-theoretic algorithm. [Rank calculations for the related hidden shift measurement, Appendix A](https://arxiv.org/pdf/quant-ph/0510185) include the one- and two-copy cases. Here both sides can already hold order $n\log n$ registers. We use the all-input requirement to choose reducing subspaces, prove a growing range of moment estimates there, and recover the two-sided operator structure of orthogonal polynomials from ordered subwords. Two separated bands of polynomials detect the kernel even when its normalized dimension shrinks. Reversing subwords on one side gives a separate PPT obstruction. The argument uses no assumption about decision success for nontrivial graph automorphism groups.

## 2. Local restrictions with adjustable mean

All trace inner products are $\langle X,Y\rangle=\tau(X^\dagger Y)$ with norm $\|\cdot\|_2$. On a tensor product these inner products factor. We use $s$ trivial one-dimensional registers (the uniform vectors), $r$ special registers, and $t=m-s-r$ ordinary regular registers. Take $0\le s\le 4$, $0\le r\le n$. All special and trivial registers fit on the larger side, which we call the left side. The ordinary registers on each side then number at least $m/4$ eventually, since $n=o(m)$. The estimates below only require at least $m/5$ on each side.

For the special registers let $V$ be the zero-sum subspace of the real permutation representation, complexified, $d=n-1$, and $\rho$ its action. Use the representation on $V\otimes V$ given by

$$
U(a,b,e)=(\rho(a)\otimes\rho(b))F^e,\qquad F(u\otimes v)=v\otimes u.
$$

This occurs inside the regular representation. In fact the permutation representation on ordered pairs in $[n]\times[n]$ with the two independent actions and a flip is transitive. Map each point to the normalized sum over elements $x$ for which $x^{-1}$ sends a fixed base point to that point. These vectors intertwine the action with $R$. Restricting to $V\otimes V$ gives the claim. Put $B_g=(I+U(k_g))/2$. Since $\operatorname{Tr}((A\otimes B)F)=\operatorname{Tr}(AB)$, each $B_g$ has normalized rank $p=(1+1/d)/2$.

In the resulting product subspace the sum and projector become

$$
S=\sum_g Q_g^{\otimes t}\otimes B_g^{\otimes r},\qquad
P_*=\mathbf 1_{(0,\infty)}(S),\qquad
c=\tau(S)=N2^{-t}p^r=2^s\lambda(1+1/d)^r .
$$

Tensor factors are ordered for convenience. Each local subspace reduces every local projector, so taking the support commutes with this restriction. Compressing the proposed effect to the same subspace preserves the error upper bound and cannot increase operator Schmidt rank. It preserves the PPT inequalities by using the conjugate isometry on the transposed side. Write $E_*$ for this compression. We always have $\tau(I-P_*)\ge 1-c$ by subadditivity of rank.

For a target $u$ between $4/9$ and $1$, choose the largest $s$ with $2^s\lambda\le u$, then the largest $r$ with $c\le u$. Here $s\le 4$, $2^s\lambda>u/2$ and $(1+1/d)^d\ge 2$, so $r<d$ and

$$
u/(1+1/d)<c\le u.
$$

In particular no subsequence assumption on the rounding of $m$ is needed. Below we only use $c\le1$.

## 3. Moments of the restricted sum

**Lemma 4.** Uniformly in the restrictions of §2 with $c\le1$, for $L=8K$ and $0\le\ell\le L$,

$$
\tau(S^\ell)=M_\ell(c)+O(n^{-1/4}),\qquad
M_\ell(c)=\sum_{\pi\in NC(\ell)}c^{|\pi|},\quad M_0=1.
\tag{1}
$$

### 3.1. Short words of independent permutations

For at most $L$ independent uniform permutation variables, let $H$ be the largest number of fixed points of any nonempty freely reduced word of length at most $2L$ in the variables and their inverses. For $n^{1/3}\le z\le n$ we claim, for an absolute $\eta>0$,

$$
\Pr(H\ge z)\le\exp(-\eta z\log n/L^2).
\tag{2}
$$

For a given word of length $a$, follow the paths of fixed starting points under its letters in application order. Each vertex occurs on at most $a+1$ paths, since every prefix acts bijectively. Greedy selection gives $h=\lceil z/(a+1)^2\rceil$ disjoint paths if there are at least $z$ fixed points. For specified distinct starting points expose the corresponding paths in order by deferred decisions on the permutations. Success requires each path to avoid previous paths and to have a first repeated vertex. Before its first repetition, on avoiding earlier paths, the next permutation entry is fresh. The only possibly exposed edge at the current new vertex is the incoming edge, and immediate reversal is forbidden by reduction. A fresh target is uniform on at least $n-ah\ge n/2$ possibilities for large $n$. The conditional probability of the required repetition before hitting an earlier path is at most $2a^2/n$ by a union bound. This applies also to inverse queries. Summing over sets of starts gives at most

$$
\binom nh(2a^2/n)^h\le (2\mathrm e a^2/h)^h.
$$

The number of words is at most $(2L+1)^{2L+1}$, yielding (2). The letter $H$ in this estimate refers only to fixed points.

For variables $g_i$ with $H<n$, the swaps $k_{g_i}$ obey no nonempty reduced identity of length at most $2L$ in the free product of involutions. Indeed, after adjacent equal letters cancel, the first coordinate is the alternating product $g_{i_1}g_{i_2}^{-1}g_{i_3}\cdots$ with no free cancellation, and the second has opposite exponents. For a reduced odd word the product of these two coordinates is formally trivial exactly when the sequence is a palindrome, or equivalently the word is conjugate to one letter. This follows by comparing the second coordinate with the inverse of the first.

### 3.2. Which words survive the ordinary registers?

Expand $S^\ell$ over ordered tuples of swaps $a_1,\ldots,a_\ell$. Write $\alpha$ for the normalized regular trace of the corresponding one-register product and $\beta$ for the special trace. The tuple contributes $\alpha^t\beta^r$, with $|\beta|\le1$. The regular trace $\alpha$ is the probability that a random ordered subword (each position kept independently with probability $1/2$) multiplies to the identity.

Track the distribution on subword products from left to right. If its support $D$ is disjoint from $D a_i$, call step $i$ free. The maximum mass halves because the new law is the equal mixture of the old law and its right translate. Otherwise the maximum cannot increase, and $a_i\in D^{-1}D$ has at most $4^\ell$ choices given the past. With $b$ free steps we have $\alpha\le2^{-b}$. There are at most $2^{O(L^2)}N^b$ tuples for this $b$, by specifying the free positions, their labels, and two earlier subword masks for every other step.

If $\alpha<2^{-b}$, dyadic integrality gives $\alpha\le2^{-b}(1-2^{-\ell})$. In absolute value the total of all these terms is at most

$$
2^{O(L^2)}\max_{b\le L}(N2^{-t})^b\exp(-t2^{-L}).
$$

Here and below constant factors such as $L+1$ are absorbed in $2^{O(L^2)}$. This is smaller than any inverse power of $n$ since $N2^{-t}\le 2^{r+4}$, $t=\Theta(n\log n)$, and $2^L\le(\log_2 n)^{1/8}$. The terms with $H=n$ on the free labels have a similar bound with the last exponential replaced by $\exp(-\eta n\log n/L^2)$ by (2). Counting the $N^b$ free choices before imposing the mask constraints is valid for this upper bound.

It remains to classify the terms attaining the mass bound. Suppose $H<n$ on the free labels and $\alpha=2^{-b}$. At every prefix mark those elements of mass exactly $2^{-b'}$, where $b'$ counts free steps so far. At a free step the marked set $D_*$ becomes $D_*\cup D_*a_i$. At any other step it becomes $D_*\cap D_*a_i$ by averaging. The identity must remain marked throughout, since a free step cannot bring it back from the translate (the original support always contains the identity).

Inductively the marked set consists of all ordered subwords of a list of distinct active free labels. A free step appends a label to the initially empty list. A nonfree step must use a marked involution to retain the identity. The only such elements are single letters, because a product of distinct letters of length at least two has nontrivial square by the short-word property. For a repeated letter the intersection retains exactly the subwords of the list through that letter, discarding the tail. Indeed, appending the letter to a subword containing a later letter produces an out-of-order reduced word, while on the prefix it simply toggles the last letter. All comparisons use length at most $2L$ (before appending, the list has length at most $\ell-1$).

This rule forbids a crossing. Once an earlier block repeats, every later active block is discarded and cannot repeat again, and a previously used letter can never be free again. Conversely a noncrossing pattern of $b$ distinct labels satisfying $H<n$ has $\alpha=2^{-b}$. Every subword with even counts of each label reduces to the identity, by removing an innermost block and iterating. Here one uses that restriction to selected positions preserves noncrossing, and a nonempty noncrossing partition has a block of consecutive positions (choose one of minimum span). Every identity has even counts by the short-word property. First occurrences are free, since a collision with an earlier subword would give a relation using the new letter once. Repeats are nonfree since the earlier support contains the identity and that letter. Thus exactly the indicated partitions contribute, apart from the bounded errors.

### 3.3. Effect of the special registers

For each such noncrossing pattern with $b$ blocks, the parity vector of a random subword is uniform. Parity zero gives the identity. Parity supported on a single letter gives a conjugate of that letter. To see this, consider the selected positions on a circle. All other blocks lie individually in the gaps between consecutive copies of the odd letter, by noncrossing. Each gap reduces to the identity by even counts, so a cyclic rotation reduces to the odd letter. Remaining odd words cannot be conjugate to one letter, by parity.

The normalized special character at $(a,b',0)$ is $(\mathrm{fix}(a)-1)(\mathrm{fix}(b')-1)/d^2$ and at $(a,b',1)$ it is $(\mathrm{fix}(ab')-1)/d^2$. By §3.1, in the remaining even cases both coordinate words are nontrivial, and in the remaining odd cases their product is nontrivial. Hence

$$
\left|\beta-2^{-b}(1+b/d)\right|\le (H+1)^2/d^2 .
\tag{3}
$$

Average over $b$ independent labels, keeping only $H<n$ (this already forces distinctness). On $H<n^{1/3}$, (3) and $(1+1/d)^b=1+b/d+O(L^2/d^2)$ imply

$$
(\beta/p^b)^r=1+O(2^L n^{-1/3}+L^2/n)
$$

uniformly, using $r\le n$ and the binomial bound $|(1+x)^r-1|\le\exp(r|x|)-1$. On $n^{1/3}\le H<n$ we have $|\beta/p^b|^r\le\exp(C2^L(H+1)^2/n)$ since $1+b/d\le(1+1/d)^b$. The expectation on this tail is smaller than any inverse power of $n$, by summing (2) over integer values of $H$ and using $2^L L^2=o(\log n)$. This tail control matters because $r$ can be linear in $n$.

Each partition therefore contributes $N^b2^{-tb}p^{rb}=c^b$ up to relative error $O(2^L n^{-1/3}+L^2/n)$ and negligible tails. There are at most $L^L=n^{o(1)}$ partitions. This proves (1), including the case $r=0$.

## 4. Orthogonal polynomials and the kernel

Define the polynomial functional $\mathcal M_c(x^\ell)=M_\ell(c)$ and the monic polynomials

$$
h_0=1,\qquad h_1=x-c,\qquad
h_{j+1}=(x-1-c)h_j-c h_{j-1}\quad(j\ge1).
$$

Then

$$
h_j(0)=(-c)^j,\qquad
\mathcal M_c(h_i h_j)=\delta_{ij}c^j .
\tag{4}
$$

Here is a derivation. A block of size $b$ containing position one leaves $b$ intervals, including the final interval. Other blocks each lie in a single interval, giving a term $c(zM)^b$ for that size. Thus $M(z)=\sum M_\ell(c)z^\ell$ satisfies $M=1+czM/(1-zM)$. For the symmetric tridiagonal matrix $J$ with diagonal $c,1+c,1+c,\ldots$ and off-diagonal $\sqrt c$, the return series $A=\sum (J^\ell)_{00} z^\ell$ satisfies

$$
A=(1-cz-cz^2 T)^{-1},\qquad
T=(1-(1+c)z-cz^2 T)^{-1}
$$

by first return at height zero and the homogeneous tail. Subtracting inverse equations gives $T=A/(1-zA)$, whence $A=M$ by uniqueness of coefficients. The recurrence gives $h_j(J)e_0=c^{j/2}e_j$, proving (4). The constant terms follow by induction.

The sum of the absolute coefficients of $h_j$ is at most $4^j$ by the recurrence. Throughout, polynomial factors of size $\exp(O(K))=n^{o(1)}$ multiplying $O(n^{-1/4})$ are harmless. In particular for $i,j\le4K$,

$$
\tau(h_i(S)h_j(S))=\delta_{ij}c^j+O(n^{-1/5}).
\tag{5}
$$

For $D_J(x)=\sum_{j=0}^{J}(-1)^j h_j(x)$ write $a_J=\sum_{j=0}^J c^j$. If $Z=I-P_*$, then $D_J(S)Z=a_J Z$. Thus for $J\le4K$

$$
1-c\le \tau(Z)\le\tau(D_J(S)^2)/a_J^2
=1/a_J+O(n^{-1/5}).
\tag{6}
$$

The error follows directly from (1) and the coefficient bound. Taking $s=r=0$ and $J=K$ proves Theorem 3 since $\lambda\le 1/8$. Another consequence used later is

$$
\|Z-D_J(S)/a_J\|_2^2=1/a_J-\tau(Z)+O(n^{-1/5}).
\tag{7}
$$

This controls the projector directly, without assuming any finite-size gap above zero.

## 5. Recovering operator Schmidt coefficients from ordered subwords

For $1\le j\le4K$, call an ordered tuple $\mathbf g=(g_1,\ldots,g_j)$ good if $H<n^{1/3}$ in §3.1. For each subset $A\subseteq [j]$, put $w_A=\prod_{i\in A}^{\rightarrow} k_{g_i}$ in increasing order and write $\mathcal D(\mathbf g)=\{w_A:A\subseteq [j]\}$. Good tuples have $2^j$ distinct such products. Moreover the set alone determines the ordered tuple.

Indeed the nonidentity involutions of the set are precisely the letters. For any two of them exactly one of the two orders of multiplication belongs to the set. These comparisons involve words of length at most $2j$ (for $j=1$ no order comparison is needed). This recovers the order. Even an arbitrary tuple of length $j$ producing the same full set has to agree, because it needs $2^j$ distinct products, hence $j$ distinct involutions as letters and the same order. Inverting the whole set recovers the reversed tuple.

Let $t_L,t_R$ be the ordinary counts on the two sides. Define

$$
C_a(\mathbf g)=2^{-aj}
\sum_{(A_1,\ldots,A_a)\ {\rm covering}}
R(w_{A_1})\otimes\cdots\otimes R(w_{A_a}),
$$

where covering means every subset of $[j]$ occurs at least once. This is the part of $(Q_{g_1}\cdots Q_{g_j})^{\otimes a}$ with all products represented. Since different regular translations are orthonormal in normalized trace, these operators are mutually orthogonal for distinct good tuples. Their squared norms are $2^{-aj} f_{a,j}$ where

$$
1-2^j\exp(-a/2^j)\le f_{a,j}\le1
$$

by a union bound on a missing subset. Define the following sum, grouping the special registers with the left side,

$$
Y_j=\sum_{\mathbf g\ {\rm good}}
\left(C_{t_L}(\mathbf g)\otimes (B_{g_1}\cdots B_{g_j})^{\otimes r}\right)
\otimes C_{t_R}(\mathbf g).
\tag{8}
$$

Both families of factors are orthogonal separately, so the products of the local norms are the Schmidt coefficients in normalized Hilbert–Schmidt geometry. For a fixed tuple the squared special norm before taking $r$ copies is the special trace on the doubled pattern $j,\ldots,1,1,\ldots,j$. This is noncrossing with $j$ blocks, and length at most $L$. By (3) its $r$-th power is $p^{jr}(1+O(2^L n^{-1/3}+L^2/n))$. Thus each squared coefficient is

$$
(c/N)^j(1+O(n^{-1/4})),\qquad
\|Y_j\|_2^2=c^j+O(n^{-1/4}),
\tag{9}
$$

using $t_L,t_R\ge m/5$ and (2) for the fraction of good tuples.

For $i<j$, $\langle Y_j,S^i\rangle=0$ because a tuple of length $i$ supplies at most $2^i$ products on either ordinary side. For $i=j$ the only matching tuple in $S^j$ is the identical one, by reconstruction, and the matching part has exactly the weights of (8). Consequently $\langle Y_j,h_j(S)\rangle=\|Y_j\|_2^2$. Equations (5) and (9) give

$$
\|h_j(S)-Y_j\|_2=O(n^{-1/10}).
\tag{10}
$$

Two consequences will be important.

* If $\|T\|_2\le1$ and $\operatorname{OSR}(T)\le D$, then
  $$
  |\langle T,h_j(S)\rangle|\le 2\sqrt{D/N^j}+O(n^{-1/10}).
  \tag{11}
  $$
  Indeed project the left operator space onto the span of the at most $D$ left factors of $T$. By the orthogonality on the right, the squared norm retained in $Y_j$ is at most $D$ times its largest squared Schmidt coefficient. Apply Cauchy–Schwarz.
* For $j\ge2$, $\Gamma Y_j$ is orthogonal to every $Y_i$, and to $I$. The left ordinary set requires the same tuple and length. The right ordinary set requires its reversal because $R(w)^T=R(w^{-1})$. These requirements are incompatible for distinct letters. Also $\Gamma S=S$ since the local factors are real symmetric. Thus for fixed $i,j\ge0$ as $n\to\infty$,
  $$
  \langle h_i(S),\Gamma h_j(S)\rangle=
  \begin{cases}
  \delta_{ij} c^j+o(1)&j=0,1,\\
  o(1)&j\ge2 .
  \end{cases}
  \tag{12}
  $$
  Here $\Gamma$ is an isometry for $\|\cdot\|_2$, and the constant case uses that a covering list contains nonidentity elements.

## 6. Two separated degree ranges prove Theorem 1

Take $u=2^{-1/K}$ in §2. Then $c^K\to 1/2$ since $K/d\to0$. Use

$$
A(x)=\sum_{j=0}^{K-1}(-1)^j h_j(x),\qquad
B(x)=\sum_{j=2K}^{3K-1}(-1)^j h_j(x),\qquad W(x)=A(x)B(x).
$$

Write $a=A(0)=(1-c^K)/(1-c)$, $b=B(0)=c^{2K}a$. We have $\tau(A(S)^2)=a+o(1)$, $\tau(B(S)^2)=b+o(1)$ and $\tau(W(S))=o(1)$ by (5). For $j\le K$, $h_j A$ has degree below $2K$, so $\mathcal M_c(h_j W)=0$ by (4). Thus $W$ expands only in $h_j$ for $K+1\le j\le4K-2$. The sum of absolute expansion coefficients is $\exp(O(K))$. Indeed its monomial coefficient sum is at most $K^2 4^{4K}$ and multiplying by $x$ in the $h_j$ basis increases the coefficient sum by at most four by the recurrence.

If the original effect has rank at most $N^K$ across the cut, so does $E_*$. Since $\|E_*\|_2\le1$, (11) gives $|\tau(E_* W(S))|=o(1)$, including the sum over all coefficients. In contrast, $ZW(S)=ab Z$ implies

$$
|\tau(P_* W(S))|\ge (1-c)ab-o(1).
$$

By trace duality and Cauchy–Schwarz, $\tau(|W(S)|)\le\sqrt{(a+o(1))(b+o(1))}$ and hence

$$
\|E-P\|_{\rm op}\ge\|E_*-P_*\|_{\rm op}
\ge (1-c)\sqrt{ab}-o(1)
= c^K(1-c^K)-o(1)=1/4-o(1).
$$

The product of separated degree ranges controls the trace norm while annihilating all low degrees. The same bound holds for convex mixtures of effects each of operator Schmidt rank at most $N^K$ across the given cut. Indeed the bound on the pairing with $W(S)$ holds uniformly for each component and is preserved by averaging. This also covers shared classical randomness used to select a circuit before processing the input.

## 7. Cuts through a binary register

Use the line layout in §1 with bits ordered by significance inside each register. Product ancillas may also occupy sites. Consider a physical cut splitting one of the middle registers, with at least $m/4$ complete registers on each side. For the target of §6 we have $s\ge1$ for large $n$. Make the split register one of the $s$ trivial registers and put the others and the special registers on the larger complete side. The proof on the remaining complete registers still has $t_L,t_R\ge m/5$.

The uniform state of a split register has vector Schmidt rank at most two. Its valid binary strings form a prefix of the binary order, which splits into full rows of low bits and at most one partial row. Contracting an operator against this vector on both sides multiplies operator Schmidt rank by at most four, by expanding bra and ket. All other restrictions are local. The proof of §6 on the compression therefore forces $4\cdot16^{q}>N^K$ at this physical cut. There are $\Omega(m\log N)$ such distinct cuts inside registers. Each nearest-neighbor gate crosses at most one, giving the claimed $\Omega(m^3\log\log n)$ bound.

## 8. A positive polynomial proves Theorem 2

Now use the target $u=4/9$, so $c\to u$. For any fixed real polynomial $q$, (7) and (12) imply

$$
\tau(P_*\,\Gamma q(S))=
\mathcal M_c\left((c^2+(1-c)x)q(x)\right)+o(1).
\tag{13}
$$

To detail the limits, approximate $P_*$ by $I-D_J(S)/a_J$ for fixed $J\ge1$. The limsup of the squared error in normalized Hilbert–Schmidt norm is at most $1/a_J(u)-(1-u)$ by (6)–(7), tending to zero as $J$ grows. The norms $\|\Gamma q(S)\|_2$ remain bounded by (1). In the $h_j$ expansion only $h_0,h_1$ survive the pairing by (12), with polynomial $1-1/a_J+h_1/a_J$. As $J\to\infty$ this becomes $c+(1-c)(x-c)=c^2+(1-c)x$ in the limit $c\to u$. This proves (13).

Choose $q(x)=x^2(x-3/5)^2$. A PPT binary effect satisfies

$$
\tau(E_*\,\Gamma q(S))=\tau(E_*^\Gamma q(S))\le\tau(q(S))
$$

by positivity of $q(S)$ and $I-E_*^\Gamma$. The excess for $P_*$ tends by (13) to

$$
\Delta=(1-u)\mathcal M_u((x-1-u)q(x))=\frac{43648}{98415}.
$$

By (1) the squared norm of $\Gamma q(S)$ tends to

$$
\mathcal M_u(q^2)=\frac{432227992384}{26904200625}.
$$

Cauchy–Schwarz and $\|E_*-P_*\|_2\le\|E-P\|_{\rm op}$ give the lower bound $\Delta/\sqrt{\mathcal M_u(q^2)}-o(1)$. Its limiting square is $24006400/1960711659>(11/100)^2$, as claimed.

## 9. Scope

The cut bounds apply to the specific effect, including its behavior on inputs far from graph coset states. They do not lower-bound every possible graph-isomorphism algorithm. In particular a polynomial-size circuit can have operator Schmidt rank above the bound and can violate PPT. Neither the existence nor the impossibility of a uniform polynomial-size circuit for the full measurement follows here.

The accompanying exact verifier checks finite instances of the word arguments, orthogonality, coefficient formulas, tuning and witnesses. The uniform tail bounds and asymptotic implications are analytic arguments in §§3–8.
