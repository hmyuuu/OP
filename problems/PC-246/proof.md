# Classical verification of hidden-subspace Forrelation

## Result and scope

This is a partial result for [Physics Commons PC-246](https://openrsi.foundation/openrsi-physics/commons/p/PC-000246/). The page suggests finding an unconditional protocol for a restricted Forrelation problem. We give such a protocol, determine the leading constant in its one-message proof length in the query model, and exhibit a regime where interaction reduces the optimal order of communication.

Let $m\ge1$ be an integer. Write $n=2m$, $M=2^m$, $V=\mathbb F_2^n$, and $\chi(t)=(-1)^t$. Let $`f,g:V\to\{-1,1\}`$, let $H_{yx}=\chi(x\cdot y)/M$, and put

```math
 \Phi=M^{-2}\sum_y (Hf)(y)g(y).
```

The matrix $H$ is orthogonal by character cancellation. A sign function is bent when its image under $H$ is also sign-valued. All unspecified averages are uniform. We call $f$ **structured** if for some invertible binary linear coordinate change $x\leftrightarrow(u,v)$, with both blocks of length $m$,

```math
 f(x)=h(v)\chi(u\cdot v+\ell(x)),                       \tag{1}
```

where $h$ is any sign function and $\ell$ is linear. The coordinates, $\ell$, and $h$ are hidden. This includes the entire first-function family in [Girish and Servedio, Definition 2.2](https://arxiv.org/abs/2508.02514). There is no oracle for the coordinates or for $h$.

Consider the following promises. Thresholds are polynomial-time computable rationals with polynomial bit length and $`-1\le\beta<\alpha\le 1`$, with $\Delta=\alpha-\beta$ at least inverse polynomial.

* In the broad promise, yes means structured $f$ and $\Phi\ge\alpha$. No means **any** $f,g$ with $\Phi\le\beta$.
* In the narrower promise take $\alpha=1,\ \beta=0$ and require on **both** sides that $f$ is structured and satisfies the derivative separation condition (4) below. The second function is otherwise unrestricted. For fixed hidden coordinates and linear term, all but a vanishing fraction of $h$'s meet (4).

**Theorem.** The verifier uses classical queries. The honest prover has quantum query access to the same signs. A query reads the sign bit or coherently adds that bit modulo two to a target qubit. Communication is classical, with one prover and no hardness assumptions.

1. The broad promise has a uniform one-message proof with

```math
     b=\tfrac12 m(m+3)
```

   prover bits, $O(m^2+\Delta^{-4})$ verifier queries, a polynomial-time quantum honest prover, completeness at least $61/64$, and soundness at most $1/64$ against arbitrary provers.
2. For polynomially many verifier queries and at least inverse-polynomial completeness–soundness gap, any one-message proof for the narrower promise needs

```math
     b\ \ge\ \tfrac12 m(m+1)-O(m\log m).
```

   This holds with unlimited computation on both sides. The same lower bound holds for the broad promise for every fixed $`\beta>-1`$ and even some exponentially close approaches to $-1$ (Section 9). In particular the optimal leading term is $m^2/2=n^2/8$ in both cases.
3. For the narrower promise four messages suffice with $O(m)$ total bits, a constant number of verifier queries, an efficient quantum honest prover and error below $1/3$ on either side. Any number of messages still requires at least $m-O(\log m)$ total bits for polynomial queries and inverse-polynomial gap in the fixed message format specified below.
4. With (4) on both sides, the same one-message leading term and the same linear order with interaction hold even for the **exact levels** $\Phi=+1/2$ versus $\Phi=-1/2$. Section 8 gives the modified counting argument and test. Section 9 extends this to any two distinct fixed dyadic levels above $-1$.

One message means that the prover sends a proof before seeing any verifier randomness. All verifier queries can be adaptive. In the lower bounds the only public input other than the oracles is the size and problem specification. In particular a proof-length lower bound here does not apply when a verifier can inspect the source code of the functions.

There is also an ordinary uniform promise problem. Supply classical Boolean circuits for $f,g$, with $n$ input wires specified explicitly, and impose the same semantic promise. The upper bounds work verbatim with circuit evaluations in place of queries. A quantum machine can evaluate the circuits reversibly by keeping intermediate values, copying the output and undoing the gates. To see BQP membership directly, interfere $H|f\rangle$ and $|g\rangle$, where $|f\rangle=M^{-1}\sum_x f(x)|x\rangle$ and likewise for $g$. The mean of an $X$ measurement on the equal-weight control is their real inner product $\Phi$. Independent estimates distinguish the thresholds in polynomial time. No classical time lower bound for these circuit inputs is claimed.

### Why interaction helps here

For structured $f$, each block of $M$ inputs matches a block of $M$ transform coordinates. One matched pair gives the exact transform sign at that coordinate. The one-message prover describes how to find matches globally. Each direction it describes allows the verifier to infer a partner direction, shrinking the next description. In the four-message protocol the verifier checks just one proposed match per trial. A false match cuts the number of valid derivative witnesses in half.

The lower bound uses the freedom to change signs on entire blocks. If a proof rarely produces matches outside a small collection of blocks, the verifier can be coupled to a no instance that agrees there. Repeating the verifier with the same proof forces matches on many linearly independent labels. Counting the information a fixed adaptive query procedure must discover to reach that rank gives the quadratic bound.

## 1. Geometry of the promise

Use an equivalent description. Choose an $m$-space $K\subset V$, $W=K^\perp$, an isomorphism $J:K\to W$, and a linear functional $\lambda:K\to\mathbb F_2$. Require

```math
 f(x+a)f(x)=\chi(J(a)\cdot x+\lambda(a))\qquad(a\in K).       \tag{2}
```

For (1), $K$ consists of shifts of $u$, $J(a)\cdot x$ is the corresponding linear form on $v$, and $\lambda=\ell|_K$. Conversely choose a basis $a_i$ of $K$, use $`v_i=J(a_i)\cdot x`$ as quotient coordinates and any linear section for $v$. The coefficients along $a_i$ relative to this section are $u$. Equation (2) gives (1) with one free sign per coset. This proves equivalence, including nonunique representations.

Say that $x,y$ **match** when

```math
       a\cdot y=J(a)\cdot x+\lambda(a)\quad\text{for every }a\in K.   \tag{3}
```

Each coset $x+K$ matches an entire coset of $W$, bijectively, because $x+K\mapsto(a\mapsto J(a)\cdot x)$ is an isomorphism $`V/K\to K^*`$. Summing the transform over each $K$-coset cancels all but the matching coset. Thus $`g_*=Hf`$ is a sign function and, on matches,

```math
 g_*(y)=f(x)\chi(x\cdot y).
```

Also $`g_*(y+J(a))g_*(y)=\chi(a\cdot y+\lambda(a))`$ by (3). Write $R(a,b)=\mathbb E_x f(x+a)f(x)\chi(b\cdot x)$. In particular $R(a,0)=0$ for $a\ne0$, since $Hf$ has constant squared entries and $R(a,0)=M^{-2}\sum_y(Hf)(y)^2\chi(a\cdot y)$.

The extra condition for the narrower promise is that a representation (2) exists with

```math
        |R(a,b)|\le 1/2\quad(a\notin K,\ b\in V).             \tag{4}
```

For $a\in K$ the only nonzero coefficient is at $b=J(a)$. To see typicality, choose independent fair coset signs in (2). For fixed $a\notin K$, the shift pairs up the $M$ cosets. Each pair contributes to $R(a,b)$ a fixed coefficient of magnitude at most $2/M$ times the product of its two signs. Products for disjoint pairs are independent. Even after arbitrarily fixing at most $M/8$ of the signs, the fully fixed pairs contribute absolute value at most $1/4$. The other products are still independent fair signs. The probability of violating (4) anywhere is at most

```math
 \eta=2^{4m+1-M/64}.                                         \tag{5}
```

Indeed the sum of squared coefficients is at most $2/M$, giving two-sided tail $2\exp(-M/64)$ for deviation $1/4$, followed by a union bound. This conditional version will matter for adaptive queries.

For clarity, the concentration bound used throughout follows by centering a variable in an interval of length $d$. Its log moment generating function has value and derivative zero at zero and second derivative at most $d^2/4$ (variance under exponential tilting, bounded using the interval midpoint). Integrating twice bounds it by $t^2d^2/8$. Multiplying conditional bounds and optimizing Markov's inequality gives the one-sided bound $`\exp(-2z^2/\sum_i d_i^2)`$ for a sum exceeding the sum of its conditional means by $z$. This also works with upper bounds on the means.

## 2. Finding usable directions without knowing the coordinates

A classical proof must be produced by a quantum polynomial-time machine even on structured functions with extra symmetries or nearly exact symmetries. We give the details of that step. Set

```math
 \rho=\min\{\Delta^2/256,\ 1/[32m(n+1)]\},\qquad
 L=\lceil 2(2n+6)/\rho\rceil .
```

One experiment picks a uniform $d\in V$, prepares the uniform superposition with phases $f(x)f(x+d)$, applies $H$, and measures $e$. The probability of $e$ conditional on $d$ is $R(d,e)^2$. Retain the linear equation on unknown pairs $(a,b)$

```math
             a\cdot e+b\cdot d=0.
```

The mean sign of the left side is exactly $R(a,b)^2$. Indeed, summing $R(d,e)^2\chi(a\cdot e)$ over $e$ gives the autocorrelation of the derivative at shift $a$. Multiplying by $\chi(b\cdot d)$ and averaging $d$ leaves

```math
 \mathbb E_{x,d} [f(x)f(x+a)\chi(b\cdot x)]
                  [f(x+d)f(x+d+a)\chi(b\cdot(x+d))]=R(a,b)^2.
```

This is the real phase-state form of Bell sampling. Two phase queries suffice per experiment.

Let $S$ be the solution space after $L$ independent experiments. All exact pairs $|R|=1$ survive with certainty. Each pair with $`|R|<1-\rho`$ fails each equation with probability at least $\rho/2$. Except with probability at most $2^{2n}e^{-L\rho/2}\le1/64$, all pairs in $S$ have $|R|\ge1-\rho$. Call this the good event.

On structured $f$, both coordinate projections of $S$ are injective on this event, by $R(0,b)=0$ for nonzero $b$ and the autocorrelation identity above. Write $\lambda_s$ for the bit giving the sign of $R(a,b)$ for $s=(a,b)\in S$. For each such pair the equation

```math
          f(x+a)f(x)=\chi(b\cdot x+\lambda_s)
```

fails on at most a $\rho/2$ fraction of $x$. Also $a\cdot b=0$, since otherwise shifting $x$ by $a$ negates the summand of $R$. Therefore the bilinear form

```math
              D(s,s')=b\cdot a',\qquad s'=(a',b')
```

on $S$ is alternating and symmetric by polarization. It has a totally isotropic subspace of dimension at least $m$, witnessed by the exact graph of $J$. One can find such a space by splitting off pairs with form value one, orthogonalizing the remaining basis against each pair, and stopping at the radical. Keep the radical and one vector per pair. This reaches the maximum since in the nondegenerate quotient an isotropic space lies in its orthogonal complement and thus has at most half the quotient dimension. Trim to dimension $m$.

Call the resulting space $S_0$. The sign bits are linear there. Multiply the derivative equation for $s'$ at $x$ by the one for $s$ at $x+a'$ and compare with that for $s+s'$ at $x$. All three hold simultaneously for some $x$ by $`3\rho/2<1`$, and $b\cdot a'=0$. This gives $`\lambda_{s+s'}=\lambda_s+\lambda_{s'}`$. On detection of any algebraic failure the honest algorithm may send a dummy proof. Under (4) the good event actually gives $`S=S_0=\{(a,J(a)):a\in K\}`$.

## 3. A compressed proof and a score safe for arbitrary messages

### Encoding and decoding

After $i$ chosen pairs, let $`A_i,B_i`$ be the spans of their first and second coordinates. The first projection of $S_0$ lies in $B_i^\perp$ and contains $A_i$. Its image in $`B_i^\perp/A_i`$ has dimension $m-i$ in ambient dimension $2(m-i)$. Fix a deterministic ordered basis of lifts for this quotient by elimination in the standard coordinate order. The span of the first $m-i+1$ lifts modulo $A_i$ must meet the image nontrivially. A lift of such an intersection vector is in the first projection itself because $A_i$ is contained there.

The prover sends the $m-i+1$ binary coefficients for such a nonzero vector $a$, using linear algebra on $S_0$. It knows the unique partner $b$ and can proceed to the next stage. Concatenating all $m$ blocks costs exactly $\sum_{i=0}^{m-1}(m-i+1)=m(m+3)/2$ bits.

The verifier reconstructs $a$ and learns $b$ and a constant bit from $f$. At a fresh uniform $z$ and $z+e_j$ for the $n$ standard unit vectors, evaluate $f(x+a)f(x)$. Ratios with the value at $z$ give the bits of $b$, and the value at $z$ then gives the constant. Reject malformed blocks or failures of independence of either list or of $`A_{i+1}\perp B_{i+1}`$. On the good event a first decoding error has total probability at most $m(n+1)\rho/2\le1/64$, using fresh randomness after each correct prefix. On every accepted decoding path we have $m$ pairs $`a_i,b_i`$ and bits $\lambda_i$. They need not be true derivative data.

### Verification

Let $P$ be the invertible matrix with the chosen $a_i$ first, followed by any complementary basis. Write $x=P(u,v)$, $y=P^{-T}(s,w)$. Then $x\cdot y=u\cdot s+v\cdot w$. Define

```math
 A_{vs}=\mathbb E_u f(P(u,v))\chi(u\cdot s),\qquad
 B_{vs}=\mathbb E_w g(P^{-T}(s,w))\chi(v\cdot w).
```

By expansion and character orthogonality,

```math
 \Phi=\mathbb E_v\sum_s A_{vs}B_{vs},\qquad
 \mathbb E_v\sum_s A_{vs}^2=\mathbb E_v\sum_s B_{vs}^2=1.
```

Select just one entry per row via $s=s(v)$, with $`s_i(v)=b_i\cdot P(0,v)+\lambda_i`$. Write $`U=\mathbb E_v A_{v,s(v)} B_{v,s(v)}`$, $`T=\mathbb E_v A_{v,s(v)}^2`$. Discarded entries obey

```math
                  |\Phi-U|\le\sqrt{1-T}                     \tag{6}
```

by Cauchy–Schwarz. This holds for **every** decoded proof.

A trial samples independent uniform $v,u,u',w$. Let $F,F'$ be the signed summands of $A$ at $u,u'$ and $G$ the signed summand of $B$ at $w$, all at the selected entry. The score

```math
       Z=FG-(1-FF')/\Delta
```

has mean $U-(1-T)/\Delta$. Under the no promise its mean is at most $\beta+\Delta/4$, since $\sqrt{d}-d/\Delta\le\Delta/4$ for $d\ge0$.

For a correctly decoded honest proof, $T$ is the average over $a$ in the first projection of $S_0$ of $\chi(\lambda_{(a,b)})R(a,b)$ with its associated $b$. Indeed, in $FF'$ the shift has coefficients $u+u'$ independent of $u,v$, the bits are linear, and every $b$ annihilates every chosen $a_i$. Thus $T\ge1-\rho$, and the mean score is at least $\alpha-\sqrt\rho-\rho/\Delta\ge\beta+3\Delta/4$.

Accept if the sample mean from

```math
             \left\lceil48(2+2/\Delta)^2/\Delta^2\right\rceil
```

fresh trials is at least $\beta+\Delta/2$. The score range has length $2+2/\Delta$, so each relevant tail is at most $`e^{-6}<1/64`$. Soundness holds conditional on every decoding path. The two earlier failure probabilities and this last tail prove part 1. All operations are uniform, with rational score comparisons.

## 4. Four messages on the separated promise

Under (4) the verifier can check a proposed match by asking for random linear constraints on a derivative direction. The prover can answer by elimination, including when the constraint has multiple solutions. We give fixed constants to make both the error and the parallel message count explicit.

A hash challenge on $V$ consists of a uniform binary Toeplitz matrix $C$ with $m+1$ rows and $2m$ columns (independent diagonal bits), and an independent uniform target $t\in\mathbb F_2^{m+1}$. It costs $4m+1$ bits. Each point hits $Cz=t$ with probability $1/(2M)$, and hits for distinct points are pairwise independent. In fact for nonzero difference $d$, $Cd$ is uniform. Index diagonals by row minus column and use the first nonzero column of $d$ as a pivot. Successive rows introduce a fresh diagonal bit. The independent target gives the claimed pairwise independence. Consequently a set of $M$ points is hit with probability at least

```math
       M/(2M)-\binom M2/(2M)^2\ge 3/8,                       \tag{7}
```

by the first two inclusion-exclusion terms. Any set of size $k$ is hit with probability at most $k/(2M)$.

Use 128 parallel outer trials. Each has the following four messages, batched across all trials.

1. The verifier sends uniform $x\in V$ and a hash challenge for $y$.
2. The prover supplies $y$ or reports failure. A candidate must hit the target and pass $g(y)=f(x)\chi(x\cdot y)$.
3. The verifier sends 256 fresh independent hash challenges for $a$.
4. For each challenge the prover supplies $a,b,\lambda'$ or reports failure. The verifier requires a hit and $a\cdot y=b\cdot x+\lambda'$. After the replies it checks

```math
           f(z+a)f(z)=\chi(b\cdot z+\lambda')
```

   at 24 new independent uniform $z$'s per reply. A failure report never scores.

An outer trial succeeds if step 2 passes and at least 80 of its replies in step 4 pass. Accept for at least 40 successful outer trials. All challenges are independent across trials. Padding gives fixed message lengths. Only the final local checks need private coins.

The honest prover uses Section 2 once, recovering the exact graph under (4) except with probability $1/64$. It reads the constants of its basis by evaluating (2) at zero. It solves the linear systems (3) and the first hash, then solves on $K$ for each second hash and returns the true derivative data. When $\Phi=1$, $`g=g_*`$ pointwise, so all actual matches pass the sign test. Both hit probabilities are at least $3/8$.

For soundness, among actual matches the probability that any candidate passes step 2 is at most $1/4$. Indeed, for uniform $x$, the mean number of matches with $`g(y)=g_*(y)`$ is $M(1+\Phi)/2$, and the hash union bound applies. For any fixed **nonmatch** supplied before step 3, exactly half of $K$ satisfies the step 4 equality with true derivative data, since the difference of the two sides of (3) is a nonzero linear functional on $K$. Each second hash hits that half with probability at most $1/4$. If it misses, any candidate still satisfying the algebraic checks has false derivative data. By (4) and (2) each private check then passes with probability at most $3/4$.

Write $B(N,k,p)=\sum_{i=k}^N\binom Ni p^i(1-p)^{N-i}$. The following rational inequalities are checked by integer arithmetic in the accompanying verifier:

```math
 \begin{aligned}
 B(256,80,3/8)&\ge49/50, &
 B(256,80,1/4+(3/4)^{24})&\le1/50,\\
 B(128,40,147/400)&\ge3/4, &
 B(128,40,53/200)&\le1/4 .
 \end{aligned}                                                \tag{8}
```

These binomial comparisons remain valid against coordinated replies. Condition on all first challenges and step 2 replies. For each nonmatch, dominate each inner success by the indicator that the hash hits the true half, or an independent coin of bias $(3/4)^{24}$ succeeds. To justify this coupling, first expose all second hashes and replies, then use independent uniforms to realize the private pass probabilities, comparing to the larger bias on misses. The dominating variables use independent challenges and uniforms. Thus even jointly, failed attempts to find a valid match can be given independent fallback success probability $1/50$ per outer trial. The opportunities for valid matches depend only on the independent first challenges. This gives outer domination by independent coins with probability $1/4+(3/4)/50=53/200$. Honest successes conditional on correct recovery dominate independent coins with probability $(3/8)(49/50)=147/400$. Equation (8) proves completeness at least $`(63/64)(3/4)>2/3`$ and soundness at most $1/4$. The constants are chosen for a simple finite check. The verifier makes at most $128(2+256\cdot48)$ sign queries.

## 5. Why successful proofs must produce many different matches

For the lower bounds choose $K$ uniformly, $J:K\to K^\perp$ uniformly among isomorphisms, and $\lambda$ uniformly in $`K^*`$. Use independent fair signs for the $M$ cosets in (2), and take $`g=g_*`$. This is the yes distribution for the original narrower promise except for possible failure of (4). We work with the unconditioned distribution and pay (5).

An oracle address on the first side has label $x+K$. On the second side it has the unique $K$-coset matching $y$. Given $K,J,\lambda$, each answer is the fair sign of its label times a deterministic factor. Different labels give independent signs.

Suppose completeness is $c$, soundness is $s$, and $`\delta=c-s>0`$. Use fixed binary message lengths and a prescribed order of speakers, counting all communicated bits, including any branch information. Early stopping can be padded. Let each run use at most $q\ge1$ verifier queries. Fix a size with

```math
 \eta\le\delta/4,\qquad
 T_0=\lceil 8(B_0+4)/\delta^2\rceil,\qquad qT_0\le M/8,         \tag{9}
```

where $2^{B_0}$ bounds the number of deterministic prover strategies under consideration and $B_0\ge0$. These strategies are functions of message histories, with the oracle itself fixed. For every particular yes instance a deterministic strategy attaining at least $c$ exists. A classical-message strategy, even one implemented quantumly, gives conditional response probabilities at each transcript. The verifier's private tape conditioned on the transcript has weights proportional to verifier consistency alone, since the prover sees only the messages. Sampling a response table in advance therefore realizes a mixture of deterministic strategies. The chosen table may depend arbitrarily on the instance.

In an analysis experiment, run each fixed strategy on the **same** random yes pair $T_0$ times, resetting it and using fresh independent verifier tapes. Use the same list of tapes across strategies. These repetitions are for the lower bound only. Within one strategy's experiment expose $K,J,\lambda$ to the analyst and then reveal coset signs only as queried. Conditional on the past of that experiment, untouched signs are still independent.

Record every within-run match, meaning a pair of queries on opposite sides with the same label, in either time order. Give it the augmented vector

```math
                      (x+K,1)\in(V/K)\oplus\mathbb F_2.
```

Let $r_i$ be the dimension spanned by these vectors through run $i$, with $r_0=0$. Define $Y_i=1$ for acceptance in run $i$ with $`r_{i-1}<m`$ and $`r_i=r_{i-1}`$, and zero otherwise. We claim

```math
             \mathbb E[Y_i\mid\text{past}]\le s+\eta.        \tag{10}
```

If $`r_{i-1}<m`$, the old span contains at most $M/4$ vectors with last coordinate one (zero for the zero span). Put the corresponding labels and every previously touched label into a set $E$, then pad it deterministically to exactly $M/2$ labels. This is possible by (9). Consider a fresh completion of the signs given the past. In the comparison experiment keep $f$ and flip $`g_*`$ on every label outside $E$. This gives $\Phi=0$ exactly. The completed $f$ satisfies (4) except with conditional probability at most $\eta$ by (5). Therefore the fixed strategy accepts in this comparison with probability at most $s+\eta$.

To couple the two experiments, use the same fresh verifier tape. On a previously untouched label outside $E$, couple the fresh sign identically if the first query is to $f$, and oppositely if it is to $g$. This preserves independent fair signs in each marginal, because the side is determined before the first answer on that label. On $E$ couple identically. Answers agree until a label outside $E$ is queried on both sides in this run. Such a match increases rank. Thus acceptance in the comparison occurs on every coupled outcome counted by $Y_i$, proving (10). If the rank was already at least $m$, the indicator is zero.

By concentration and (9), the probability that **any** fixed strategy has mean $Y_i$ above $s+\delta/2$ is at most $`2^{B_0}e^{-T_0\delta^2/8}\le1/16`$. On each separated yes pair, the strategy attaining $c$ has empirical acceptance at least $c-\delta/4$ except with probability at most $1/16$. Including (5), with probability at least $1/2$ both conclusions hold for a successful strategy. If its rank never reached $m$, at most $m$ acceptances could be omitted from its $Y_i$ count, and $m/T_0\le\delta/8$ when $B_0=m^2$. This would contradict the two conclusions. Hence for $B_0=m^2$,

```math
   \Pr[\text{some strategy reaches rank at least }m]\ge1/2.   \tag{11}
```

For the interactive bound we will also use a variant. The same concentration argument, with $Y_i$ instead indicating acceptance **without any within-run match**, works for every $B_0$ satisfying (9). Here simply include all old labels in $E$, with no span requirement. It follows that with probability at least $1/2$ some strategy has within-run matches on at least a $\delta/4$ fraction of runs.

## 6. Counting adaptive transcripts for one message

We prove the needed quantitative lemma. For any fixed randomized classical query procedure with $Q$ total sign queries to the random yes pair, the probability that the augmented vectors of all matches among its queries span dimension at least $m$ is at most

```math
       16(m+1)(Q^2+1)^{4m+1}\,2^{-m(m+1)/2}.                \tag{12}
```

It is harmless to count matches across different runs as well. No time bound is used.

Fix the procedure's coins and a sequence of independent fair signs used in order as the **first answer** on each new label. The fresh sign tape may be chosen independently of the random geometry, since the sign at first contact is uniform even after including its deterministic factor. We count records that determine a query path given these fixed tapes.

As queries arrive, compare each to all earlier queries in order. For a same-side collision the difference on the first side is some $a\in K$, or on the second side some $b\in W$. Maintain paired lists $`(a_j,b_j=J(a_j),\lambda_j=\lambda(a_j))`$, with first and second spans $A,B$. A difference in the relevant span is already known to collide. Whenever a new collision is outside that span, record its pair of query indices and the **other** vector of the pair and the constant bit. Append the new pair. Both lists remain independent, so there are $t\le m$ such events. At the $j$-th event the other vector has at most $2^{2m-j}$ possibilities, since it is perpendicular to the $j$ independent vectors on the given side, including the new one. This holds in either direction.

For a cross comparison use the ambient vector $(x,y,1)$. All successful comparisons lie in the linear space

```math
 \{(x,y,d):\ a\cdot y=J(a)\cdot x+d\lambda(a)\text{ for all }a\in K\},
```

of dimension $3m+1$ (there are $m$ independent equations). Record the indices of a successful comparison just when it enlarges the span of earlier successful cross vectors. There are at most $3m+1$ such records.

To replay, a same-side comparison succeeds exactly when its difference is already in the known span or its index pair is recorded at that step. A cross comparison succeeds exactly when its ambient vector is in the accumulated cross span or the index pair is recorded. On a known same-side collision the sign ratio is computed by (2) or its dual, using linear combinations of paired lists. On a match it is $\chi(x\cdot y)$. Thus a previous answer fixes the new one on any collision, and otherwise the next fresh tape sign is used. In particular, the address and given side at a partner record are determined before that partner is read, so the per-event bounds on available partners multiply. This proves replay by induction, including when later queries depend on earlier answers. Inconsistent records can be discarded. For fixed $t$, ordered index lists and the partner data give at most

```math
         (Q^2+1)^{4m+1}\ 2^{\sum_{j=1}^t(2m-j+1)}            \tag{13}
```

records, padding unused slots by a dummy index.

For each replayed path the actual geometry must satisfy $A\subseteq K\subseteq B^\perp$. The probability is at most

```math
 \frac{G(2m-2t,m-t)}{G(2m,m)}
 \le 4\,2^{-2mt+t^2}.
```

Here $G(N,d)$ counts the $d$-subspaces of $\mathbb F_2^N$. The admissible choices of $K$ correspond to $(m-t)$-subspaces of $B^\perp/A$. Dividing the count of ordered independent lists by the count of ordered bases gives $G(N,d)=\prod_{i=0}^{d-1}(2^N-2^i)/(2^d-2^i)$. This gives
$`2^{d(N-d)}\le G(N,d)\le4\,2^{d(N-d)}`$, since
$\prod_{i=1}^d(1-2^{-i})\ge1/4$ by separating the first factor and bounding the remaining product below by $1-\sum_{i=2}^d2^{-i}$.

For each surviving $K$, view the hidden data as the linear map

```math
 F:(V/K)\oplus\mathbb F_2\longrightarrow K^*,\qquad
 F(x+K,d)(a)=J(a)\cdot x+d\lambda(a).
```

It is a uniform binary $m\times(m+1)$ matrix conditioned on its first $m$ columns being invertible, an event of probability at least $1/4$. This follows from the perfect pairing between $K^\perp$ and $V/K$. The paired lists and bits specify $t$ whole independent rows in a basis extending the $a_j$'s. The cross records specify the values of $F$ on the corresponding augmented vectors, namely $y|_K$ under the dot pairing. For rank at least $m$, at least $m$ independent inputs are fixed this way, since projection of the recorded cross span contains every matching augmented vector. If their rank is smaller for this $K$, discard it. The remaining $m-t$ rows must each satisfy at least $m$ independent equations. Thus the conditional probability of satisfying the record and rank requirement is at most

```math
                  4\,2^{-t(m+1)-(m-t)m}.
```

The record is fixed before applying these probability bounds. This avoids conditioning the hidden geometry on the failures of earlier adaptive queries.

Multiplication with (13) yields a power of two with exponent

```math
   \sum_{j=1}^t(2m-j+1)-2mt+t^2-t(m+1)-(m-t)m
        =-m^2+t(t-1)/2\le-m(m+1)/2 .
```

Summing over $t$ proves (12), uniformly in the fixed tapes.

For $b\le m^2$ proof bits, use (9) with $B_0=m^2$, $Q=qT_0$. Run the fixed-proof verifier $T_0$ times and apply (12) and a union bound over $2^b$ proofs to (11). The resulting finite bound is

```math
 b\ge \tfrac12 m(m+1)-(4m+1)\log_2(Q^2+1)-\log_2(32(m+1)).     \tag{14}
```

For $`b>m^2`$ this bound already holds. Polynomial $q,\delta^{-1}$ satisfy (9) for all sufficiently large $m$ and give part 2 for $\beta\ge0$. Both functions in the Section 5 comparison instances are bent. Indeed flipping on whole matched cosets just changes corresponding coset signs in the inverse transform. The proof uses $\Phi=0$ no instances and gives no one-message lower bound for a promise allowing **only** $\Phi=-1$ on the no side.

## 7. A lower bound with interaction

Let $p,v$ be total prover and verifier bits. There are at most $2^{p2^v}$ deterministic response tables, as one can tabulate each outgoing prover bit for every prefix of verifier bits of the appropriate length. Earlier prover bits are already determined. Take $B_0=p2^v$. For $\eta\le\delta/4$ we obtain the alternative

```math
   q\left\lceil 8(p2^v+4)/\delta^2\right\rceil>M/8
   \quad\text{or}\quad
   2^p\binom q2/M\ge\delta/8 .                               \tag{15}
```

Indeed, if the first inequality fails, the last conclusion of Section 5 gives an expected fraction of at least $\delta/8$ of verifier tapes on which **some** prover bit string produces a match.

For one such trial, fix the tape and force any one of the $2^p$ possible strings of answers in order. Before the first collision of distinct addresses the answers are independent fair signs, reusing answers on exact repeats. Run first with a table of independent bits per tagged address, independent of the geometry. Couple to the true distribution through the first collision by assigning each new label the sign required for that first answer. Two distinct same-side addresses collide with probability $(M-1)/(M^2-1)=1/(M+1)$ by uniformity of $K$ or $W$. Opposite-side addresses match with probability $1/M$ by uniformity of $\lambda$. The union bound on the independent-table path gives collision probability at most $\binom q2/M$. This bounds match probability as well. The union over prover bit strings proves (15). In the first alternative, either $p\ge m$ already or $2^v$ is at least $2^m$ divided by a polynomial for polynomial $q,\delta^{-1}$ and sufficiently large $m$. The second directly implies $p\ge m-O(\log m)$ in that regime. This proves part 3.

## 8. Exact levels $+1/2$ and $-1/2$

Take $m\ge3$. Use the narrower promise's condition on $f$ on both sides, replacing the two correlation conditions with $\Phi=+1/2$ for yes and $\Phi=-1/2$ for no. These are the levels of the [Oral–Podder separation](https://arxiv.org/abs/2611.12746), here with a substantive extra promise. The one-message upper bound already applies.

**Four messages.** For a given $x$ let $k_x$ be the number of actual matches that pass the sign test. The first hash hits such a match with probability at least

```math
 k_x/(2M)-\binom{k_x}2/(2M)^2\ge 3k_x/(8M).
```

The honest prover need not search exponentially many solutions for a sign check. It solves the linear constraints and **samples uniformly** from the affine solution set when nonempty, by independent fair coefficients in a kernel basis. To account for other hits in the matching coset, give each hit weight $1/j$ when there are $j\ge1$ hits. Since $1/j\ge1-(j-1)/2$, each good point contributes at least

```math
             1/(2M)-(M-1)/(2(2M)^2)\ge 3/(8M)
```

in expectation, by pairwise independence. This weighted argument gives the stated success lower bound for the actual sampler.

Now $\mathbb E k_x=3M/4$ on yes, so the first success probability is at least $9/32$. On no the union bound gives at most $1/8$ for a valid first success. Use the same second test and change the outer threshold from 40 to 26. The two bounds are

```math
 B(128,26,441/1600)\ge3/4,\qquad B(128,26,57/400)\le1/4,
```

using $(9/32)(49/50)$ and $1/8+(7/8)/50$, respectively. The same recovery allowance applies.

**Lower bounds.** Fix a deterministic choice of two independent $`d_1,d_2\in K`$, for example the first two vectors in an echelon basis. In the yes distribution replace $`g_*`$ by

```math
 g(y)=\sigma(y)g_*(y),\qquad \sigma(y)=\chi((d_1\cdot y)(d_2\cdot y)).
```

The multiplier is constant per label, positive on exactly $3M/4$ labels, so the level is exactly $+1/2$. Same-side ratios are unchanged. On a match the ratio acquires the factor $\sigma(y)$.

In Section 5 stop at rank $m-1$. Below that rank at most $M/8$ labels are in the old augmented span. Include these and all previously touched labels in $E$, giving at most $M/4$ labels. Choose a comparison multiplier equal to $\sigma$ on $E$ and positive on exactly $M/4$ labels overall. This is possible by filling the required positive count from outside $E$. The level is now exactly $-1/2$. When a new label is first touched on the second side, adjust the coupled fresh sign by the ratio of the two multipliers on that label. All steps of the comparison and concentration proof go through. The no-match argument for (15) also goes through, as all new labels have independent fair first answers.

For replay in Section 6, include $`d_1,d_2`$ as $4m$ additional bits in the record. Ignore the restriction they impose on $K$ when bounding the probability of a particular record. With $m-1$ required independent augmented inputs, the exponent before the extra record bits becomes

```math
          -m^2+t(t-1)/2+(m-t)\ \le\ -m(m+1)/2.
```

Indeed this is convex in $t$ and the inequality holds at $0,m$ for $m\ge3$. Thus (14) loses at most $4m$ bits and the leading constant persists. Both lower bounds work even if both functions must be bent, since the multiplier only changes signs on whole cosets.

Finally for the broad promise with $\beta\ge-1/2$ and any allowed $\alpha$, take $\sigma=1$ in this argument on yes, giving $\Phi=1$. The comparison at $-1/2$ and the rank $m-1$ argument are unchanged and the extra record bits are unnecessary. This proves part 2 for these thresholds.

## 9. Threshold tradeoffs

**Adjusting the four-message protocol.** Assume (4) and the representation (2) on both sides, now for general $\alpha,\beta$. Set $u=(1+\alpha)/2,\ v=(1+\beta)/2$. Let $\tau=2^{-k}$ be the largest power of two at most $\Delta/4$, and let $\theta=\tau\Delta/8$. In the first hash use $m+k$ output rows. Each point now hits with probability $\tau/M$. The uniform solution sampler of Section 8 gives probability at least $\tau u(1-\tau/2)$ on yes for a valid first success. Indeed each good point contributes at least $\tau/M-(M-1)(\tau/M)^2/2$. On no, existence of a valid first success has probability at most $\tau v$.

Choose the least positive integer $l$ with $2^{-l}\le\theta$. Use $256l$ inner trials with the original $m+1$ hash rows and require $80l$ successes. The honest inner probability lower bound and the nonmatch upper bound are separated from the cutoff fraction $5/16$ by at least $1/20$, in the appropriate directions, since $`(3/4)^{24}<1/100`$. Thus the inner error in each direction is at most $\exp(-2\cdot256l/400)\le\theta$. Conditional on successful recovery on yes, the outer success lower bound is $p_+=\tau u(1-\tau/2)-\theta$. On no the domination argument gives upper bound $p_-=\tau v+\theta$. Hence

```math
       p_+-p_-\ge\tau(\Delta/2-\tau/2)-2\theta\ge\theta.
```

Use $\lceil12/\theta^2\rceil$ parallel outer trials and the midpoint threshold. Each outer tail is at most $e^{-6}$, and the honest prover additionally risks at most $1/64$ for recovery. This costs $O(m\Delta^{-4}\log(4/\Delta))$ communicated bits and $O(\Delta^{-4}\log(4/\Delta))$ verifier queries since $`\tau>\Delta/8`$. Only linear equations and rational comparisons are needed. For fixed thresholds this is still linear communication with constant queries.

**Almost maximally negative no instances.** In the one-message counting argument take

```math
        r=\lceil(m+1)/2\rceil,\qquad Q=qT_0\le2^{r-2},\qquad m\ge3.
```

Use rank target $r$, retaining (9) with $B_0=m^2$. Below target at most $2^{r-2}$ labels lie in the old augmented span. Together with previous queries we need to protect at most $2^{r-1}$ labels. In the broad promise use the original yes pair and keep exactly that many positive labels in the comparison by padding. The comparison level is $-1+2^{r-m}$. Thus (14) applies whenever $\beta\ge-1+2^{r-m}$, since with $r$ independent augmented inputs the exponent becomes

```math
              -mt+t(t-1)/2-(m-t)r\le-m(m+1)/2.
```

This again follows from convexity and the endpoints. The additional size condition holds eventually for polynomial $q,\delta^{-1}$. At $\beta=-1$ the comparison has no room for protected labels and the lower bound is left open here.

**Exact dyadic levels.** Fix $`-1<\beta<\alpha\le1`$ with $u,v$ dyadic and require (2) and (4) on both sides. Take yes level exactly $\alpha$ and no level exactly $\beta$. Choose a constant $j$ with $2^ju,2^jv$ integral. For sufficiently large $m$, use $j$ fixed echelon basis vectors of $K$ as the linear forms on $y$ in Section 8. Set the multiplier positive on the first $2^ju$ values in binary order and negative elsewhere. The forms take every value equally often on the labels. The comparison must have exactly $Mv$ positives. The protected set has size at most $2^{r-1}\le M\min(v,1-v)$ for large $m$, so both protected signs can be kept and the remaining count filled arbitrarily. The replay cost increases by only $2mj$ bits. This proves the same one-message leading term.

For (15) with exact dyadic levels, use the no-match comparison and protect only previously touched labels. Replace $M/8$ in the first alternative by $M\min(1/8,v,1-v)$, which suffices for the same padding and conditional concentration. The collision bound is unchanged since each label still has a fair first answer. The linear communication lower bound follows for fixed levels, matching the order of the four-message upper bound.

## 10. Relation to existing results and limitations

* [IQOQI Problem 45](https://oqp.iqoqi.oeaw.ac.at/single-prover-interactive-proofs-for-quantum-computations/) and [PC-246](https://openrsi.foundation/openrsi-physics/commons/p/PC-000246/) require an efficient honest prover for **all** BQP problems. Generic interactive proof containment alone does not supply that efficiency. [Aharonov, Ben-Or and Eban](https://arxiv.org/abs/0810.5375) use a small quantum verifier component. [Mahadev](https://arxiv.org/abs/1804.01082) gives classical verification with computational soundness under a hardness assumption. [Interactive proofs with efficient quantum prover for oracle problems](https://arxiv.org/abs/2612.18407) includes Forrelation with quantum capability at the verifier. Here all verifier operations and messages are classical.
* [Aaronson and Ambainis](https://arxiv.org/abs/1411.5729) study the query gap for Forrelation. The hidden linear coordinates, the bent pair at completeness one, and the basic collision obstacle here come from [Girish and Servedio](https://arxiv.org/abs/2508.02514). Their randomized-query lower bound for extremal Forrelation is for deciding the sign without a proof. [Canonne, Chen and Mestre](https://arxiv.org/abs/2602.07503) use a more general construction with an arbitrary coset permutation for a strong nonadaptive bound. Our efficient direction recovery uses **linear** derivative slopes and does not establish an efficient prover for that arbitrary permutation family. [Quantum Proofs of Proximity](https://arxiv.org/abs/2105.03697), Section 4, uses a different Forrelation property, with low absolute correlation on the accepting side. [Gur, Liu and Rothblum](https://doi.org/10.1007/s00037-021-00212-3) already separate MA and AM proofs of proximity for other properties. Our comparison concerns this particular one-message versus four-message verification problem. It does not establish a four-message minimum.
* The sampling step is related to stabilizer learning by [Grewal, Iyer, Kretschmer and Liang](https://arxiv.org/abs/2305.13409) and their [Bell difference sampling analysis](https://arxiv.org/abs/2304.13915). The hash test uses the set-size principle of [Goldwasser and Sipser](https://doi.org/10.1145/12130.12137). The specific steps here are extracting a mutually orthogonal pair of direction lists from possibly excess symmetries, encoding successive directions using the verifier's learned partners, penalizing discarded Fourier mass, and testing a claimed match through the factor-two drop in admissible derivatives. The lower bound charges accepting repetitions to growing spans and counts the new information in adaptive collisions, including the cost of their partner vectors.
* [Mantri](https://arxiv.org/abs/2610.37635) obtains an efficient-prover classical protocol beyond PH relative to an oracle by recursive code checks. Our theorem makes no such hierarchy claim. [Bouland et al.](https://arxiv.org/abs/2609.25680) prove a general Forrelation-based oracle obstruction even with unrestricted provers, and [Oral and Podder](https://arxiv.org/abs/2611.12746) give an exact quantum separation using levels $\pm1/2$. The structure on our yes instances changes the promise. The protocol does not resolve unrestricted Forrelation, arbitrary extremal bent pairs, or PC-246 in full.

## 11. Reproduction

Run in this directory with Python 3.10 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B verify_all.py
```

The captured output is included alongside the verifier. For example, with $m=4096$, $q=m^2$, and $\delta=1/3$, rounding each logarithm in (14) up to an integer still certifies at least 6,604,673 bits for the original narrower promise. The program uses the standard library and integer or rational arithmetic. Its finite tests check the transform identities, sampling, compressed decoding, the score on arbitrary small tables, hashing, binomial bounds, the comparison coupling and the geometry count, with intentionally false controls. The asymptotic conclusions rest on the proofs above. The checks are finite and the argument has not been formalized in Lean.
