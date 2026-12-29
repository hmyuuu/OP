# Dense permutation tuples fool bounded-depth quantum queries

**PC-11612 · Full Solution**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement

Let $D$ be a law on $\prod_{i=1}^r S_{N_i}$, $N_i\ge 1$, and let $U$ be uniform on that product. A partial matching $H$ specifies $s_i$ pairwise disjoint input-output edges in component $i$. Write $[H]$ for its cylinder. We use the hypothesis

$$
 D[H]\le U[H]^{1-\delta},\qquad
 U[H]=\prod_i (N_i)_{s_i}^{-1},\qquad 0\le\delta\le1. \tag{1}
$$

This follows by taking the specified input endpoints in the forward min-entropy hypothesis. Reading the same edges backwards proves the inverse condition too. In particular, any *realized* consistent list of mixed forward and inverse answers specifies one such cylinder, counting each edge once.

**Theorem.** For reversible evaluation in either direction, let $a(W)$ be the acceptance probability of an algorithm with at most $T$ calls in at most $d$ parallel layers. Put $n=\sum_i N_i$, $M=2n$, $L=1+\lceil\log_2 M\rceil$. For $d,T\ge1$ put $Q=dT$, let $p$ be the smallest power of two at least $\max(4,\lceil\log_2(MQ)\rceil)$, and put $C=32pQ^2$. Then

$$
 \left|\mathbb E_D a-\mathbb E_U a\right|
 \le \min\left\{1,\;
 40LdQ\, C^d(1+10QL)^{d-1}(L\delta)^{1/4}\right\}. \tag{2}
$$

With zero calls or zero layers the difference is zero. Since $L=O(1+\log r+\max_i\log N_i)$ and $p=O(L+\log(2Q))$, (2) gives the requested polynomial for each fixed $r,d$. Section 8 gives a shorter one-layer proof with a better bound.

### Proof idea

We interpolate between $U$ and $D$ by exposing edges in stages. At scale $K$, all unexposed addresses have conditional mean query probability at most $1/K$ per slot under $D$. The next stage changes only $O(QK\sqrt{L\delta})$ addresses in expectation. The changed set can depend on the entire oracle, so multiplying this count by a maximum of *mean* probabilities would be invalid.

Two facts overcome this. First, under uniform completion a transposition estimate bounds a high moment of the *realized* maximum query amplitude, provided the mean probabilities are small. Second, the means used for exposure are under $D$, whereas the moment estimate needs uniform completion. We disable the exceptional addresses separately at each layer of an auxiliary circuit. Their cost is controlled by comparing the two pre-query states using only earlier layers, summed over the remaining stages. This order of induction avoids any assumption that the unexposed law remains dense after conditioning.

## 2. Query model and notation

Each component has a left and a right copy of its domain. An address is a labeled vertex on either side, asking for its partner. Thus there are $M$ addresses. We allow coherent superpositions of components, directions and a null call. A call preserves the address and performs a unitary on the answer register determined by the partner, as for XOR evaluation. Parallel slots have disjoint query registers. Purify the initial state and defer measurements, retaining classical controls coherently. Padding each layer to at most $T$ slots with controlled null calls suffices even for branch-dependent schedules. There are at most $Q$ slots. We include all oracle-independent work between layers in fixed unitaries. The algorithm may depend on $D$ but its initial state and fixed gates are independent of the sampled tuple.

Write $\psi_\ell(W)$ for the unit vector before layer $\ell$ on oracle $W$, and $\psi_{d+1}$ for the final state. For slot $s$ in layer $\ell$, let $P_{\ell s,v}$ project onto address $v$ and write

$$
 w_{\ell s,v}(W)=\|P_{\ell s,v}\psi_\ell(W)\|^2.
$$

The sum over $v$ is at most one for each slot. For respective address sets in the slots of a layer, let $P$ denote the projector that at least one slot hits its set. Its squared norm on any vector is bounded by the sum of the individual squared projection norms. For two layer unitaries $B,B'$ differing only on those addresses, the evaluation model gives

$$
 B-B'=P(B-B')P,\qquad \|(B-B')u\|\le 2\|Pu\|. \tag{3}
$$

Here $B,B'$ denote just the oracle gates. The same holds with any fixed addresses disabled (identity in place of the call). Throughout, $\|\cdot\|$ is Hilbert norm and $\|X\|_q=(\mathbb E\|X\|^q)^{1/q}$ for random vectors or scalars, with the probability law specified by context.

Set $\epsilon=L\delta$. For $\epsilon\ge1$ the bound is immediate. For $\epsilon\le M^{-2}$, (1) on full tuples gives $D(W)/U(W)\le e^{n\epsilon}$ since $\ln N_i\le L$. Consequently total variation is at most $1-e^{-n\epsilon}\le n\epsilon\le\sqrt\epsilon$, sufficient also at $\epsilon=0$. In the main proof assume

$$
 M^{-2}<\epsilon<1. \tag{4}
$$

## 3. An exposure tree and its coupling

A deterministic rule on the answers so far selects an unmatched vertex and learns its partner. It may choose either side in any component. An unmatched vertex here means one whose edge has yet to be recorded, even if it is forced. At any transcript $H$ the event of reaching that transcript is its cylinder, since all decisions were determined by the earlier answers. We record the order as part of the transcript. Under $U$ the remaining matchings are independent uniform bijections between the remaining sets.

**Entropy accounting.** Work first with answers from $D$. At each internal node let $\mu_H$ be the conditional next-partner law under $D$ and $\nu_H$ the uniform law on the remaining opposite vertices in its component. Let $\kappa_H=\mathrm{KL}(\mu_H\|\nu_H)$ in nats and $v_H=\mathrm{TV}(\mu_H,\nu_H)$. For any stopping rule on the transcript, with $\tau$ the number of recorded edges,

$$
 \mathbb E\sum_{H\text{ before stop}}\kappa_H
 =\mathbb E\ln\frac{D[H_{\rm stop}]}{U[H_{\rm stop}]}
 \le\epsilon\,\mathbb E\tau . \tag{5}
$$

Indeed, the product of successive probability ratios is the stopped likelihood ratio, and conditional expectation of each log increment is $\kappa_H$. Equation (1) gives the pointwise upper bound $\delta\sum_i\ln (N_i)_{s_i}\le\epsilon\tau$. Zero-probability branches under $D$ may use any deterministic continuation. All stopping times are bounded by $n$ exposures. We use $v_H^2\le\kappa_H/2$ (Pinsker). For completeness, grouping outcomes where $\mu_H\ge\nu_H$ and their complement decreases KL by the log-sum inequality. Binary KL as a function of its first probability has minimum zero at the second and second derivative at least four. This gives the stated bound by continuity.

**Coupling.** Start with a live uniform tuple. At each node, read the partner $X$ in the live tuple. Draw $Y$ by a maximal coupling of $X\sim\nu_H$ and $Y\sim\mu_H$, using only $H,X$ and fresh randomness. Such a coupling puts the pointwise minimum on the diagonal and pairs the residual masses independently after normalization. Record $Y$. If $X\ne Y$, interchange the two opposite endpoints $X,Y$ in the live matching, so the chosen vertex now has partner $Y$.

Conditional on $H,X,Y$, the matching before the interchange is uniform among completions with partner $X$. The interchange bijects this fiber onto the one with partner $Y$ and leaves all older edges intact. Thus conditional on the enlarged transcript the new live tuple is again a uniform completion. The recorded answers have the law from $D$. This proves the invariant by induction, also at transcript stopping times. Only the recorded answers enter the tree, never unrecorded values of the live tuple. Each mismatch changes exactly four directed addresses, all previously unexposed, and has conditional probability $v_H$.

**Choice of stages.** At $H$ compute $\mathbb E_D[w_{\ell s,v}\mid H]$ for the original circuit for every slot and unmatched $v$. These are mathematical quantities, with no computational efficiency requirement. Put $K_j=2^j$ for $0\le j<L$. Start with $F_0$ empty. For $j<L-1$ continue from $F_j$ exposing any unmatched vertex with some such mean $>1/(2K_j)$ until none exists, breaking ties deterministically. This gives $F_{j+1}$. In the last stage expose all remaining edges in a fixed order, giving $F_L$. Write $W_j$ for the live tuple at $F_j$, and $Z=W_L$. Then $W_0\sim U$, $Z\sim D$, and at each $j<L$,

$$
 \begin{split}
 W_j\mid F_j &\sim U(\cdot\mid F_j),\qquad
 Z\mid F_j \sim D(\cdot\mid F_j),\\
 \mathbb E[w_{\ell s,v}(Z)\mid F_j]&\le 1/K_j
 \quad(v\text{ unmatched at } F_j).
 \end{split} \tag{6}
$$

The initial threshold is one. In the conditional laws, $F_j$ denotes only the recorded transcript, including the stage, and the remaining steps of the tree use the coupled construction just proved.

For $K=K_j$, the expected **cumulative** number of exposures through $F_{j+1}$ is at most $2QK$. For a nonfinal stage, charge each exposure so far to one witnessing slot and the chosen vertex. Its conditional mean weight at that step exceeds $1/(2K)$, including charges at earlier, stricter thresholds. The corresponding actual weights on $Z$ sum to at most $Q$ on every path since no vertex is chosen twice. Taking expectations by conditioning at each visited node proves the claim. At the final stage $n\le K_{L-1}$ suffices.

Let $\Delta_j$ be the set of directed addresses on which $W_j,W_{j+1}$ differ. It is contained in the unmatched vertices of $F_j$. By (5), Pinsker and Cauchy-Schwarz over paths and steps through $F_{j+1}$,

$$
 \mathbb E|\Delta_j|
 \le 4\,\mathbb E\sum_{H\text{ before }F_{j+1}}v_H
 \le 4\sqrt{(2QK)(2QK\epsilon)/2}
 \le 6QK\sqrt\epsilon . \tag{7}
$$

Using the cumulative bound avoids claiming small conditional KL within an individual stage.

## 4. A moment inequality for uniform completions

Fix a transcript. Denote the residual component sizes by $m_i$. In each component interchange the partners of an unordered pair of remaining left vertices, writing $W^\sigma$ for the result and $\lambda_\sigma=1/m_i$. There are no terms when $m_i<2$. For a real function define

$$
 G_f(W)^2=\sum_\sigma\lambda_\sigma(f(W)-f(W^\sigma))_+^2 .
$$

All expectations in this section use independent uniform completions. We prove, for $f\ge0$ and dyadic integer $p\ge2$,

$$
 \|f\|_p\le\|f\|_2+p\|G_f\|_p . \tag{8}
$$

First, for one component of size $m$,

$$
 \mathrm{Var}(g)\le \frac1m\sum_{a<b}\mathbb E(g(W)-g(W^{ab}))^2 .
$$

The case $m=1$ is trivial. Condition on the partner of vertex $a$ and then average this variance decomposition over $a$. The conditional variance term uses induction on the other $m-1$ vertices, giving coefficient $(m-2)/(m(m-1))$ per pair. For the variance of the conditional mean, take an independent uniform target partner by swapping $a$ with a uniformly chosen vertex $b$, including $a$. Given the old and new partners, the old and new matchings are each uniform in their respective fibers. Indeed, the probability of the target given any old matching is $1/m$ and the fiber map is bijective. Jensen's inequality thus bounds this term for fixed $a$ by $(2m)^{-1}\sum_b\mathbb E(g(W)-g(W^{ab}))^2$. Averaging gives another $1/m^2$ per pair. The sum of coefficients is at most $1/m$.

For independent components the variance is bounded by the sum of the expected one-component conditional variances with all others fixed. This follows by exposing components in order, adding the variances of the conditional-mean martingale increments, and using Jensen over the as yet unseen components. By transposition symmetry we obtain $\mathrm{Var}(g)\le 2\mathbb E G_g^2$.

Apply this to $g=f^{q/2}$ for $q=4,8,\ldots,p$. The positive difference is bounded by $(q/2) f(W)^{q/2-1}(f(W)-f(W^\sigma))_+$. Hölder gives

$$
 \|f\|_q^q-\|f\|_{q/2}^q
 \le (q^2/2)\,\|f\|_q^{q-2}\|G_f\|_q^2.
$$

For $a\ge b\ge0$, $a^q-b^q\ge a^{q-2}(a^2-b^2)$. Divide when $a=\|f\|_q>0$ and use $\|G_f\|_q\le\|G_f\|_p$. Summing the resulting bounds for differences of squared norms gives $\|f\|_p^2\le\|f\|_2^2+p^2\|G_f\|_p^2$ since $\sum_{q=4,8,\ldots,p}q^2/2\le p^2$. This implies (8).

## 5. Realized address amplitudes under uniform completion

Fix the transcript again. Consider any circuit with fixed masks, possibly different for every slot, disabling some unmatched addresses. Call an address *active* for a slot if it is unmatched and unmasked there. The matched addresses still receive their prescribed answers. Use $\phi_\ell(W)$ for this circuit's pre-layer states. Let $R_\ell(W)$ be the maximum of $\|P_{hs,v}\phi_h(W)\|$ over all active slot-address pairs in layers $h\le\ell$, with empty maximum zero.

Suppose for every active pair in every layer that

$$
 \mathbb E\|P_{\ell s,v}\phi_\ell(W)\|^2\le 4/K. \tag{9}
$$

Then under uniform completion

$$
 \|R_\ell\|_p\le C^\ell/\sqrt K. \tag{10}
$$

**Gradient estimate.** Fix a single $f(W)=\|P_{\ell s,v}\phi_\ell(W)\|$ and a base matching $W$. For a transposition $\sigma$ write $W'=W^\sigma$. Denote by $P_h^\sigma$ the union projector for active addresses among the four changed vertices in layer $h$. If $t_h$ is the number of slots in that layer and $R=R_{\ell-1}(W)$, then for $h<\ell$,

$$
 \|P_h^\sigma\phi_h(W)\|\le 2\sqrt{t_h}R,\qquad
 \|\phi_h(W')-\phi_h(W)\|\le 4\sum_{i<h}\sqrt{t_i}R\le 4QR.
$$

The second inequality telescopes the earlier gates with the prefix evaluated at $W$, using (3). Hence $\|P_h^\sigma\phi_h(W')\|\le 6QR$.

If $f(W)>0$, let $u=P_{\ell s,v}\phi_\ell(W)/f(W)$. The positive part of $f(W)-f(W')$ is at most $|\langle u,\phi_\ell(W)-\phi_\ell(W')\rangle|$. Now telescope with **suffix** at $W$ and prefix at $W'$. Propagate $u$ backwards through the suffix at $W$ to just after each earlier oracle layer $h$, obtaining unit vectors $b_h(W)$ independent of $\sigma$. By (3),

$$
 (f(W)-f(W'))_+
 \le 12 QR \sum_{h<\ell}\|P_h^\sigma b_h(W)\|.
$$

For $f(W)=0$ the left side vanishes. For any fixed unit vector $b$ at layer $h$,

$$
 \sum_\sigma\lambda_\sigma\|P_h^\sigma b\|^2\le t_h . \tag{11}
$$

Indeed a left vertex belongs to $m_i-1$ transpositions in its component. The same count holds for a right vertex by following its mate at $W$. The total coefficient for each address is at most one. Sum over slots by the union bound. Cauchy-Schwarz over earlier layers and (11) give

$$
 G_f(W)\le 12Q^2 R_{\ell-1}(W), \tag{12}
$$

since the number of layers and the sum of the $t_h$ are each at most $Q$. This backward projection is important. Summing the separate state-distance bounds over all transpositions would lose a factor depending on the domain size.

Apply (8), (9) and (12) to each eligible pair in layers through $\ell$, then bound the $p$-th power of their maximum by the sum of their $p$-th powers. Since $(MQ)^{1/p}\le2$,

$$
 \|R_\ell\|_p\le 4/\sqrt K+24pQ^2\|R_{\ell-1}\|_p.
$$

Induction from $R_0=0$ proves (10).

## 6. Masks and the cost of a stage

For each $j<L$ and each realized $F_j$ build the auxiliary circuit of Section 5 sequentially, with $K=K_j$. Write $\phi_{j,\ell}$ for its pre-layer state. Once all earlier masks are fixed, mask in slot $s$ of layer $\ell$ the set

$$
 S_{j,\ell s}=\{v\text{ unmatched at }F_j:
 \mathbb E[\|P_{\ell s,v}\phi_{j,\ell}(W_j)\|^2\mid F_j]>4/K\}.
$$

The current masks do not influence the pre-layer state. These sets depend only on $F_j$. Thus (9) holds conditionally by construction and (6). Write $P^S_{j,\ell}$ for the union projector onto these slot-specific sets and $P^\Delta_{j,\ell}$ for the union projector onto $\Delta_j$ in any slot. Write $P^{\rm act}_{j,\ell}$ for the union projector onto $\Delta_j\setminus S_{j,\ell s}$ in the respective slots.

First bound the active part on the auxiliary circuit. The conditional bound (10) also holds unconditionally for this random choice of transcript and its corresponding $R_\ell$. Pointwise the squared projection norm is at most $Q|\Delta_j| R_\ell^2$. Hölder, $|\Delta_j|\le M$, and (7) give

$$
\begin{aligned}
 \|P^{\rm act}_{j,\ell}\phi_{j,\ell}(W_j)\|_2
 &\le \sqrt Q\,\|R_\ell\|_p\, M^{1/p}
       (\mathbb E|\Delta_j|)^{1/2-1/p}\\
 &\le 2\sqrt Q\, C^\ell K^{-1/2}
       (6QK\sqrt\epsilon)^{1/2-1/p}\\
 &\le A,\qquad A=10 Q C^d\epsilon^{1/4}.
\end{aligned} \tag{13}
$$

For the first step use $\||\Delta_j|\|_{p/(p-2)}\le M^{2/p}(\mathbb E|\Delta_j|)^{1-2/p}$. In the last step $\epsilon^{-1/(2p)}\le M^{1/p}\le2$ by (4), $(6QK)^{-1/p}\le1$ and $4\sqrt6<10$. No independence between the changed set and the state is used.

It remains to pay for masking. The following quantities are unconditional root mean squares in the common coupling.

$$
\begin{aligned}
 b_{j,\ell}&=\|P^\Delta_{j,\ell}\psi_\ell(W_j)\|_2,&
 c_{j,\ell}&=\|P^S_{j,\ell}\phi_{j,\ell}(W_j)\|_2,\\
 h_{j,\ell}&=\|\psi_\ell(W_j)-\phi_{j,\ell}(W_j)\|_2,&
 e_{j,\ell}&=\|\psi_\ell(W_j)-\psi_\ell(Z)\|_2 .
\end{aligned}
$$

By telescoping layers and then, for the second bound, telescoping stages from $W_j$ to $Z$,

$$
 h_{j,\ell}\le2\sum_{i<\ell}c_{j,i},\qquad
 e_{j,\ell}\le2\sum_{k=j}^{L-1}\sum_{i<\ell} b_{k,i}. \tag{14}
$$

For the first hybrid use the masked prefix on $W_j$. For the second compare the original circuits on $W_k,W_{k+1}$ using the $W_k$ prefix. Both bounds use (3) and the triangle inequality in $L^2$.

Fix a slot and let $P_s$ project onto its set $S_{j,\ell s}$. Conditional on $F_j$, the original squared projection on $Z$ has mean at most $|S_{j,\ell s}|/K$ by (6). The masked circuit's pre-query squared projection on $W_j$ has mean at least $4|S_{j,\ell s}|/K$. Integrating and taking square roots gives

$$
 \|P_s\psi_\ell(Z)\|_2 \le \tfrac12\|P_s\phi_{j,\ell}(W_j)\|_2 .
$$

Thus the triangle inequality bounds the right-hand norm without its factor $1/2$ by $2(h_{j,\ell}+e_{j,\ell})$. Summing squared bounds over slots, then splitting a hit of $\Delta_j$ into masked or active hits, yields

$$
 c_{j,\ell}\le 2\sqrt Q(h_{j,\ell}+e_{j,\ell}),\qquad
 b_{j,\ell}\le h_{j,\ell}+c_{j,\ell}+A. \tag{15}
$$

The comparison uses the actual conditional distribution of $Z$ only through (6). In particular it makes no pointwise claim comparing the two oracle laws.

## 7. Closing the induction

Set $x_\ell=\max_{j<L}\max(b_{j,\ell},c_{j,\ell})$. From (14)–(15),

$$
 x_\ell\le A+(2+4\sqrt Q(1+L))\sum_{i<\ell}x_i
 \le A+10QL\sum_{i<\ell}x_i .
$$

Thus $x_\ell\le A(1+10QL)^{\ell-1}$. Although (14) reaches forward across the remaining stages, it uses only **strictly earlier quantum layers**. There is no recursion at equal depth. Applying the second part of (14) to the final state shows that its root mean square distance between $W_0$ and $Z$ is at most $2LdA(1+10QL)^{d-1}$. For a measurement effect $0\le E\le I$, the difference of its expectations on two unit vectors is bounded by twice their distance by expanding the quadratic forms. Taking expectations and applying Cauchy-Schwarz proves (2). $\square$

## 8. One parallel layer

Here the stronger bound

$$
 \left|\mathbb E_D a-\mathbb E_U a\right|
 \le 4\sqrt{T}\,(\delta\ln(\max_i N_i)/2)^{1/4} \tag{16}
$$

follows directly from the coupling. Write $\eta=\delta\ln(\max_i N_i)$. Order all addresses by decreasing total pre-query weight $w_v=\sum_s w_{1s,v}$, independent of the oracle. Visit them in this order, skipping vertices whose edge is already known. Index visits by $k=1,\ldots,M$, with weights $w_k$. Use $\kappa_k,v_k$ for the conditional KL and total variation at visit $k$, both zero on skips. The argument of (5) gives $\sum_{k\le m}\mathbb E\kappa_k\le \eta m$ for every $m$. Multiply by $w_m-w_{m+1}$ and sum, setting $w_{M+1}=0$. This gives $\sum_k w_k\mathbb E\kappa_k\le\eta\sum_k w_k$. Hence $\sum_k w_k\mathbb E v_k\le T\sqrt{\eta/2}$ by Cauchy-Schwarz and Pinsker.

Each mismatch at visit $k$ changes at most four addresses of weight at most $w_k$, since every earlier vertex already has its edge fixed. The expected total weight of the final differences is therefore at most $4T\sqrt{\eta/2}$. By (3) the mean state distance is at most twice the square root of this bound. For unit vectors $u,v$, the absolute difference for any effect is at most $\sqrt{1-|\langle u,v\rangle|^2}\le\|u-v\|$ because $uu^*-vv^*$ has at most two nonzero eigenvalues, equal to the positive and negative of this square root when distinct rays are involved. This proves (16).

## 9. Scope and sources

- The [problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011612/) restricts depth. [QMA vs. QCMA and Pseudorandomness, Conjecture 1.5 and Section 4.3](https://arxiv.org/pdf/2411.14416) discuss the broader permutation question. The dependence on $d$ in (2) leaves the unrestricted-depth question open here.
- [Parallel Quantum Advantage with Limited Adaptivity Requires Structure, Remark 1.9 and Section 6](https://arxiv.org/pdf/2608.20297) develops sparse coupling for a single layer on Boolean oracles and distinguishes multi-round simulation from dense indistinguishability. The exposure argument above uses a matching interchange to maintain invertibility, and the stage comparisons are for each individual dense law.
- [Impossibility of PKE from Quantum Random Oracles via a Strong Aaronson-Ambainis Simulation Theorem, Section 2.3](https://arxiv.org/pdf/2612.06198) discusses controlling realized query weights using their uniform means in the Boolean oracle model. Sections 4–6 above prove the uniform-completion estimates and the transfer to dense permutations directly.

No simulation or indistinguishability theorem from these papers is assumed. The finite computations accompanying the proof audit identities and examples. The general claim rests on Sections 1–7.
