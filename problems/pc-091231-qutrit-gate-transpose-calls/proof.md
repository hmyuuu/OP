# Six forward calls cannot transpose an unknown qutrit gate; seven can (PC-91231)

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result

A *$k$-call circuit* is a deterministic fixed-order circuit as in the problem statement. It may use any finite memory, known channels, feed-forward and discarding. The data may enter at any time. $\bar F_n(d)$ is the largest average fidelity with $U\mapsto U^\top$, over all $n$-call circuits and Haar-random $U$:

$$\bar F=\int dU\,\frac1{d^2}\mathrm{Tr}[J(\Phi_U)J(\mathcal T_U)] .$$

**Theorem 1 (answer: NO).** Every circuit with at most six calls has $\bar F\le \frac{1999}{2000}<1$ for $d=3$. So no such circuit implements $U^\top$ exactly for every $U\in SU(3)$.

**Theorem 2 (sharpness).** Some seven-call circuit implements $U^\top$ exactly for every $U\in U(3)$. Hence the minimum number of calls for a qutrit is exactly **7**. (Chen, arXiv:2610.12664, gave the first explicit exact seven-call circuit. The proof here is independent of it.)

**Theorem 3 (six-call optimum).** $0.998243014<\bar F_6(3)<0.998243016$. More precisely, $0.998243014912973\le\bar F_6(3)\le0.998243015713$.

**Theorem 4 (by-product).** The minimum number of calls is exactly 9 for $d=4$ and exactly 11 for $d=5$. So the lower bound $d+3$ of Odake, Yoshida and Murao is not attained for $d=3,4,5$.

The method has two parts. Section 3 reduces the problem, for every $d$ and $n$, to a very small semidefinite program with blocks of size at most $2\times2$. Section 5 solves it with rational certificates. `verify_all.py` checks them with exact fractions.

## 2. Notation

$G=U(d)$, $V=\mathbb C^d$. A *weight* is a non-increasing integer vector $\lambda\in\mathbb Z^d$. $W_\lambda$ is the irrep of $G$ with highest weight $\lambda$, and $d_\lambda$ is its dimension. Bases are chosen so that $\lambda(\bar g)=\overline{\lambda(g)}$. So $h\mapsto W_\lambda(h)$, evaluated at $h=\bar g$, is the dual $\overline{W_\lambda}(g)$.

$\lambda+\square$ is the set of weights obtained by adding 1 to one entry. The Pieri rule says $V\otimes W_\lambda=\bigoplus_{\mu\in\lambda+\square}W_\mu$, multiplicity free. If the box is added in row $i$, its content is $c(\mu/\lambda)=\mu_i-i$.

For weights $\lambda,\rho$, let $\mathrm{Mid}(\lambda,\rho)=\{m: m\in\lambda+\square,\ \rho\in m+\square\}$. It has at most two elements.

**Start and supports.** Let $L_1=\{((0,\dots,0,-1),(0,\dots,0))\}$. A *block* of step $j$ is a pair $(\lambda,\rho)$ with $\rho\in\mu+\square$ for some $(\lambda,\mu)\in L_j$. Let $L_{j+1}$ be the set of all $(m,\rho)$ with $(\lambda,\rho)$ a block of step $j$ and $m\in\mathrm{Mid}(\lambda,\rho)$.

**Recoupling numbers.** If $\mathrm{Mid}(\lambda,\rho)=\{m_1,m_2\}$, put $\Delta=c(m_2/\lambda)-c(m_1/\lambda)$, $c^2=1/\Delta^2$, $s^2=1-c^2$.

**Weight system.** An *$n$-step weight system* consists of numbers $a_j(\lambda,\mu)\ge0$ on $L_j$ ($1\le j\le n+1$) and block data as follows.

* $a_1=1$ on the single element of $L_1$.
* For each block $(\lambda,\rho)$ of step $j$ there are $x_m\ge0$, $m\in\mathrm{Mid}(\lambda,\rho)$, with $x_m=0$ if $(\lambda,m)\notin L_j$. If $|\mathrm{Mid}|=2$ there is also a real $y$ with $y^2\le4c^2s^2x_{m_1}x_{m_2}$.
* (in) $a_j(\lambda,\mu)=\sum_\rho x^{(\lambda,\rho)}_\mu$.
* (out) $a_{j+1}(m,\rho)=\sum_\lambda z^{(\lambda,\rho)}_m$. Here $z_m=x_m$ if $|\mathrm{Mid}|=1$. If $|\mathrm{Mid}|=2$, then $z_{m_1}=c^2x_{m_1}+s^2x_{m_2}+y$ and $z_{m_2}=s^2x_{m_1}+c^2x_{m_2}-y$.

Its *value* is
$$\mathcal V=\sum_\lambda\Big(\sum_{\mu\in\lambda+\square}\sqrt{q_{\lambda\mu}\,a_{n+1}(\lambda,\mu)}\Big)^2,\qquad q_{\lambda\mu}=\frac{d_\mu}{d\,d_\lambda},\quad \sum_{\mu\in\lambda+\square} q_{\lambda\mu}=1. \tag{1}$$

## 3. The reduction

**Proposition 5.** (a) Every $n$-call circuit gives an $n$-step weight system with $\bar F\le\mathcal V$. (b) Every $n$-step weight system comes from an $n$-call circuit whose fidelity equals $\mathcal V$ for every $U\in G$. Consequently $\bar F_n(d)=\max\mathcal V$.

### 3.1 Purification and twirling

Dilate all known channels, measurements and discards to isometries. The circuit is then $W_0:P\to I\otimes M_1$, followed by calls $U:I\to O$ (all of $P,I,O,F$ are $\mathbb C^d$), with fixed isometries $W_j:O\otimes M_j\to I\otimes M_{j+1}$ for $1\le j<n$ and $W_n:O\otimes M_n\to F\otimes E$. The environment $E$ is discarded at the end. Data that arrive late are a special case: they wait in memory. A circuit with fewer calls is a special case: spare calls act on junk.

Everything is defined for $U\in U(d)$. A phase of $U$ only changes a global phase of the circuit and does not change the target channel. So averages over $SU(d)$ and $U(d)$ agree.

Let $A_1=W_0$, $A_{j+1}(U)=W_jUA_j(U)$. (Identities on memories are omitted.) $A_j(U)$ is the isometry from $P$ to the state just before call $j$, and $A_{n+1}(U):P\to F\otimes E$ is the output.

Let $\mathcal L=L^2(G\times G)$ with normalized Haar measure and right regular representation $(R(g_0,h_0)f)(g,h)=f(gg_0,hh_0)$. Define maps with memory $\tilde M_j=M_j\otimes\mathcal L$ by
$$(\tilde A_j(U)|p\rangle)(g,h)=h^\top A_j(gUh^\top)\,\bar g|p\rangle\ (j\le n),\qquad (\tilde A_{n+1}(U)|p\rangle)(g,h)=h^\dagger A_{n+1}(gUh^\top)\,\bar g|p\rangle ,$$
where $h^\top$ and $h^\dagger$ act on $I$ and $F$. They are isometries. For $j<n$ put $(\tilde W_jf)(g,h)=h^\top W_j\,g\,f(g,h)$, and $(\tilde W_nf)(g,h)=h^\dagger W_n\,g\,f(g,h)$. These are $U$-independent isometries, and
$$\tilde A_{j+1}(U)=\tilde W_j\,U\,\tilde A_j(U). \tag{2}$$
Indeed $g\,U\,h^\top A_j(gUh^\top)=(gUh^\top)A_j(gUh^\top)$.

**Covariance.** Substituting $g'=gg_0$, $h'=hh_0$ gives directly
$$\tilde A_j(g_0Uh_0^\top)=(\bar h_0\otimes R(g_0,h_0))\tilde A_j(U)g_0^\top\ (j\le n),\quad \tilde A_{n+1}(g_0Uh_0^\top)=(h_0\otimes R(g_0,h_0))\tilde A_{n+1}(U)g_0^\top. \tag{3}$$
The same substitution shows that $\tilde W_j$ intertwines $g\otimes R(g,h)$ on $O\otimes\tilde M_j$ with $\bar h\otimes R(g,h)$ on $I\otimes\tilde M_{j+1}$ (for $j<n$), or with $h\otimes R(g,h)$ on $F\otimes\tilde M_{n+1}$ (for $j=n$).

**Fidelity.** For Kraus operators $K_e(U)$ of $\Phi_U$, $F(U)=d^{-2}\sum_e|\mathrm{Tr}(K_e(U)\,\bar U)|^2$. Since $(gUh^\top)^\top\bar g=hU^\top$, the fidelity of $\tilde A_{n+1}(U)$ (memory discarded) with $U^\top$ is $\int F(gUh^\top)\,dg\,dh=\bar F$, for every $U$. We use it at $U=1$.

### 3.2 Weights

Put $T_j=\tilde A_j(1)$. The memory $\tilde M_j$ decomposes under $R$ into $\bigoplus_{\lambda,\rho}W_\lambda(g)\otimes W_\rho(h)\otimes N_{\lambda\rho}$.

*Before call $j$* the space $I\otimes\tilde M_j$ carries $\bar h\otimes R(g,h)$. Let $\Pi_{\lambda\mu}$ be its projector on type $W_\lambda(g)\otimes W_\mu(h)$ and let $a_j(\lambda,\mu)=\frac1d\mathrm{Tr}[T_j^\dagger\Pi_{\lambda\mu}T_j]$. For $j=n+1$ use $h\otimes R(g,h)$ on $F\otimes\tilde M_{n+1}$ in the same way.

*After call $j$* the space $O\otimes\tilde M_j$ carries $g\otimes R(g,h)$. Let $b_j(\nu,\rho)$ be the weight of type $W_\nu(g)\otimes W_\rho(h)$ in $T_j$. At $U=1$ the call does nothing, and $T_{j+1}=\tilde W_jT_j$ by (2). Since $\tilde W_j$ is an intertwining isometry,
$$a_{j+1}(\nu,\rho)=b_j(\nu,\rho). \tag{4}$$

*Start.* $(T_1|p\rangle)(g,h)=h^\top W_0\bar g|p\rangle$. Hence $(\bar h_0\otimes R(g_0,h_0))T_1|p\rangle=T_1\bar g_0|p\rangle$. The range of $T_1$ has type $\bar V(g)\otimes 1(h)$. So $a_1=1$ on the single element of $L_1$, and all other $a_1$ vanish.

### 3.3 One call

Let $\tau=\sum_p|p\rangle_P\otimes T_j|p\rangle$, so $\|\tau\|^2=d$. Equation (3) with $U=1$, $g_0=g$, $h_0=\bar g$ gives $T_j\bar g=(g\otimes R(g,\bar g))T_j$. Therefore $\tau$ is invariant under $g\otimes g\otimes R(g,\bar g)$. Its $(\lambda,\rho)$ component lies in
$$\mathcal I_{\lambda\rho}\otimes N_{\lambda\rho},\qquad\mathcal I_{\lambda\rho}=\mathrm{Inv}_G(V_P\otimes V_I\otimes W_\lambda\otimes\overline{W_\rho}).$$

Let $E_m$ project $V_P\otimes W_\lambda$ on type $W_m$, and let $F_m$ project $V_I\otimes W_\lambda$ on type $W_m$. By the Pieri rule, applied twice, $E_m$ restricted to $\mathcal I_{\lambda\rho}$ has rank 1 if $m\in\mathrm{Mid}(\lambda,\rho)$ and rank 0 otherwise. Choose a unit vector $e_m$ in each range. These vectors are an orthonormal basis of $\mathcal I_{\lambda\rho}$. Let $S$ be the swap of $V_P$ and $V_I$. It acts on $\mathcal I_{\lambda\rho}$, and $F_m=SE_mS$.

* For an invariant vector, projecting the legs $(I,\overline{W_\rho})$ on type $\overline{W_\mu}$ equals projecting the complementary legs $(P,W_\lambda)$ on type $W_\mu$. So before the call the weight of type $(\lambda,\mu)$ is $a_j(\lambda,\mu)=\frac1d\sum_\rho\|E_\mu\tau_{\lambda\rho}\|^2$.
* After the call, the $g$-type of $V_O\otimes W_\lambda$ is read by $F_\nu$. So $b_j(\nu,\rho)=\frac1d\sum_\lambda\|F_\nu\tau_{\lambda\rho}\|^2$.

**Lemma 6.** If $\mathrm{Mid}(\lambda,\rho)=\{m\}$, then $S=\pm1$ on $\mathcal I_{\lambda\rho}$. If $\mathrm{Mid}(\lambda,\rho)=\{m_1,m_2\}$, then for suitable phases of $e_{m_1},e_{m_2}$ the matrix $S$ is real symmetric, with $S_{11}=1/\Delta=-S_{22}$ and $S_{12}^2=1-1/\Delta^2$.

*Proof.* The first case holds because $\mathcal I_{\lambda\rho}$ is one-dimensional and $S^2=1$. In the second case let $J_P=\sum_{ij}E_{ij}^{(P)}E_{ji}^{(\lambda)}$, and define $J_I$ likewise. Also $S=\sum_{ij}E^{(P)}_{ij}E^{(I)}_{ji}$. The Casimir value of $W_\lambda$ is $C_\lambda=\sum_i\lambda_i(\lambda_i+d+1-2i)$. For $\mu=\lambda+\square$ this gives $C_\mu-C_\lambda=2c(\mu/\lambda)+d$, and $C_V=d$. So $J_P$ acts on $e_{m_k}$ as $c_k=c(m_k/\lambda)$. The total Casimir on type $\rho$ gives $J_P+J_I+S=c_1+c_2$, because the same two boxes are added in either order. Insert $J_I=SJ_PS$ and multiply by $S$ on the right:
$$SJ_P+J_PS+1=(c_1+c_2)S .$$
The diagonal entries say $S_{kk}(c_1+c_2-2c_k)=1$. So $S_{11}=1/(c_2-c_1)$ and $S_{22}=1/(c_1-c_2)$. $S$ is Hermitian with $S^2=1$, which gives $|S_{12}|^2=1-S_{11}^2$. The phases make $S_{12}$ real. $\square$

Write $\tau_{\lambda\rho}=\sqrt d\sum_me_m\otimes n_m$ and $X_{kl}=\langle n_{m_k},n_{m_l}\rangle$, a positive semidefinite matrix. Then $\frac1d\|E_{m_k}\tau_{\lambda\rho}\|^2=X_{kk}=:x_{m_k}$. The range of $F_{m_k}$ is spanned by $Se_{m_k}$. So
$$\tfrac1d\|F_{m_k}\tau_{\lambda\rho}\|^2=S_{1k}^2X_{11}+S_{2k}^2X_{22}+2S_{1k}S_{2k}\,\mathrm{Re}X_{12}.$$
With $y=2S_{11}S_{12}\mathrm{Re}X_{12}$ these are exactly $z_{m_1},z_{m_2}$ of the (out) rule, and $y^2\le4c^2s^2x_{m_1}x_{m_2}$. Together with (4) this proves (in) and (out). The support statement $a_j=0$ outside $L_j$ follows by induction, because $x_\mu\le a_j(\lambda,\mu)$.

### 3.4 The output

For $j=n+1$, let $\tau=\sum_p|p\rangle\otimes T_{n+1}|p\rangle$ and $\varphi=d^{-1/2}\sum_p|p\rangle_P|p\rangle_F$. Section 3.1 at $U=1$ gives $\bar F=\frac1d\|\langle\varphi|\tau\rangle\|^2$. Equation (3) at $h_0=\bar g_0$ gives $T_{n+1}\bar g=(\bar g\otimes R(g,\bar g))T_{n+1}$. So $\langle\varphi|\tau\rangle\in\tilde M_{n+1}$ is invariant under $R(g,\bar g)$. In the component $W_\lambda(g)\otimes W_\kappa(\bar g)=W_\lambda\otimes\overline{W_\kappa}$ an invariant exists only for $\kappa=\lambda$, and it is the normalized maximally entangled vector $\iota_\lambda$. Hence $\bar F=\frac1d\sum_\lambda\|\langle\varphi\otimes\iota_\lambda|\tau_{\lambda\lambda}\rangle\|^2$.

Decompose with the projectors $E_\mu$ on $V_P\otimes W_\lambda$. The reduced state of $\varphi\otimes\iota_\lambda$ on $V_P\otimes W_\lambda$ is maximally mixed. So $\|E_\mu(\varphi\otimes\iota_\lambda)\|^2=d_\mu/(d\,d_\lambda)=q_{\lambda\mu}$. As in 3.3, $\frac1d\|E_\mu\tau_{\lambda\lambda}\|^2\le a_{n+1}(\lambda,\mu)$. Cauchy–Schwarz for each $\mu$ gives $\bar F\le\mathcal V$. This proves Proposition 5(a).

### 3.5 Converse: proof of Proposition 5(b)

Only Theorems 2, 3 (lower bound) and 4 (achievability) use this part. Let a weight system be given.

*Construction.* For $j\le n$ let $M_j=\bigoplus W_\lambda\otimes W_\rho\otimes\mathbb C^2$ over the blocks of step $j$. Let $R(g,h)=\lambda(g)\otimes\rho(h)$ on each summand. Choose vectors $n_m\in\mathbb C^2$ whose Gram matrix has diagonal $x_{m}$ and off-diagonal entry $X_{12}=y/(2S_{11}S_{12})$. This is possible because $y^2\le4c^2s^2x_{m_1}x_{m_2}$. (Here $S_{11}S_{12}\ne0$: contents of two boxes addable to $\lambda$ in either order differ by at least 2.) Let $\tau_j=\sqrt d\sum e_m\otimes n_m$, and let $T_j:P\to I\otimes M_j$ be the corresponding map.

For the output let $M_{n+1}=\bigoplus_\lambda W_\lambda\otimes W_\lambda$ and
$$\tau_{n+1}=\sqrt d\sum_\lambda\sum_\mu\sqrt{a_{n+1}(\lambda,\mu)/q_{\lambda\mu}}\;E_\mu(\varphi\otimes\iota_\lambda).$$

For all $j\le n+1$ define $A_j(U)=(1\otimes R(U,1))\,T_j\,U^\top$.

*Isometry.* $T_j\bar g=(g\otimes R(g,\bar g))T_j$ for $j\le n$, and $T_{n+1}\bar g=(\bar g\otimes R(g,\bar g))T_{n+1}$. So $T_j^\dagger T_j$ commutes with the irreducible action $\bar g$, and it is a scalar. Its trace is $\|\tau_j\|^2=d\sum a_j=d$. (The rules (in), (out) and $a_1=1$ preserve $\sum a_j=1$.) So $T_j$ and $A_j(U)$ are isometries.

*Gram matrices.* Let $Q=U^{-1}U'$. Then
$$A_{j+1}(U)^\dagger A_{j+1}(U')=\bar U\,T_{j+1}^\dagger(1\otimes R(Q,1))T_{j+1}\,U'^\top ,$$
$$(UA_j(U))^\dagger(U'A_j(U'))=\bar U\,T_j^\dagger(Q\otimes R(Q,1))T_j\,U'^\top .$$
On the first line, decompose $I\otimes M_{j+1}$ under $\bar h\otimes R(g,h)$ (or $F\otimes M_{n+1}$ under $h\otimes R$). On the second line, decompose $O\otimes M_j$ under $g\otimes R(g,h)$. In both cases the operator between $T^\dagger$ and $T$ is the action of $(g,h)=(Q,1)$. The type-$(\nu,\rho)$ part of $T$ is an intertwiner from $\bar V$ to $W_\nu\otimes\overline{W_\rho}\otimes N$. The space $\mathrm{Hom}_G(\bar V,W_\nu\otimes\overline{W_\rho})$ has dimension at most 1, spanned by an isometry $K_{\nu\rho}$. So this part equals $K_{\nu\rho}\otimes|v\rangle$ with $\|v\|^2$ equal to the weight of the type. Both Gram matrices are therefore
$$\bar U\Big[\sum_{\nu,\rho}(\text{weight of }(\nu,\rho))\;K_{\nu\rho}^\dagger(\nu(Q)\otimes1)K_{\nu\rho}\Big]U'^\top .$$
By Section 3.3 the weights are $a_{j+1}(\nu,\rho)$ and $b_j(\nu,\rho)$ respectively, and (out) says they agree. (For $\tau_{n+1}$ the weight of $(\lambda,\mu)$ is $a_{n+1}(\lambda,\mu)$ by construction.)

*Gates.* Two families of maps with equal Gram matrices for all $U,U'$ are related by a fixed isometry between their spans. After enlarging the target memory, this extends to a fixed isometry $W_j$ on the whole space, with $W_jUA_j(U)=A_{j+1}(U)$ for all $U$. For $j=1$ the only type is $(\nu,\rho)=((0,..,0,-1),0)$, so $A_1(U)^\dagger A_1(U')=\bar U\,\bar Q\,U'^\top=1$ for all $U,U'$. Hence $A_1(U)$ does not depend on $U$. So $A_1,W_1,\dots,W_n$ form an $n$-call circuit with output $A_{n+1}(U)$.

*Fidelity.* The fidelity of $A_{n+1}(U)$ with $U^\top$ is $d^{-2}\|\mathrm{Tr}_{P=F}[\bar U R(U,1)T_{n+1}U^\top]\|^2=d^{-2}\|\mathrm{Tr}_{P=F}T_{n+1}\|^2$. It does not depend on $U$. By Section 3.4 it equals $\sum_\lambda\big(\sum_\mu\sqrt{a_{n+1}/q_{\lambda\mu}}\;q_{\lambda\mu}\big)^2=\mathcal V$. $\square$

**Corollary 7.** By Cauchy–Schwarz in (1) and $\sum_{\lambda,\mu}a_{n+1}(\lambda,\mu)=1$, $\mathcal V\le1$. Equality holds if and only if
$$a_{n+1}(\lambda,\mu)=c_\lambda\,q_{\lambda\mu}\quad\text{for all }\lambda\text{ and all }\mu\in\lambda+\square,\ \text{with } c_\lambda\ge0. \tag{5}$$
So an exact $n$-call circuit exists if and only if some $n$-step weight system satisfies (5).

## 4. Dual certificates

**Proposition 8.** Let $w_j(\lambda,\mu)>0$ be numbers on $L_j$, $1\le j\le n+1$, such that:

* (D1) for each block $(\lambda,\rho)$ of step $j$ with $\mathrm{Mid}=\{m\}$: $w_j(\lambda,m)\ge w_{j+1}(m,\rho)$;
* (D2) for each block with $\mathrm{Mid}=\{m_1,m_2\}$, put $u_k=w_{j+1}(m_k,\rho)$, $g_1=w_j(\lambda,m_1)-(c^2u_1+s^2u_2)$ and $g_2=w_j(\lambda,m_2)-(s^2u_1+c^2u_2)$. Then $g_k\ge0$ for each $k$ with $(\lambda,m_k)\in L_j$. If both pairs are in $L_j$, also $g_1g_2\ge c^2s^2(u_1-u_2)^2$;
* (D3) for each $\lambda$: $\sum_{\mu:(\lambda,\mu)\in L_{n+1}}q_{\lambda\mu}/w_{n+1}(\lambda,\mu)\le1$.

Then every $n$-call circuit has $\bar F\le w_1$, the single value of $w$ on $L_1$.

*Proof.* Take the weight system of the circuit. By (in) and (out), $\sum w_ja_j-\sum w_{j+1}a_{j+1}$ is a sum over the blocks of step $j$. A one-element block contributes $x_m(w_j(\lambda,m)-w_{j+1}(m,\rho))\ge0$. A two-element block contributes $g_1x_{m_1}+g_2x_{m_2}-y(u_1-u_2)$. This is at least $2\sqrt{g_1g_2x_{m_1}x_{m_2}}-2\sqrt{c^2s^2x_{m_1}x_{m_2}}\,|u_1-u_2|\ge0$ by (D2). If one pair is outside $L_j$, its $x$ and $y$ vanish and the contribution is $g_kx_{m_k}\ge0$. So $\sum w_{n+1}a_{n+1}\le w_1$. Finally Cauchy–Schwarz and (D3) give
$$\Big(\sum_\mu\sqrt{q_{\lambda\mu}a_{n+1}}\Big)^2\le\Big(\sum_\mu\frac{q_{\lambda\mu}}{w_{n+1}}\Big)\Big(\sum_\mu w_{n+1}a_{n+1}\Big)\le\sum_\mu w_{n+1}(\lambda,\mu)a_{n+1}(\lambda,\mu).$$
Sum over $\lambda$ and use Proposition 5(a). $\square$

## 5. Proofs of the theorems

**Theorem 1.** The table gives $2000\,w_j(\lambda,\mu)$ for $d=3$, $n=6$. All entries are integers. Conditions (D1)–(D3) are finitely many rational inequalities, and `verify_all.py` checks all of them exactly. The value on $L_1$ is $1999/2000$. By Proposition 8, $\bar F\le1999/2000$. An exact circuit would have $\bar F=1$. $\square$

| $j$ | $(\lambda)\,(\mu)$: $2000\,w_j$ |
|---|---|
| 1 | (0,0,-1) (0,0,0): 1999 |
| 2 | (0,0,0) (1,0,0): 2117; (1,0,-1) (1,0,0): 1984 |
| 3 | (1,0,0) (1,1,0): 2117; (1,0,0) (2,0,0): 2117; (1,1,-1) (1,1,0): 1939; (2,0,-1) (2,0,0): 1969 |
| 4 | (1,1,0) (1,1,1): 1939; (1,1,0) (2,1,0): 2116; (2,0,0) (2,1,0): 2116; (2,0,0) (3,0,0): 2114; (2,1,-1) (2,1,0): 1908; (3,0,-1) (3,0,0): 1945 |
| 5 | (1,1,1) (2,1,1): 2046; (2,1,0) (2,1,1): 1896; (2,1,0) (2,2,0): 2116; (2,1,0) (3,1,0): 2109; (2,2,-1) (2,2,0): 1842; (3,0,0) (3,1,0): 2107; (3,0,0) (4,0,0): 2108; (3,1,-1) (3,1,0): 1857; (4,0,-1) (4,0,0): 1885 |
| 6 | (2,1,1) (2,2,1): 2007; (2,1,1) (3,1,1): 2046; (2,2,0) (2,2,1): 1782; (2,2,0) (3,2,0): 2107; (3,1,0) (3,1,1): 1827; (3,1,0) (3,2,0): 2094; (3,1,0) (4,1,0): 2100; (3,2,-1) (3,2,0): 1730; (4,0,0) (4,1,0): 2088; (4,0,0) (5,0,0): 2091; (4,1,-1) (4,1,0): 1740; (5,0,-1) (5,0,0): 1499 |
| 7 | (2,2,1) (2,2,2): 1782; (2,2,1) (3,2,1): 2032; (3,1,1) (3,2,1): 1947; (3,1,1) (4,1,1): 2046; (3,2,0) (3,2,1): 1678; (3,2,0) (3,3,0): 2079; (3,2,0) (4,2,0): 2093; (3,3,-1) (3,3,0): 1010; (4,1,0) (4,1,1): 1694; (4,1,0) (4,2,0): 2061; (4,1,0) (5,1,0): 2071; (4,2,-1) (4,2,0): 961; (5,0,0) (5,1,0): 2035; (5,0,0) (6,0,0): 2023; (5,1,-1) (5,1,0): 822; (6,0,-1) (6,0,0): 872 |

*A sample check.* Step 1 has the single block $\lambda=(0,0,-1)$, $\rho=(1,0,0)$. Here $m_1=(1,0,-1)$, $m_2=(0,0,0)$, the contents are $0$ and $-3$, $\Delta=-3$, and $c^2=1/9$. Only $m_2$ is in $L_1$. (D2) reads $w_1\ge\frac89w_2((1,0,-1),(1,0,0))+\frac19w_2((0,0,0),(1,0,0))$. In units of $1/2000$: $1999\ge(8\cdot1984+2117)/9=1998.78\ldots$.

**Theorem 2.** The entry `primal_d3_n7` of `certificates.json` is a rational seven-step weight system. The verifier checks positivity, $y^2\le4c^2s^2x_{m_1}x_{m_2}$, (in), (out), and condition (5), all exactly. By Corollary 7 an exact seven-call circuit exists. Theorem 1 excludes six or fewer. $\square$

**Theorem 3.** The entry `dual_tight_d3_n6` satisfies (D1)–(D3) with $w_1=998243015713/10^{12}$. The entry `primal_near_d3_n6` is a rational six-step weight system, and rigorous lower bounds for the square roots give $\mathcal V\ge0.998243014912973$. Use Propositions 8 and 5(b). $\square$

**Theorem 4.** The entries `dual_d4_n8` and `dual_d5_n10` satisfy (D1)–(D3) with $w_1=999/1000$. So 8 calls fail for $d=4$ and 10 calls fail for $d=5$. The entries `primal_d4_n9` and `primal_d5_n11` are rational weight systems that satisfy (5). So 9 and 11 calls suffice. $\square$

## 6. Verification

* `python3 -I verify_all.py` uses only the Python standard library. It recomputes the sets $L_j$, the blocks and the recoupling numbers. It checks every certificate with `fractions.Fraction`. It also checks two exact identities for the recoupling numbers: $\sum_{\mu\in\lambda+\square}d_\mu=d\,d_\lambda$, and $\sum_\rho d_\rho\langle e_m|S|e_m\rangle=\mathrm{Tr}[S(E_m\otimes1)]=d_m$. Its negative controls (altered certificates, wrong length, wrong axial distance) must all be rejected. It exits 0 only if everything passes. `verification_output.txt` is its output.
* `sanity_numeric.py` is optional and is not part of the proof. It needs numpy and scipy. It builds the real irreps and intertwiners for $d=3$, and compares the swap matrices with Lemma 6. It also evaluates the Gram matrices of Section 3.5 for the seven-call system at a random pair $U,U'$. All of them agree to about $10^{-15}$.
* The numerical maximum of $\mathcal V$ reproduces the published values for $d=2$, $n\le4$ and $d=3$, $n\le7$ in Grinko et al. This was used only as a consistency check.

## 7. Scope

The bounds cover deterministic circuits with a fixed causal order, as the problem asks. They do not cover indefinite causal order, or free controlled, inverse or conjugate calls. Theorem 2 gives existence by a finite construction (Section 3.5), not an optimized gate list. For an explicit gate list see Chen. The floating-point SDP solver was used only to find the certificates. No step of the proof depends on it.

## Sources

1. T. Odake, S. Yoshida, M. Murao, *Phys. Rev. Lett.* **135**, 230603 (2025): lower bound $d+3$.
2. Y.-A. Chen, arXiv:2610.12664: exact seven-call qutrit circuit.
3. D. Grinko, S. Yoshida, M. Murao, M. Ozols, arXiv:2510.07100: symmetric combs, six-call numerical value $0.998243$.

Tools: Claude (AI assistant), Python, CVXPY/Clarabel and python-flint (search for certificates only).
