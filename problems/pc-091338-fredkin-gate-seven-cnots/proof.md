# The Fredkin gate needs exactly seven CNOTs

**Problem.** OP-0076, issue #12717: *Can a Fredkin gate be built from six CNOTs?*

**Status: Full Solution. The answer is no.** The proof below is analytic and covers every layout and all one-qubit gates. It has not been peer reviewed or formalised in a proof assistant.

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

---

## Main results

$F=|0\rangle\langle0|\otimes 1+|1\rangle\langle1|\otimes S$ acts on a control $c$ and targets $t_1,t_2$. $S$ is SWAP. A circuit is a product of CNOTs and one-qubit gates on these three qubits. The **degree** of a qubit is the number of CNOTs that act on it.

> **Theorem 1.** No circuit with at most six CNOTs implements $e^{i\varphi}F$, for any $\varphi$. A seven-CNOT circuit is known [2]. So the minimum is exactly **7**.

> **Theorem 2 (degrees).** In every circuit for $F$, the control has degree at least 3 and each target has degree at least 4. If the control has degree 3, every one-qubit gate on the control is diagonal or anti-diagonal.

The bound "each target has degree at least 4" already excludes five CNOTs: the degrees add up to at least 11, but five CNOTs give only 10.

**Not proved here.** I do not prove that $\cos^2(\pi/8)$ is the largest process fidelity with six CNOTs. Theorem 1 and compactness only show that the largest value is below 1.

**Plan.**

| Step | Section | Result |
|---|---|---|
| 1 | 3 | target degree $\ge4$; at degree 4 the two end axes are orthogonal |
| 2 | 8 | control degree $\ge3$; at degree 3 the control is classical |
| 3 | 9 | with six CNOTs only the counts (2,2,2), (2,1,3), (1,2,3) remain |
| 4 | 4–7 | (2,2,2) is impossible, by the first and last CNOT of the circuit |
| 5 | 10 | (2,1,3) and (1,2,3) are impossible, by a sign |

`verify_all.py` checks the operator identities exactly. Labels such as (4.1) are the same in both files. The identities hold for all unit vectors, because the program treats the components as symbols.

---

## 1. Conventions

**CZ instead of CNOT.** A CNOT is a CZ between Hadamard gates. One-qubit gates are free. So I count CZs. The letters A, B, D mean a CZ on $(c,t_1)$, $(c,t_2)$, $(t_1,t_2)$. A **word** lists the letters in time order. $A,B,D$ also denote the counts. The degrees of $c,t_1,t_2$ are $A+B$, $A+D$, $B+D$.

**Symmetries.** $F$ is unchanged by $t_1\leftrightarrow t_2$. Also $F^{-1}=F$, so the time-reversed circuit also implements $F$, up to a phase. $F$ commutes with $u\otimes u$ on the targets and with $z$-rotations of $c$.

**Vectors.** For a unit vector $v\in\mathbb R^3$ I write $v$ also for the operator $v\cdot\sigma$. An index gives the qubit: $v_1$ acts on $t_1$, $v_2$ on $t_2$. $X,Y,Z$ without an index act on $c$. $P_0,P_1$ are the projectors on $|0\rangle_c,|1\rangle_c$. Components are written $v_m=v\cdot m$; the meaning is clear from the context.

**Reflections.** A *reflection* is an operator $R$ with $R=R^\dagger$, $R^2=1$, $\mathrm{Tr}R=0$. On two qubits its eigenvalues are $1,1,-1,-1$.

**Controlled reflection.** For an axis $v$ on one qubit and a reflection $R$ on other qubits,
$$C(v;R)=\tfrac12(1+v)+\tfrac12(1-v)R .$$
- $C(v;R)^2=1$ and $C(v;-R)=v\,C(v;R)$.
- CZ is $C(Z;Z)$. With one-qubit gates moved through it, a CZ becomes $C(v;r)$ with $r$ an axis on the partner.
- Conjugation by $C(v;R)$ fixes $v$ and $R$. It sends $h\mapsto hR$ for an axis $h\perp v$ on the first qubit. It sends $Q\mapsto vQ$ for an operator $Q$ that anticommutes with $R$.

**Swap identities.** Let $T_u=\sum_i (u\times e_i)_1\,(e_i)_2$. Then $u_1S=\frac12(u_1+u_2+iT_u)$, and

$$F\,X u_1\,F=\tfrac12[X(u_1+u_2)-Y\,T_u],\qquad F\,Yu_1\,F=\tfrac12[Y(u_1+u_2)+X\,T_u].$$

---

## 2. A qubit of degree 2

**Lemma 1.** Let $M$ be a circuit in which a qubit $q$ has degree 2. Then there are unit vectors $a,b,e,e'$ with $e\perp b$ and $e'\perp a$, real numbers $\gamma^2+s^2=1$, and reflections $R,R'$ on the other two qubits, such that
$$M^\dagger a_qM=\gamma\,b_q+s\,e_q R,\qquad M\,b_q M^\dagger=\gamma\,a_q+s\,e'_qR'.$$

*Proof.* Write $M=(y_3\otimes V_3)\,C\,(y_2\otimes V_2)\,C'\,(y_1\otimes V_1)$. Here $C,C'$ are CZs on $q$. The $V_i$ act on the other two qubits. Let $a=y_3Zy_3^\dagger$ and $b=y_1^\dagger Zy_1$ on $q$. Then $M^\dagger aM$ is found in steps. The first gates give $Z$. The CZ $C$ fixes it. Next $y_2^\dagger Zy_2=\gamma Z+s h$ with $h\perp z$. The CZ $C'$ sends $h$ to $hZ_p$, where $p$ is its partner. Finally $V_1^\dagger Z_pV_1=R$ is a reflection. The second formula is the same argument in reverse. Both have the same $\gamma=\frac12\mathrm{Tr}(Zy_2^\dagger Zy_2)$. ∎

Expand $O=M^\dagger a_qM$ in Pauli operators of $q$: $O=O_0+\sum_vv_q\,O_v$, with $v$ in an orthonormal frame. Lemma 1 says

- **(L0)** $O_0=0$;
- **(L1)** $O_v=\gamma(v\cdot b)+s(v\cdot e)R$. So each $O_v=p+qR$ for one common reflection $R$. All its eigenvalues have even multiplicity;
- **(L2)** if all three $O_v$ have trace 0, then $\gamma=0$. So $O_v=\pm(v\cdot e)R$, and $b\perp e$. Each $O_v$ is then a real multiple of the same reflection.

The operators $O'_v$ of $M b_qM^\dagger$ obey the same rules with the same $\gamma$. **A nonzero multiple of a reflection has an invertible scalar square.** I use this often.

**Lemma 2 (two reflections).** Let $P,Q$ be reflections on $\mathbb C^4$. Then $\mathbb C^4=W_1\oplus W_2$, orthogonal, with $\dim W_k=2$. Each $W_k$ is invariant under $P$ and $Q$. On $W_k$, both $P$ and $Q$ have eigenvalues $1,-1$, and $\frac12\mathrm{Tr}(PQ|_{W_k})=c_k\in[-1,1]$.

*Proof.* $G=\frac12(PQ+QP)$ commutes with $P$ and $Q$. Take its eigenspace for the eigenvalue $c$.
- If $|c|<1$, then $Q-cP$ is invertible and anticommutes with $P$. For an eigenvector $v$ of $P$, the space spanned by $v,Qv$ is 2-dimensional and invariant, and $P$ and $Q$ have trace 0 on it. Split it off and repeat.
- If $c=\pm1$, then $Q=\pm P$ on the eigenspace. Let $p_\pm$ be the multiplicities of $P=\pm1$ for $c=1$, and $q_\pm$ for $c=-1$. The traces of $P$ and $Q$ on the $|c|<1$ part are 0. So $p_+-p_-+q_+-q_-=0$ and $p_+-p_--q_++q_-=0$. Hence $p_+=p_-$ and $q_+=q_-$. Pair the eigenvectors. ∎

---

## 3. Targets

**Lemma 3.** In a circuit for $F$, each target has degree at least 4. If $t_1$ has degree exactly 4, let $n$ be the axis on $t_1$ of its first CZ, referred to the input of $F$. Let $m$ be the axis on $t_1$ of its last CZ, referred to the output. Then $n\perp m$. The same holds for $t_2$.

*Proof.* Let $|n_j\rangle$ and $|m_i\rangle$, $i,j\in\{0,1\}$, be the eigenbases of $n$ and $m$ on $t_1$. Let $s_{ij}=\langle m_i|n_j\rangle$. Then
$$\langle m_i|F|n_j\rangle_{t_1}=s_{ij}P_0+P_1\otimes|n_j\rangle\langle m_i|_{t_2}.$$
Its singular values are $\{|s_{ij}|,|s_{ij}|,1,0\}$.

**Degree at most 3.** With these end bases the first and last CZ on $t_1$ become unitaries on the other two qubits. For degree 3 the block has the form $W(\alpha+\beta Q)W'$, with $W,W'$ unitary and $Q$ a reflection from the middle CZ. Its singular values are $|\alpha+\beta|$ and $|\alpha-\beta|$, each twice. For degree at most 2 all four singular values are equal. But $\{s,s,1,0\}$ does not split into two equal pairs: $0$ needs a partner, so $s=0$, and then $1$ is alone. So degree at most 3 is impossible.

**Degree 4.** Let $x_1,x_2,x_3$ be the one-qubit gates on $t_1$ between its four CZs. The block is $WM_{ij}W'$ with
$$M_{ij}=\alpha+\beta P+\gamma Q+\delta PQ .$$
Here $P,Q$ are reflections on $(c,t_2)$ from the third and second CZ. The coefficients are $\alpha=(x_3)_{i0}(x_2)_{00}(x_1)_{0j}$, $\beta=(x_3)_{i1}(x_2)_{10}(x_1)_{0j}$, $\gamma=(x_3)_{i0}(x_2)_{01}(x_1)_{1j}$, $\delta=(x_3)_{i1}(x_2)_{11}(x_1)_{1j}$. Use Lemma 2. On $W_k$,
$$\det M_{ij}|_{W_k}=\alpha^2+\delta^2-\beta^2-\gamma^2+2c_k(\alpha\delta-\beta\gamma),\qquad \alpha\delta-\beta\gamma=(x_3)_{i0}(x_3)_{i1}(x_1)_{0j}(x_1)_{1j}\det x_2 .$$
For a unitary $2\times2$ matrix, $|x_{i0}x_{i1}|$ does not depend on the row and $|x_{0j}x_{1j}|$ does not depend on the column. So
$$\kappa:=\bigl|\det M_{ij}|_{W_1}-\det M_{ij}|_{W_2}\bigr|\quad\text{does not depend on } i,j .$$

The singular values of $M_{ij}$ are those of the two $2\times2$ blocks together. One block contains the singular value 0. So $\kappa$ is the product of the singular values of the other block. Put $s=|s_{00}|$ and $s'=|s_{10}|$, so $s^2+s'^2=1$.

The operator $(M_{ij})_{ij}$ on $\mathbb C^2\otimes W_k$ is unitary. So $M_{00}^\dagger M_{00}+M_{10}^\dagger M_{10}=1$ on $W_k$. A singular value $\sigma$ of $M_{00}$ becomes $\sqrt{1-\sigma^2}$ in $M_{10}$. There are two ways to split:

| $M_{00}$ | $M_{10}$ | $\kappa$ from $M_{00}$ | $\kappa$ from $M_{10}$ |
|---|---|---|---|
| $\{s,s\},\{1,0\}$ | $\{s',s'\},\{0,1\}$ | $s^2$ | $s'^2$ |
| $\{s,1\},\{s,0\}$ | $\{s',0\},\{s',1\}$ | $s$ | $s'$ |

In both cases $s=s'$, so $s^2=\frac12$. This means $n\perp m$. ∎

---

## 4. First letter A, last letter D

**How Sections 4–7 work.** Let the word start with a CZ $C_{\rm in}$ and end with a CZ $C_{\rm out}$ that both act on a qubit $q$ of degree 4. Move the outer one-qubit gates through these CZs. Then
$$F=C_{\rm out}\,M\,C_{\rm in}\ (\text{up to a phase}),\qquad M=C_{\rm out}FC_{\rm in},$$
and $q$ has degree 2 in $M$. Lemma 1 applies to $M$ at $q$. Changing the sign of a partner axis multiplies $M$ by a one-qubit gate on $q$. So the signs of partner axes do not matter.

**Lemma 4.** No circuit for $F$ has first letter A, last letter D, and degree 4 at $t_1$.

*Proof.* Here $q=t_1$. $C_{\rm in}=C(n;r)$ with $r$ an axis on $c$. $C_{\rm out}=C(m;\mu)$ with $\mu$ an axis on $t_2$. Lemma 3 gives $n\perp m$. Put $k=m\times n$. Let $u=a_nn+a_kk$. Let $P_1'=\frac12(1-r_zr)$, $P_0'=\frac12(1+r_zr)$, $Z'=Z-r_zr$ and $\tau=(r\times z)$ on $c$. Direct expansion gives
$$O_0=a_mP_1'\,m_2+\tfrac12Z'\,(a_n\mu_2-\mu_nu_2).\tag{4.1}$$
$O_0=0$, and $P_1'$ has a nonzero trace while $Z'$ has trace 0. So $a_m=0$ and $a=u$, and
$$Z'=0\quad\text{or}\quad a_n\mu=\mu_na .$$
For $a_m=0$ the other components are
$$\begin{aligned}O_n&=a_nP_0'\mu_2+\mu_nP_1'a_2,\\ O_k&=a_krP_0'\mu_2+\mu_krP_1'a_2+\tfrac12\mu_m\tau a_2,\\ O_m&=\tfrac12a_k\tau\mu_2+\mu_mrP_1'a_2-\tfrac12\mu_k\tau a_2.\end{aligned}\tag{4.2}$$
They have trace 0, because $\mu_2$ and $a_2$ have trace 0. By (L2), $\gamma=0$, and all $O_v$ and all $O'_v$ are real multiples of one reflection each.

**Case 1: $r=\pm z$.** Take $r=z$. Let $\tilde b=b_nn-b_kk-b_mm$. The reversed operator $Mb_1M^\dagger$ has
$$O'_0=(\tilde b\cdot\mu)P_1\mu_2,\qquad O'_m=b_mP_0+P_1\bigl(\tilde b-(\tilde b\cdot\mu)\mu\bigr)_2.\tag{4.4}$$
$O'_0=0$ gives $\tilde b\cdot\mu=0$. The trace of $O'_m$ is 0, so $b_m=0$. Then $O'_m=P_1\tilde b_2\ne0$. Its square is $P_1$, which is not scalar. Contradiction.

**Case 2: $r\ne\pm z$.** Then $a_n\mu=\mu_na$. Either $\mu=\pm a$, or $a=\pm k$ and $\mu_n=0$. I first show that $a=\pm\mu\in\{\pm n,\pm k\}$.

- If $\mu=\pm a$, then (4.2) becomes $O_n=\pm a_na_2$, $O_k=\pm a_kr\,a_2$, $O_m=0$. These are multiples of one reflection only if $a_n=0$ or $a_k=0$.
- If $a=\pm k$ and $\mu=\mu_kk+\mu_mm$, look at the coefficient of $m_2$. In $O_k$ it is $\pm\frac12\mu_m(r+r_z)$. In $O_m$ it is $\pm\frac12\mu_m\tau$. Here $\tau\ne0$ and $\tau\perp r$. If $\mu_m\neq0$, both are nonzero and they are not proportional. So $\mu_m=0$ and $\mu=\pm k=\pm a$.

Rotate $c$ about $z$ so that $r=(r_x,0,r_z)$, $r_x\ne0$. The sign of $\mu$ does not matter.

*Case 2a: $a=\pm k$, $\mu=k$.* Only $O_k\neq0$, so $e=\pm k$ and $b=b_nn+b_mm$. The reversed components are
$$\begin{aligned}O'_n&=b_nP_0k_2-\tfrac12r_xb_mY(m_2-1),\\ O'_m&=r_zb_mP_0+P_1(b_nn-r_zb_mm)_2+\tfrac12r_xb_mX(1+m_2).\end{aligned}\tag{4.5}$$
The trace of $O'_m$ gives $r_zb_m=0$.
- If $b_m=0$, then $O'_n=\pm P_0k_2$. Its square is $P_0$. Contradiction.
- If $b_m\ne0$, then $r_z=0$ and $r_x=\pm1$. Then $\langle0|O_m'^2|0\rangle_c=\frac14b_m^2(1+m_2)^2=\frac12b_m^2(1+m_2)$. This is not scalar. Contradiction.

*Case 2b: $a=\pm n$, $\mu=n$.* Only $O_n\ne0$, so $e=\pm n$ and $b=b_kk+b_mm$. The reversed components are
$$\begin{aligned}O'_k&=r_zb_kP_0n_2+\tfrac12r_x[b_kXn_2-Y(b_m-b_2)],\\ O'_m&=r_z(b_mP_0-P_1b_2)+\tfrac12r_x[X(b_m+b_2)+b_kYn_2].\end{aligned}\tag{4.6}$$
In (4.6) $b_2$ is the operator $b$ on $t_2$. The trace of $O'_m$ gives $r_zb_m=0$.
- If $r_z\ne0$, then $b_m=0$ and $b=\pm k$. Then $\langle0|O_k'^2|0\rangle_c=r_z^2+\frac14r_x^2(n\mp ik)(n\pm ik)=r_z^2+\frac12r_x^2(1\mp m_2)$. This is not scalar. Contradiction.
- If $r_z=0$, the blocks $\langle0|\cdot|1\rangle_c$ of $O'_k$ and $O'_m$ are $\frac12r_x[b_kn_2+i(b_m-b_2)]$ and $\frac12r_x[b_m+b_2-ib_kn_2]$. Both are nonzero. So one is a real multiple $\lambda$ of the other. The coefficients of $n_2$ give $\lambda b_k=-ib_k$, so $b_k=0$. The coefficients of $1$ give $i\lambda b_m=b_m$, so $b_m=0$. But $|b|=1$. Contradiction. ∎

---

## 5. First and last letter D

**Lemma 5.** No circuit for $F$ has first and last letter D and degree 4 at both targets.

*Proof.* $C_{\rm in}=C(n;n')$ and $C_{\rm out}=C(m;m')$, with $n,m$ on $t_1$ and $n',m'$ on $t_2$. Lemma 3 for $t_1$ and for $t_2$ gives $n\perp m$ and $n'\perp m'$. Put $k=m\times n$ and take $q=t_1$. All operators commute with $Z$. So I can look at the $P_0$ part and the $P_1$ part.

- The $P_0$ part of $O_0$ is $a_nP_0m'_2$ (5.1). So $a_n=0$.
- Then the $P_0$ parts of $O_n$ and $O_k$ are 0. The $P_0$ part of $O_m$ is $a_mn'_2-a_k(m'\times n')_2$ (5.2). This is a unit vector on $t_2$. So $O_m$ is not scalar, and its $R$ coefficient $s\,e_m$ is not 0. By (L1), $R$ is not scalar on $P_0$. So $O_n=O_k=0$, $e=\pm m$, $b\perp m$, $\gamma=0$, and $O_m=\pm R$.
- The $P_1$ part of $O_m$ is $a_k[(m'\cdot m)(k\cdot n')+(m'\cdot k)(n'\times k)_2]$ (5.3). It must be traceless with square 1. So $|a_k|\,|m'\cdot k|\,|n'\times k|=1$. Hence $m'=\pm k$ and $k\perp n'$.

Apply the same result to the reversed circuit. This exchanges $(n,n')$ with $(m,m')$ and sends $k$ to $-k$. So $n'=\pm k$. This contradicts $k\perp n'$. ∎

---

## 6. First and last letter A

**Lemma 6.** No circuit for $F$ has first and last letter A and degree 4 at $t_1$.

*Proof.* $q=t_1$, $C_{\rm in}=C(n;r)$, $C_{\rm out}=C(m;r')$, with $r,r'$ on $c$. Again $n\perp m$ and $k=m\times n$. Rotate $c$ so that $r'=(r'_x,0,r'_z)$. For an operator $G$ in $\{X,Y,Z\}$ let $G_\parallel=(G\cdot r)r$ and $G'=G-G_\parallel$. Let $u=a_nn+a_kk$. Then
$$O_0=\tfrac12a_n(r'_zZ'+r'_xX')+\bigl(a_mP_1'-\tfrac12r'_xa_kY'\bigr)m_2+\bigl(\tfrac12r'_xX_\parallel-r'_zP_1'\bigr)u_2 .\tag{6.1}$$
The three terms are independent, because $1,m_2,u_2$ are orthogonal. $O_0=0$ then gives, in order:
1. The $m_2$ term: $P_1'$ has nonzero trace, so $a_m=0$. Hence $|u|=1$.
2. The $u_2$ term: the trace gives $r'_z=0$. So $r'=\pm x$, and $X_\parallel=0$, which means $r_x=0$.
3. The first term: $X'=X\neq0$, so $a_n=0$ and $a=\pm k$.
4. The $m_2$ term again: $Y'=0$, so $r=\pm y$.

At this point, with $r'=x$, $a=k$,
$$O_n=\tfrac12(Xk_2-Ym_2),\qquad O_m=\pm\tfrac12(n_2-Z).\tag{6.2}$$
$O_n$ and $O_m$ have trace 0. By (L1) both are multiples of the same reflection. But they are nonzero and not proportional. Contradiction. ∎

---

## 7. First letter A, last letter B

**Lemma 7.** Let a circuit for $F$ have first letter A, last letter B, and degree 4 at $c$. Then every one-qubit gate on $c$ is diagonal or anti-diagonal.

*Proof.* Here $q=c$. $C_{\rm in}=C(r;\nu_1)$ and $C_{\rm out}=C(r';\mu_2)$. The axes $r,r'$ are on $c$, $\nu$ is on $t_1$, $\mu$ is on $t_2$. Write $a=\alpha r'+w$ with $w\perp r'$. Then $C_{\rm out}aC_{\rm out}=\alpha r'+w\,\mu_2$ (7.0). Let $w_h,r'_h$ be the parts orthogonal to $z$, and $\tilde w=z\times w$. Choose $f,g$ so that $(\nu,f,g)$ is a right-handed frame. Let $S'=\frac12(f_1f_2+g_1g_2)$. Let $\mu'=\mu-\mu_\nu\nu$. Let $T'$ be the part of $T_\mu$ with $f_1$ or $g_1$. Then
$$O_0=\alpha(r'_h\!\cdot r)S'+\tfrac12w_z(\mu_2-\mu_\nu\nu_1+r_z\mu'_1)+\tfrac12(w_h\!\cdot r)\mu'_1+\tfrac12(\tilde w\cdot r)T'.\tag{7.1}$$
$O_0=0$. The only term on $t_2$ alone is $\frac12w_z\mu_2$, so $w_z=0$. In $S'$ the operator $f_1$ multiplies a multiple of $f_2$. In $T'$ it multiplies $(f\times\mu)_2$, which is orthogonal to $f$. The same holds for $g$. Not both $f\times\mu$ and $g\times\mu$ vanish. So
$$\text{(i) }\alpha\,r'_h\!\cdot r=0,\qquad\text{(ii) }\tilde w\cdot r=0,\qquad\text{(iii) }w\cdot r=0\ \text{ or }\ \mu=\pm\nu .$$

**Case $w\neq0$.** Rotate $c$ so that $w=\omega x$, $\omega>0$. Then $r'=(0,r'_y,r'_z)$, and (ii) gives $r_y=0$.

*If $r=\pm z$,* take $r=z$. Let $\lambda=\alpha r'_y$. Then
$$\langle0|M^\dagger aM|1\rangle_c=(-i\lambda+\omega\mu_2)S\nu_1=S\,(N\otimes1),\qquad N=(-i\lambda+\omega\mu)\nu .\tag{7.2}$$
By Lemma 1 this block is $p+qR$ with complex $p,q$. So its eigenvalues have even multiplicity. $N$ is a nonzero multiple of a unitary. Let $m_1,m_2$ be its eigenvalues. The eigenvalues of $S(N\otimes1)$ are $m_1,m_2,g,-g$ with $g^2=m_1m_2\neq0$. Even multiplicity needs $\{m_1,m_2\}=\{g,-g\}$. Then $m_1m_2=-g^2$. Contradiction.

*If $r\ne\pm z$,* then $w\cdot r=\omega r_x\neq0$. So (iii) gives $\mu=\pm\nu$. Take $\mu=\nu$. The component along $r$ is
$$O_r=\alpha r'_zr_z+\tfrac12\omega r_x(\nu_1+\nu_2).\tag{7.3}$$
$\nu_1+\nu_2$ has eigenvalues $2,-2,0,0$. So $O_r$ has three different eigenvalues and is not of the form $p+qR$. Contradiction.

**Case $w=0$.** So $a=\pm r'$, and (i) gives $r'_h\cdot r=0$. The reversed circuit starts with B and ends with A. Exchange $t_1,t_2$ and apply the same argument. This gives $b=\pm r$ and $r_h\cdot r'=0$.

Suppose $r'\ne\pm z$. Rotate $c$ so that $r'=(r'_x,0,r'_z)$ with $r'_x\ne0$. Then $r_x=0$, and
$$O_x=\pm\tfrac12r'_x(\nu_1+\nu_2).\tag{7.4}$$
This again has three different eigenvalues. Contradiction. So $r'=\pm z$. By reversal, $r=\pm z$.

Now $M^\dagger aM=\pm C_{\rm in}ZC_{\rm in}=\pm Z$. So $O_z=\pm1$ and $O_x=O_y=0$. By (L1), $\gamma b=\pm z$ and $\gamma=\pm1$.

Let $g_0,\dots,g_4$ be the gates on $c$ in time order. $r=\pm z$ means that $g_0$ is diagonal or anti-diagonal. $b=\pm z$ gives the same for $g_1$, $\gamma=\pm1$ for $g_2$, $a=\pm z$ for $g_3$, and $r'=\pm z$ for $g_4$. ∎

**Corollary 8.** No circuit for $F$ has counts $(A,B,D)=(2,2,2)$.

*Proof.* All degrees are 4. Look at the first and the last letter.
- $\{A,D\}$ in either order: Lemma 4, with time reversal if needed.
- $\{B,D\}$ in either order: the same after $t_1\leftrightarrow t_2$.
- D and D: Lemma 5. A and A: Lemma 6. B and B: Lemma 6 after $t_1\leftrightarrow t_2$.
- $\{A,B\}$ in either order: by Lemma 7 (with $t_1\leftrightarrow t_2$ if needed), all gates on $c$ are diagonal or anti-diagonal. Start $c$ in $|1\rangle$. It stays in a basis state. So each A or B acts as $1$ or $Z$ on its target. The rest is $S\propto L_2DL_1DL_0$, where the $L_j$ are products of one-qubit gates on $t_1,t_2$. Then $SL_0^\dagger D\propto L_2DL_1$. The operator Schmidt rank across $t_1|t_2$ is 2 on the right. On the left, $SL_0^\dagger D=\bar LSD$ with $\bar L$ local, and $SD$ has four equal Schmidt weights $\frac14$. Contradiction. ∎

---

## 8. Control

**Lemma 9.** In a circuit for $F$, the control has degree at least 3. If it has degree 3, all gates on $c$ are diagonal or anti-diagonal.

*Classical control.* Suppose all gates on $c$ are diagonal or anti-diagonal. Move each $X_c$ to the end; $X_c\,\mathrm{CZ}=\mathrm{CZ}\,X_cZ_t$. The total number of $X_c$ is even, because $F$ keeps $|0\rangle_c$. After this, $|0\rangle_c$ gives a target circuit $U_0\propto1$. $|1\rangle_c$ gives a target circuit $U_1\propto S$. $U_1$ is $U_0$ with one extra $Z_t$ inserted at each CZ on $c$.

*Degree 0, 1, 2.*
- Degree 0: $F$ would be a product across $c|t_1t_2$. It is not.
- Degree 1 or 2: with $M=F$, $F a_cF=a_zZ+(a_h\cdot\sigma_c)S$. Let $a_h\ne0$. The component along $a_h$ is $|a_h|S$. But $S$ has eigenvalues $1,1,1,-1$, and Lemma 1 needs even multiplicities. (For degree 1, $M^\dagger aM=b$, and the component must be scalar.) So $a=\pm z$, and then $b=\pm z$ and $\gamma=\pm1$. So the control is classical.
  - Degree 1: $S\propto U_1U_0^{-1}$ is a multiple of a reflection. But $\mathrm{Tr}S=2\ne0$. Contradiction.
  - Degree 2: $S\propto R_2R_1$ for two reflections. On each block of Lemma 2, $K=R_2R_1$ satisfies $K^2=2cK-1$ (8.2). So the eigenvalues of $R_2R_1$ form pairs $\{\lambda,\bar\lambda\}$. The eigenvalues of $S$ times a phase $\kappa$ are $\kappa,\kappa,\kappa,-\kappa$. One pair is $\{\kappa,\kappa\}$, so $\kappa$ is real. The other pair is $\{\kappa,-\kappa\}$, which is not of the form $\{\lambda,\bar\lambda\}$. Contradiction.

*Degree 3.* Let $|n_j\rangle$ and $|m_i\rangle$ be the eigenbases on $c$ of the first CZ axis (at the input) and the last CZ axis (at the output). Then
$$N_{ij}=\langle m_i|F|n_j\rangle_c=x_{ij}+y_{ij}S,\qquad x_{ij}=\langle m_i|0\rangle\langle0|n_j\rangle,\quad y_{ij}=\langle m_i|1\rangle\langle1|n_j\rangle .$$
From the circuit, $N_{ij}=W R_3^{\,i}(\alpha_{ij}+\beta_{ij}R_2)V R_1^{\,j}$ with unitaries $W,V$ and reflections $R_1,R_2,R_3$. Here $\alpha_{ij}=(x_2)_{i0}(x_1)_{0j}$ and $\beta_{ij}=(x_2)_{i1}(x_1)_{1j}$, where $x_1,x_2$ are the two inner gates on $c$.

The singular values of the circuit form are two pairs. Those of $x+yS$ are $|x+y|$ three times and $|x-y|$ once. So $|x_{ij}+y_{ij}|=|x_{ij}-y_{ij}|$. So each $N_{ij}$ is 0 or a multiple of a unitary.

*Claim: each $n_j$ is a computational basis state.*
- Suppose $N_{0j}$ and $N_{1j}$ are nonzero. Then $N_{1j}N_{0j}^{-1}$ is, up to a scalar and a unitary conjugation, $K=R_3e^{i\theta R_2}$. On each block of Lemma 2, $K^2=(2i\sin\theta\,c)K+1$ (8.1). So the eigenvalues of $K$ form pairs $\{\lambda,-\bar\lambda\}$. The operator $N_{1j}N_{0j}^{-1}$ is a function of $S$. So its eigenvalues are $\lambda_1$ three times and $\lambda_2$ once. One pair is $\{\lambda_1,\lambda_1\}$, so $\lambda_1=-\bar\lambda_1$. The other pair gives $\lambda_2=-\bar\lambda_1=\lambda_1$. So $N_{1j}\propto N_{0j}$, that is, $x_{1j}y_{0j}=x_{0j}y_{1j}$. This reads $\langle0|n_j\rangle\langle1|n_j\rangle\det(\langle m_i|l\rangle)_{il}=0$. The determinant is not 0. So $\langle0|n_j\rangle=0$ or $\langle1|n_j\rangle=0$.
- Suppose $N_{ij}=0$ for some $i$. Then $x_{ij}=y_{ij}=0$. If both $\langle0|n_j\rangle$ and $\langle1|n_j\rangle$ were nonzero, $m_i$ would be 0. So one of them is 0.

By time reversal each $m_i$ is a computational basis state. So the first and the last gate on $c$ are diagonal or anti-diagonal. Moreover $N_{ij}=0$ for two index pairs, one in each row and one in each column. For these pairs $\alpha_{ij}=\beta_{ij}=0$. Take the pairs $(1,0),(0,1)$; the other choice is the same with the rows of $x_2$ exchanged. Then $(x_2)_{10}(x_1)_{00}=(x_2)_{11}(x_1)_{10}=0$. If $(x_1)_{00}\ne0$, then $(x_2)_{10}=0$. So $x_2$ is diagonal and $(x_1)_{10}=0$. If $(x_1)_{00}=0$, then $x_1$ is anti-diagonal and $(x_2)_{11}=0$. In both cases $x_1$ and $x_2$ are diagonal or anti-diagonal. ∎

Shende and Markov [1] have general results on degrees of controlled gates. The proof above does not need them.

---

## 9. Counting

**Lemma 10.** A circuit for $F$ with at most six CZs has counts $(A,B,D)=(2,2,2)$, $(2,1,3)$ or $(1,2,3)$.

*Proof.* Lemmas 3 and 9 give $A+D\ge4$, $B+D\ge4$ and $d:=A+B\ge3$. Adding the first two gives $d+2D\ge8$. Also $D\le6-d$.
- $d=3$: $D\ge\frac52$ and $D\le3$, so $D=3$ and $A,B\ge1$.
- $d=4$: $D=2$ and $A=B=2$.
- $d=5$: $D\le1$ gives $d+2D\le7$. $d=6$: $D=0$ gives $6$. Both are too small. ∎

So five or fewer CNOTs are impossible. Corollary 8 excludes $(2,2,2)$. Only $D=3$ remains.

---

## 10. Three D gates

**Lemma 11.** No circuit for $F$ has counts $(2,1,3)$ or $(1,2,3)$.

*Proof.* The control has degree 3. By Lemma 9 it is classical. So
$$U_0=L_3DL_2DL_1DL_0\propto1,\qquad U_1=L_3'DL_2'DL_1'DL_0'\propto S .$$
The $L_j$ are local. $L'_j$ is $L_j$ with some gates $Z$ inserted. There are three insertions in total. I call the place of $L_j$ *slot* $j$.

**Step 1: Schmidt weights.** For a one-qubit unitary $g$ let $\beta(g)=|g_{00}|^2$. Call $g$ *monomial* if $\beta\in\{0,1\}$ and *balanced* if $\beta=\frac12$. Split $g=g_d+g_o$ into diagonal and off-diagonal parts. Then
$$D(g\otimes h)D=g_d\otimes h_d+g_o\otimes Zh_d+g_dZ\otimes h_o+g_oZ\otimes Zh_o .$$
The factors on each side are mutually orthogonal. So the Schmidt weights are the four products of $\beta(g)$ or $1-\beta(g)$ with $\beta(h)$ or $1-\beta(h)$.

**Step 2: types.** From $U_0\propto1$, both $DL_1D$ and $DL_2D$ equal $D$ up to local gates. The weights of $D$ are $\frac12,\frac12,0,0$. So in slots 1 and 2 of $U_0$ **one gate is monomial and the other is balanced**. From $U_1\propto S$, both $DL_1'D$ and $DL_2'D$ equal $SD$ up to local gates. The weights of $SD$ are $\frac14$ four times. So in slots 1 and 2 of $U_1$ **both gates are balanced**.

**Step 3: same wire.** Let $p$ be the target with the monomial gate $g$ in slot 1. The $p$-operators in $DL_1D$ span $\mathcal V=\mathrm{span}\{g,gZ\}$. From $DL_1D\propto L_2^\dagger DL_3^\dagger L_0^\dagger$ they also span $l^\dagger\,\mathrm{span}\{1,Z\}\,l'$, where $l$ is the $p$-gate of $L_2$ and $l'$ is unitary. Compute $\mathcal V\mathcal V^\dagger$ in both ways. The first is $g\,\{\text{diagonal}\}\,g^\dagger$, which is the diagonal matrices. The second is $l^\dagger\{\text{diagonal}\}\,l$. So $l$ is monomial. So **$p$ carries the monomial gate in both slots**.

**Step 4: places of the insertions.** On $p$, slots 1 and 2 change from monomial to balanced. Each needs at least one insertion on $p$. So $p$ is the target with two CZs to $c$. By symmetry let $p=t_1$. There is exactly one insertion on $t_1$ in slot 1 and one in slot 2. The third insertion is on $t_2$, in some slot $j$.

**Step 5: frame.** Refer all gates to the input by the one-qubit gates of $U_0$. The gates on $t_1$ in slots 1 and 2 are monomial. So all D gates have the same axis $\zeta$ on $t_1$, up to sign:
$$U_0=L\,C_3C_2C_1,\qquad C_j=C(\eta_j\zeta;\alpha_j),\quad \eta_j=\pm1,$$
with $L$ local and $\alpha_j$ axes on $t_2$. $U_1$ is the same product with a reflection $s_1$ on $t_1$ between $C_1,C_2$, a reflection $s_2$ on $t_1$ between $C_2,C_3$, and a reflection $\tau$ on $t_2$ in slot $j$. "Balanced" means $(s_i\cdot\zeta)^2=\frac12$.

*The $\alpha_j$ are orthonormal.* $U_0\propto1$, so $C_3C_2C_1\propto L^{-1}$ is local. On $\zeta=+1$ it is the ordered product of the $\alpha_j$ with $\eta_j=-1$. On $\zeta=-1$ it is the ordered product of the others. These two products agree up to a phase. So one $\alpha_j$ is a phase times the product of the other two. Since $uv=u\cdot v+i(u\times v)$, this forces the three axes to be orthonormal.

*Two maps.* Let $\Lambda(O)=L^{-1}OL$ and $\Psi(O)=(L^{-1}U_1)O(L^{-1}U_1)^{-1}$. $U_1\propto S$ gives $\Psi(O)=\Lambda(SOS)$. $\Lambda$ is also conjugation by $C_3C_2C_1$. The rules of Section 1 give $\Lambda(\zeta_1)=\zeta_1$ and $\Lambda((\alpha_2)_2)=\eta_1\eta_3(\alpha_2)_2$. $\Lambda$ is local, so $\Psi$ sends operators on $t_1$ to operators on $t_2$, and the reverse.

**Step 6: $\tau$ in slot 1.** Conjugation by $s_1$ sends $\zeta$ to $v=2(s_1\cdot\zeta)s_1-\zeta$. Since $(s_1\cdot\zeta)^2=\frac12$, $v\perp\zeta$. It also sends $v$ to $\zeta$. I omit qubit indices: $\zeta,v$ act on $t_1$, the $\alpha$'s on $t_2$.

*Input $\zeta$ on $t_1$.*
$$\zeta\xrightarrow{C_1}\zeta\xrightarrow{s_1,\tau}v\xrightarrow{C_2}v\alpha_2\xrightarrow{s_2}v'\alpha_2 .$$
After $C_3$ the result must act on $t_2$ only. A part of $v'$ orthogonal to $\zeta$ would remain on $t_1$. So $v'=\delta\zeta$ with $\delta=\pm1$. Then $C_3$ gives $\delta\eta_3\alpha_2$. So $\Lambda(\zeta_2)=\delta\eta_3\alpha_2$, which means that **$\zeta_2$ is the operator $\delta\eta_1\alpha_2$ on $t_2$**. Also $s_2$ exchanges $v$ and $\delta\zeta$, so it sends $\zeta$ to $\delta v$.

*Input $v$ on $t_1$.* Let $\alpha_1'$ be the image of $\alpha_1$ under $\tau$. Write $\alpha'_1=x\alpha_2+y$ with $y\perp\alpha_2$.
$$v\xrightarrow{C_1}v\alpha_1\xrightarrow{s_1,\tau}\zeta\alpha'_1\xrightarrow{C_2}x\zeta\alpha_2+\eta_2y\xrightarrow{s_2}x\delta v\alpha_2+\eta_2y\xrightarrow{C_3}\text{an operator on }t_2 .$$
So $x=0$. Also $y=\alpha_1'$ has no part orthogonal to $\alpha_3$, so $\alpha'_1=\pm\alpha_3$. Since $\alpha_1'=2(\tau\cdot\alpha_1)\tau-\alpha_1$, the axis $\tau$ is in the plane of $\alpha_1,\alpha_3$. So **$\tau$ sends $\alpha_2$ to $-\alpha_2$**.

*Input $\alpha_2$ on $t_2$.*
$$\alpha_2\xrightarrow{C_1}\eta_1\zeta\alpha_2\xrightarrow{s_1,\tau}-\eta_1v\alpha_2\xrightarrow{C_2}-\eta_1v\xrightarrow{s_2}-\eta_1\delta\zeta\xrightarrow{C_3}-\eta_1\delta\zeta .$$
So $\Psi(\zeta_2)=\delta\eta_1\Psi(\alpha_2)=-\zeta_1$. But $\Psi(\zeta_2)=\Lambda(S\zeta_2S)=\Lambda(\zeta_1)=+\zeta_1$. **Contradiction.**

**Step 7: other slots.** Let $\tau$ be in slot 0. The input $v$ on $t_1$ is not changed by $\tau$. The second chain holds with $\alpha_1'=\alpha_1$. It forces $\alpha_1=\pm\alpha_3$. This contradicts orthonormality. Slots 2 and 3 become slots 1 and 0 in the reversed circuit. ∎

---

## 11. Conclusion

*Proof of Theorem 1.* By Lemma 10, a circuit with at most six CNOTs has counts $(2,2,2)$, $(2,1,3)$ or $(1,2,3)$. Corollary 8 and Lemma 11 exclude them. So at least seven CNOTs are needed. Cruz and Murta [2] give a seven-CNOT circuit. The verifier also multiplies out an explicit seven-CZ circuit with layout `DABBDAD` and gets $F$ exactly in $\mathbb Q(e^{i\pi/8})$. ∎

*Theorem 2* is Lemma 3 and Lemma 9.

**Consistency.** The seven-CNOT circuit has degrees $(4,5,5)$. This agrees with Theorem 2.

---

## 12. What the verifier does and does not do

Run `python3 -I -B verify_all.py`. It needs only the Python standard library.

- It checks every numbered operator identity as a polynomial identity over $\mathbb Q(i)$, for all unit vectors.
- It checks the finite facts: Schmidt weights, eigenvalue multiplicities, the sign chain of Section 10 for all signs and frames, the count table and the 90 words.
- It cross-checks Lemmas 4–7 on a finite set of rational axes. This part is a test, not a proof.
- It checks the seven-CNOT circuit exactly.
- It runs negative controls that must be rejected.

The arguments between the identities are in this file. The program does not formalise them.

Separately, a floating-point least-squares search over all axes (200 random starts per lemma) found no solution of the two-sided conditions of Lemmas 4, 5 and 6. For Lemma 7 it found only $r,r'=\pm z$ with $|\gamma|=1$. This is supporting evidence only. The proof does not use it.

## References

1. V. V. Shende and I. L. Markov, *On the CNOT-cost of TOFFOLI gates*, [arXiv:0803.2316](https://arxiv.org/abs/0803.2316). It states the open question: "the CNOT-cost of the controlled-swap (Fredkin gate) remains unresolved."
2. P. M. Q. Cruz and B. Murta, *Shallow unitary decompositions of quantum Fredkin and Toffoli gates for connectivity-aware equivalent circuit averaging*, [arXiv:2305.18128](https://arxiv.org/abs/2305.18128), [doi:10.1063/5.0187026](https://doi.org/10.1063/5.0187026). It has the seven-CNOT circuit.
3. N. Yu and M. Ying, *Optimal simulation of three-qubit gates*, [arXiv:1301.3727](https://arxiv.org/abs/1301.3727). The abstract states that five arbitrary two-qubit gates are necessary and sufficient for the Fredkin gate. This was the previous lower bound.
