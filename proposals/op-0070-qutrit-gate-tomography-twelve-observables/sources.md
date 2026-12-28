# Sources, proofs and search record

## 1. Sources opened

| # | Source | What I read | What I use |
|---|---|---|---|
| 1 | G. Gutoski, N. Johnston, *J. Math. Phys.* **55**, 032201 (2014), [doi:10.1063/1.4867625](https://doi.org/10.1063/1.4867625), read as [arXiv:1309.0840v3](https://arxiv.org/abs/1309.0840) | Sections 1 to 3, 7.1, 7.4, Theorem 5.1 | The question. 6 observables for a qubit gate, $4d^2-2d-4$ for $d\ge3$. The remark that $2d^2-1$ generic observables suffice. |
| 2 | M. Kech, P. Vrana, M. M. Wolf, *J. Phys. A* **48**, 265303 (2015), [doi:10.1088/1751-8113/48/26/265303](https://doi.org/10.1088/1751-8113/48/26/265303), read as [arXiv:1503.00506v2](https://arxiv.org/abs/1503.00506) | Sections II, III.A, IV.D | The bound $d^2+4d-6$ (Proposition IV.10 with $r=n=d$). It is 6 for a qubit and 15 for a qutrit. The notion of a stable measurement. |
| 3 | C. H. Baldwin, A. Kalev, I. H. Deutsch, *Phys. Rev. A* **90**, 012110 (2014), [doi:10.1103/PhysRevA.90.012110](https://doi.org/10.1103/PhysRevA.90.012110), read as [arXiv:1404.2877v2](https://arxiv.org/abs/1404.2877) | Section III.A | $d^2+d$ outcomes for a gate, outside a set of measure zero. |
| 4 | T. Heinosaari, L. Mazzarella, M. M. Wolf, *Commun. Math. Phys.* **318**, 355 (2013), [doi:10.1007/s00220-013-1671-8](https://doi.org/10.1007/s00220-013-1671-8), read as [arXiv:1109.5478v3](https://arxiv.org/abs/1109.5478) | Abstract, Propositions 1 to 5 | Background: the same question for pure states. |
| 5 | R. Budney, B. A. Burton, *Experimental Mathematics* **31**, 988 (2022), [doi:10.1080/10586458.2020.1740836](https://doi.org/10.1080/10586458.2020.1740836), read as [arXiv:0810.2346v6](https://arxiv.org/abs/0810.2346) | Theorem 2.2 (Hantzsche test) | Lower bound 5 for a qubit gate. |

DOIs, volumes and page numbers were checked against Crossref. I read the arXiv versions, not the journal PDFs.

**Note on source 2.** Proposition IV.8, read literally for $n=k=3$, says that the set of qutrit gates has no embedding in $\mathbb R^9$. That would give 10 instead of 9 for robust sets. The same formula with $n=3$, $k=1$ would exclude an embedding of $\mathbb{CP}^2$ in $\mathbb R^7$, but seven observables are known to do this (source 4). The formula seems to be shifted by one. I use only the elementary bound 9.

## 2. Notation

$T_{ab}(U)=\mathrm{Tr}(\lambda_aU\lambda_bU^\dagger)$, with $\lambda_1,\dots,\lambda_7$ the Gell-Mann matrices and $\lambda_8=\mathrm{diag}(1,1,-2)$. An observable is a real $8\times8$ table $c_{ab}$, and its value is $\sum c_{ab}T_{ab}(U)$. This is the general form of the statement: the parts of $H$ that contain an identity factor give a constant. Two gates have equal $T$ if and only if they differ by a phase.

## 3. Lower bounds

**Qutrit, 9.** The gates form a closed manifold of dimension 8. The values are continuous in $U$. By invariance of domain, no continuous injective map sends a closed 8-manifold into $\mathbb R^8$. So 8 observables fail.

**Qubit, 5.** The gates form $SO(3)=\mathbb{RP}^3$. Suppose four observables identify every gate. The map $A$ is linear in the rotation matrix $R$ and injective on $SO(3)$. A tangent vector at $R$ is a multiple of $\Omega R$, where $\Omega$ generates rotations $R_\theta$ about one axis. Since $R_\theta-R_{-\theta}=2\sin\theta\thinspace\Omega$, this tangent vector is a multiple of a difference of two rotations, so $A$ does not vanish on it. Then $A$ is a smooth embedding of $\mathbb{RP}^3$ in $\mathbb R^4$. The Hantzsche test forbids this: the torsion of $H_1$ would split as $A\oplus B$ with $A\cong\mathrm{Hom}(B,\mathbb Q/\mathbb Z)$, so its order would be a square, but the order is 2.

## 4. Five observables identify every qubit gate

Let $R$ be the rotation matrix of the gate. Measure

$$R_{xz},\quad R_{yz},\quad R_{zy},\quad R_{xx}-2R_{yy},\quad R_{yx}+2R_{xy}.$$

*Proof.* Let $R,R'$ have equal values and put $D=R-R'$. The five equations leave

$$D=\begin{pmatrix}2a&-b&0\\2b&a&0\\d&0&e\end{pmatrix}.$$

Also $D=(RR'^{T}-1)R'$. A rotation by $\theta$ minus the identity has singular values $(s,s,0)$ with $s=2\sin(\theta/2)$. So $D$ has singular values $(s,s,0)$. Hence $0=\det D=2e(a^2+b^2)$.

- If $a=b=0$, then $D$ has rank at most 1. Two equal singular values then force $D=0$.
- If $e=0$, then $D^TD=\mathrm{diag}(4(a^2+b^2)+d^2,\ a^2+b^2,\ 0)$. The first two entries must be equal, so $3(a^2+b^2)+d^2=0$ and $D=0$. ∎

## 5. Fourteen observables identify every qutrit gate

**The set.** Let $v$ be the complex $2\times2$ matrix with entries, for $s=1,2$,

$$v_{s1}=2U_{s1}\bar U_{33}+U_{s3}\bar U_{32},\qquad v_{s2}=2U_{s2}\bar U_{33}-U_{s3}\bar U_{31}.$$

For $\gamma\in\mathbb C^2$ let $C(\gamma)=\gamma e_3^\dagger+e_3\gamma^\dagger$, and let $t(\gamma)$ be the traceless part of the upper-left $2\times2$ block of $UC(\gamma)U^\dagger$. Measure the real and imaginary parts of $v$ (8 numbers), and $t(\gamma_1)$, $t(\gamma_2)$ (3 numbers each), with

$$\gamma_1=(1,0),\qquad\gamma_2=(0,1+i).$$

**Step 1, normal form.** Every $U$ can be written as $\mathrm{diag}(g,z)\,U_c\,\mathrm{diag}(h,1)$ with $g\in U(2)$, $|z|=1$, $h\in SU(2)$ and

$$U_c=\begin{pmatrix}-c&0&s\\0&1&0\\s&0&c\end{pmatrix},\qquad c=|U_{33}|,\quad s=\sqrt{1-c^2}.$$

To see this, choose $z$ and $h$ to bring row 3 to $(s,0,c)$. The first two rows are then fixed up to $U(2)$. Direct calculation gives

$$v(U)=\bar z\,g\,v_c\,h,\qquad t_U(\gamma)=g\,t_c(h\gamma)\,g^\dagger,\qquad v_c=\begin{pmatrix}-2c^2&-s^2\\0&2c\end{pmatrix}.$$

As a vector of Pauli components, $t_c(\delta)=s\,(\mathrm{Re}\,\delta_2,\ \mathrm{Im}\,\delta_2,\ -c\,\mathrm{Re}\,\delta_1)$.

**Step 2, $c$ is known.** $\Vert v\Vert^2=5c^4+2c^2+1$ increases strictly with $c$.

Let $U,U'$ have equal values. They have the same $c$. A global phase of the gate can be used to set $z=z'=1$ (it is absorbed in $g$). Put $K=g^{-1}g'$ and $L=h'h^{-1}$. Then

$$Kv_cL=v_c\quad(1),\qquad K\,t_c(L\delta)\,K^\dagger=t_c(\delta)\ \text{ for }\delta=h\gamma_1,\ h\gamma_2\quad(2).$$

It remains to show that $U'$ equals $U$ up to a phase.

**Step 3, $c=1$.** Here $v_c$ is invertible and $U_c=\mathrm{diag}(-1,1,1)$, so $U'=\mathrm{diag}(gKv_cL h,2)/2=\mathrm{diag}(gv_ch,2)/2=U$.

**Step 4, $c=0$.** Here $v_c$ has the single entry $-1$ in place (1,2). By (1), $K=\mathrm{diag}(e^{i\lambda},e^{i\mu})$ and $L=\mathrm{diag}(e^{i\lambda},e^{-i\lambda})$. Condition (2) reads $e^{i(\mu-2\lambda)}\delta_2=\delta_2$. Since $h\gamma_1,h\gamma_2$ are linearly independent over $\mathbb C$, one of them has $\delta_2\ne0$. So $\mu=2\lambda$. Then $\mathrm{diag}(K,1)U_0\,\mathrm{diag}(L,1)=e^{i\lambda}U_0$, which is the same gate.

**Step 5, $0<c<1$: the residual circle.** Put $A=4c^2+s^2$ and $B=s^2-4c^2$. The traceless parts of $v_c^\dagger v_c$ and $v_cv_c^\dagger$ point along

$$n=(4c^2,0,-A),\qquad m=(-4c,0,B),\qquad|n|=|m|.$$

They are nonzero, so $L$ commutes with $v_c^\dagger v_c$, which has distinct eigenvalues. Hence $L=\exp(i\varphi\,\hat n\cdot\sigma)$, and (1) gives $K=\exp(-i\varphi\,\hat m\cdot\sigma)$.

- If $\sin\varphi=0$, then $L=K=\pm1$. For the minus sign, (2) gives $t_c(\delta)=0$ for both $\delta$. That puts both in the real line spanned by $(i,0)$, but they are independent. So $K=L=1$ and $U'=U$.
- Let $\sin\varphi\ne0$. Define the real-linear map $N_\varphi(\delta)=K\,t_c(L\delta)\,K^\dagger-t_c(\delta)$ from $\mathbb C^2=\mathbb R^4$ to $\mathbb R^3$. Condition (2) says that the real plane $P=\mathrm{span}_{\mathbb R}(h\gamma_1,h\gamma_2)$ lies in $\ker N_\varphi$.

**Step 6, $N_\varphi$ has rank at least 2.** Let $w\in\mathbb R^3$ be orthogonal to the image of $N_\varphi$. Let $w'$ be the vector that the rotation by $K$ sends to $w$. Put $q(w)=(-cw_3,\ w_1+iw_2)$. Then $w\cdot t_c(\delta)=s\,\mathrm{Re}\langle q(w),\delta\rangle$, and the orthogonality is $q(w')=Lq(w)$. Its first component is

$$-cw_3'=-cw_3\cos\varphi+i\sin\varphi\,\bigl(-c\hat n_3w_3+\hat n_1(w_1+iw_2)\bigr).$$

Suppose $w_3=0$. The imaginary part gives $\hat n_1w_1=0$, so $w_1=0$. Both $|w'|=|w|$ and $|q(w')|=|q(w)|$ hold, so $(1-c^2)w_3'^2=0$ and $w_3'=0$. The real part gives $\sin\varphi\,\hat n_1w_2=0$, so $w_2=0$. Therefore $w\mapsto w_3$ is injective on the space of such $w$. This space has dimension at most 1, so the rank is at least 2.

**Step 7, the plane $P$ is not in the kernel.** By Step 6 the kernel has dimension at most 2. So $P\subseteq\ker N_\varphi$ means $P=\ker N_\varphi$. Two identities hold.

- Complex conjugation: $t_c(\bar\delta)=\overline{t_c(\delta)}$, and $n,m$ have no $y$ component, so $\overline{K_\varphi}=K_{-\varphi}$ and $\overline{L_\varphi}=L_{-\varphi}$. Hence $\ker N_{-\varphi}=\overline{\ker N_\varphi}$.
- $N_{-\varphi}(\delta)=-K^\dagger N_\varphi(L^\dagger\delta)K$. Hence $\ker N_{-\varphi}=L\ker N_\varphi$.

So $\overline P=LP$. For a real plane with basis $a,b$, the number $\det(a,b)$ is defined up to a nonzero real factor. For $P$ it is $\det(\gamma_1,\gamma_2)=1+i$, because $\det h=1$. For $LP$ it is the same, and for $\overline P$ it is $1-i$. So $(1-i)/(1+i)=-i$ would be real. This is a contradiction. ∎

**Limit of this set.** It is injective but not an embedding. At gates with $U_{33}=0$ there are directions in which all fourteen values are stationary. So it needs exact data. In the language of source 2 it is not stable. The thirteen observables below do not have this defect in the numerical tests.

## 6. Thirteen observables, numerical

Table `T_C`, `T_D`, `T_W` in `verify_proposal.py`. The set is invariant under left multiplication by $SU(2)$ on levels 1 and 2:

- $\mathrm{Tr}(\lambda_aUCU^\dagger)$ for $a=1,2,3$,
- $\mathrm{Tr}(\lambda_8UD_jU^\dagger)$ for $j=1,2$,
- two quadruplets built from $\lambda_4,\dots,\lambda_7$ on the left.

All coefficients are integers of size at most 5. Let $A$ be the map to the thirteen values after the observables are made orthonormal. Define

$$\kappa=\min_{U\ne V}\ \Vert A(T(U)-T(V))\Vert\,/\,\Vert T(U)-T(V)\Vert .$$

- Levenberg–Marquardt from 8,000 random pairs: smallest value 0.0776, no zero.
- Separate search over tangent directions, 2,000 starts: 0.0776.
- Four separate continuous optimisations of the set inside this symmetry class ended at 0.084.

This is not a proof. A certified lower bound $\kappa>0$ would make $N\le13$ a theorem.

## 7. Search for twelve observables

Each run starts from a random set in a symmetry class. It then moves the set to increase $\kappa$ over the ambiguous pairs found so far. A run counts as a success if no ambiguous pair remains.

| Observables | Left group | Right group | Runs | Successes | Best run |
|---|---|---|---|---|---|
| 13 (control) | $SU(2)$ | none | 154 | **3** | 0 |
| 13 (control) | $U(2)$ | none | 54 | 0 | 0.141 |
| 13 (control) | $SO(3)$ | none | 42 | 0 | 0.531 |
| 12 | $SU(2)$ | none | 3,777 | 0 | 0.297 |
| 12 | $SU(2)$ | $U(1)$, two charge choices | 924 | 0 | 0.047 |
| 12 | $SU(2)$ | $SU(2)$ or $SO(3)$ | 78 | 0 | 0.500 |
| 12 | $U(2)$ | none or $U(1)$ | 604 | 0 | 0.094 |
| 12 | $SO(3)$ | none | 313 | 0 | 0.125 |
| 12 | $SO(3)$ | $U(1)$ or $SU(2)$ | 91 | 0 | 0.359 |
| 12 | $U(1)$ or two-torus | none or $U(1)$ | 207 | 0 | 0.688 |
| 12 | none | none | 45 | 0 | 0.984 |
| **12, total** | | | **6,039** | **0** | |

Classes are named by the symmetry group acting on the left and on the right of $U$. "Best run" is the smallest fraction of random starting pairs that still led to an ambiguous pair, over all runs in the class. For thirteen observables the same program finds good sets, but rarely. So the failure for twelve is evidence, not proof.

An early version of this search also stopped at false minima where $U$ and $V$ almost coincide. For this reason the final version tests tangent directions separately.

## 8. File format

`--ambiguous FILE` and `--search FILE` read a JSON object.

- `observables`: a list of observables. Each is a list of 64 rationals $c_{11},c_{12},\dots,c_{88}$ (integers or strings such as `"3/7"`).
- `U`, `V`: $3\times3$ matrices with entries `["re","im"]`. Needed only for `--ambiguous`. They must be exactly unitary.

`--ambiguous` requires twelve observables and uses exact arithmetic. `--search` is numerical.
