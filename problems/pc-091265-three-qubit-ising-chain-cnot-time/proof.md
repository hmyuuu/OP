# Certified lower bounds for the fastest CNOT between the ends of a three-qubit Ising chain (OP-0052, issue #11316)

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 0. Result

The question is whether $J\,T_{\min}=\sqrt{3/2}\approx1.22474$ when all three qubits may be pulsed at any time.
**This note does not settle that question.** It proves the following.

| | Allowed intermediate pulses | Proven statement |
|---|---|---|
| **Theorem A** | qubits 1, 2 and 3 (the full problem) | $1.14\le J\,T_{\min}\le\sqrt{3/2}$ |
| **Theorem B** | qubit 2 and only one end qubit | $J\,T\ge 1.21$ |
| **Theorem C** | qubit 2 only | $J\,T\ge\sqrt{3/2}$, attained |

The earlier lower bound for the full problem was $1/2$. End-qubit pulses can therefore save at most
$1-1.14/\sqrt{3/2}<7\%$ of the time. Theorem C was already stated in the proposal; a full proof is given here.

The proofs of A and B are computer-assisted. The computer part is a finite list of integer determinant
signs. `verify_all.py` checks it exactly with the Python standard library.

## 1. Setting

$K=SU(2)^{\otimes3}$ is the group of local gates, and $H_c=\frac{\pi J}{2}(Z_1Z_2+Z_2Z_3)$.
Use the time unit $\tau=\pi Jt$. The coupling is then
$$H=\tfrac12(Z_1Z_2+Z_2Z_3).$$

**Interaction frame.** Write the evolution as $k(\tau)V(\tau)$, where $k(\tau)\in K$ collects all local controls and $V(0)=1$.
Then
$$V'=-iH_{abc}V,\qquad H_{abc}=\tfrac12\,(a\!\cdot\!\sigma_1+c\!\cdot\!\sigma_3)\;b\!\cdot\!\sigma_2 ,\tag{1}$$
where $a(\tau),b(\tau),c(\tau)$ are measurable unit vectors. Instantaneous pulses are jumps of $a,b,c$. They do not change $V$.
Conversely, every lower bound for (1) with arbitrary measurable $a,b,c$ is a bound for the original problem.

**What the gate requires.** Let $G$ be the CNOT with control 1 and target 3, and let $k(T)V(T)k_i=G$ up to a phase, where $k_i\in K$ is the initial local gate.
Then $GX_1G^\dagger=X_1X_3$ and $GZ_3G^\dagger=Z_1Z_3$. Set
$$O(\tau)=V(\tau)\,(k_iX_1k_i^\dagger)\,V(\tau)^\dagger .$$

* At $\tau=0$, $O$ is a unit one-body operator $u\cdot\sigma_1$ on qubit 1.
* At the end, $O=k(T)^\dagger X_1X_3k(T)=(u'\!\cdot\sigma_1)(v'\!\cdot\sigma_3)$.
* At all times $O^2=1$ and $O'=-i[H_{abc},O]$.

Theorems A and B bound the time of this single operator transfer. That time is a lower bound for the gate time.

**Weights.** Expand $O=\sum_{j=1}^{63}o_jP_j$ in the non-identity Pauli products. The coefficients $o_j$ are real, and $\sum_jo_j^2=1$ because $O^2=1$.
For each non-empty $s\subseteq\{1,2,3\}$ let $\Pi_s$ project onto the Pauli products with support exactly $s$, and let
$$w_s(O)=o^T\Pi_s\,o .$$
A local gate acts on each support block by an orthogonal matrix. So $w_s(kOk^\dagger)=w_s(O)$ for all $k\in K$.

## 2. The certificate lemma

Define two integer $63\times63$ matrices.

* $L$ is the matrix of the drift: $-i[H,P_j]=\sum_iL_{ij}P_i$.
* $Q$ is symmetric, and $o^TQ\,o$ is the coefficient of $Z_1Z_3$ in $O^2$. If $O^2=1$, then $o^TQ\,o=0$.

Let $c_s(\tau)$ be seven continuous, piecewise linear functions on $[0,\tau_*]$. Let $\lambda(\tau)$ be piecewise constant on the same segments. Define
$$M(\tau)=-\sum_sc_s'\,\Pi_s-\sum_sc_s\,(\Pi_sL+L^T\Pi_s)+\lambda\,Q .\tag{2}$$

> **Lemma 1.** Suppose $M(\tau)\succeq0$ on every segment and $c_{13}(\tau_*)>c_1(0)$. Then no choice of measurable $a,b,c$ takes a one-body operator $u\cdot\sigma_1$ to an operator $(u'\cdot\sigma_1)(v'\cdot\sigma_3)$ in a time $\tau\le\tau_*$. Hence $J\,T_{\min}\ge\tau_*/\pi$.

*Proof.* Let $\varphi(\tau,O)=\sum_sc_s(\tau)\,w_s(O)$. Take an admissible path $O(\tau)$, and fix a time at which (1) holds.

1. Choose $k\in K$ that rotates $a,b,c$ to $z$. Then $kH_{abc}k^\dagger=H$.
2. Put $\tilde O=kOk^\dagger$, with coefficient vector $\tilde o$. The weights are $K$-invariant. So the rate of $w_s$ at $O$ along $-i[H_{abc},O]$ equals its rate at $\tilde O$ along $-i[H,\tilde O]$, which is $\tilde o^T(\Pi_sL+L^T\Pi_s)\tilde o$.
3. Also $\tilde O^2=1$, so $\tilde o^TQ\tilde o=0$. Therefore
$$\frac{d\varphi}{d\tau}=-\tilde o^TM(\tau)\,\tilde o\le0 .$$

$O(\tau)$ is absolutely continuous, so $\varphi$ is non-increasing along every path.

*Transfer time exactly $\tau_*$.* At the start $w_1=1$, so $\varphi=c_1(0)$. At the end $w_{13}=1$, so $\varphi=c_{13}(\tau_*)$. This gives $c_{13}(\tau_*)\le c_1(0)$, a contradiction.

*Transfer time $\tau_1<\tau_*$.* Start the path at certificate time $\tau_0=\tau_*-\tau_1$. Then $c_{13}(\tau_*)\le c_1(\tau_0)$.
The diagonal entry of $M$ at $P_j=X_1$ is $-c_1'$, because $L_{jj}=0$ and $Q_{jj}=0$. So $M\succeq0$ gives $c_1'\le0$ and $c_1(\tau_0)\le c_1(0)$. This is again a contradiction. $\square$

All controls are covered, because step 1 works for every $a,b,c$. No sampling over controls is needed.

**Reduction to finitely many exact checks.** On one segment, $c_s'$ and $\lambda$ are constant and $c_s$ is linear. So $M$ is affine in $\tau$ there.
A matrix that is affine in $\tau$ and positive definite at both ends of a segment is positive definite on the whole segment.
$M$ also splits into blocks of size at most 4, given by the connected components of the non-zero patterns of $L$ and $Q$.
All data are integers divided by $10^{12}$. The verifier clears denominators and applies Sylvester's criterion to integer matrices.

## 3. Theorem A: arbitrary pulses on all three qubits

> **Theorem A.** For all measurable local controls on the three qubits, including instantaneous pulses, $J\,T_{\min}\ge1.14$.

*Proof.* `certificate_A.txt` lists $c_1,c_2,c_3,c_{12},c_{13},c_{23},c_{123}$ at 1501 nodes, and the length $h_j$ and multiplier $\lambda_j$ of each of the 1500 segments. The exact verifier confirms three facts.

1. $M(\tau)$ is positive definite at both ends of every segment.
2. $c_{13}(\tau_*)-c_1(0)=3.99\ldots\times10^{-5}>0$.
3. $\tau_*=\sum_jh_j$ satisfies $\tau_*\cdot\frac{113}{355}>1.14$. Since $\pi<355/113$, this gives $\tau_*/\pi>1.14$.

Lemma 1 gives the bound. $\square$

The upper bound $J\,T_{\min}\le\sqrt{3/2}$ is the known gate of the proposal, checked exactly in Section 5.

## 4. Theorem B: one end qubit receives no intermediate pulses

> **Theorem B.** Suppose one end qubit has only an initial and a final local gate. The other end qubit and qubit 2 may be pulsed arbitrarily. Then $J\,T\ge1.21$.

*Proof.* First let qubit 3 be the unpulsed one. Then $c$ is a constant unit vector in (1). Rotate qubit 3 once so that $c=z$.

1. $O(0)$ acts on qubit 1 only, and $H_{abz}$ commutes with $Z_3$. So $O(\tau)$ commutes with $Z_3$ for all $\tau$.
2. Hence only the 31 Pauli products with $1$ or $Z$ on qubit 3 occur in $O$. The drift matrix $L$ maps this set to itself.
3. In the proof of Lemma 1, $k$ only has to rotate $a$ and $b$ to $z$, so it acts on qubits 1 and 2. Then $\tilde O$ stays in the same 31-dimensional space.
4. So Lemma 1 needs $M(\tau)\succeq0$ only on that space.

`certificate_B.txt` has 1500 segments and $\lambda=0$. The exact verifier confirms positive definiteness on the 31-dimensional space, $c_{13}(\tau_*)-c_1(0)=2.35\ldots\times10^{-5}>0$, and $\tau_*\cdot\frac{113}{355}>1.21$.

If qubit 1 is the unpulsed one, use $O=V(k_iZ_3k_i^\dagger)V^\dagger$ instead. It starts as a one-body operator on qubit 3 and ends as a product on qubits 1 and 3, because $GZ_3G^\dagger=Z_1Z_3$. Exchanging the labels 1 and 3 leaves $H$ unchanged and reduces this case to the first one. $\square$

## 5. Theorem C: only qubit 2 is pulsed

> **Theorem C.** If only qubit 2 is pulsed between the initial and final local gates, the minimum time is exactly $\sqrt{3/2}/J$.

**The gate that attains it.** Use $\frac{\pi J}{2}\left(Z_1Z_2+Z_2Z_3-Z_2+\sqrt{5/3}\,X_2\right)$ for $T=\sqrt{3/2}/J$. Let $s=z_1+z_3$ be the eigenvalue of $Z_1+Z_3$. In that sector the Hamiltonian is $\frac{\pi J}{2}\left((s-1)Z+\sqrt{5/3}X\right)$. The rotation angle $\theta_s$ in $e^{-i\theta_s\,n\cdot\sigma}$ satisfies
$$(\theta_s/\pi)^2=\tfrac38\left((s-1)^2+\tfrac53\right)=1,\,1,\,4\qquad(s=2,0,-2).$$
So the sectors get the factors $-1,-1,+1$. The gate is $\mathrm{diag}(-1,-1,-1,1)=-CZ_{13}$, with the identity on qubit 2.

**Lower bound.** Now set $J=1$ and use the time $t$. Here $a$ and $c$ are constant; rotate both to $z$. Then $V$ is the identity in the sectors $z_1\ne z_3$. In the sectors $s=\pm2$ it is $A$ and $B$, where
$$\dot A=-i\pi\,b\!\cdot\!\sigma\,A,\qquad \dot B=+i\pi\,b\!\cdot\!\sigma\,B,\qquad A(0)=B(0)=1,\qquad |b|=1. \tag{3}$$

*Step 1: end condition.* The conjugation by $V(T)$ sends a two-dimensional plane of operators $u\cdot\sigma_1$ to products on qubits 1 and 3. That plane is the image of the span of $X_1,Y_1$ under $k_i$. It contains a unit vector $u\perp z$. A constant $z$-rotation of qubit 1 commutes with $V$, so take $u=x$. In the $z_3=0$ and $z_3=1$ blocks, the $|0\rangle\langle1|$ part of $VX_1V^\dagger$ is $A$ and $B^\dagger$.
This operator is a product on qubits 1 and 3 with traceless factors only if $A$ and $B^\dagger$ are scalars and $A=-B^\dagger$. Scalars in $SU(2)$ are $\pm1$. So
$$A(T)=\varepsilon,\qquad B(T)=-\varepsilon,\qquad\varepsilon=\pm1. \tag{4}$$

*Step 2: extremals.* Allow $|b|\le1$. This can only lower the minimum time. The velocity set is now compact and convex, and (4) is reachable, so a minimizer exists by Filippov's theorem. Apply Pontryagin's principle with right-translated costates $\mu+\nu$ for $A$ and $\mu-\nu$ for $B$. They satisfy
$$\dot\mu=2\pi\,b\times\nu,\qquad\dot\nu=2\pi\,b\times\mu,$$
and $b$ maximizes $b\cdot\nu$.

* *Case $\nu\ne0$ at some time.* While $\nu\ne0$, $b=\nu/|\nu|$, so $\mu$ and $|\nu|$ are constant. By continuity $\nu$ never vanishes. Then $\dot b=2\pi\,b\times\mu$. With $\omega=\pi\mu$, $W=-i\,\omega\cdot\sigma$ and $S=-i\pi\,b(0)\cdot\sigma$, the solution of (3) is
$$A(t)=e^{-tW}e^{t(W+S)},\qquad B(t)=e^{-tW}e^{t(W-S)} .$$
* *Case $\nu\equiv0$.* Then $\mu\neq0$ is constant and $b\times\mu=0$. So $b$ stays on one axis and $B=A^{-1}$. If $A(T)=\pm1$, then $B(T)=A(T)$. This contradicts (4).

*Step 3: integers.* By (4), $e^{T(W+S)}=\varepsilon e^{TW}$ and $e^{T(W-S)}=-\varepsilon e^{TW}$.
If $e^{TW}\ne\pm1$, then $e^{T(W+S)}$ is a non-scalar element that commutes with $e^{TW}$, so $W+S$ is parallel to $W$. Then $S$ commutes with $W$, and $B(T)=A(T)^{-1}$. This is excluded as above.
So all three exponentials are $\pm1$. There are integers $k,m,n\ge0$ with
$$|\omega|T=k\pi,\qquad|\omega+\pi b|T=m\pi,\qquad|\omega-\pi b|T=n\pi,\qquad m+n\ \text{odd}.$$
The parallelogram law gives
$$T^2=\frac{m^2+n^2}{2}-k^2 .$$
The triangle inequality gives $|m-n|\le2k\le m+n$. Since $m+n$ is odd, $|m-n|\ge1$ and $2k\le m+n-1$. The first fact gives $k\ge1$, and so $m+n\ge3$. Hence
$$T^2\ge\frac{m^2+n^2}{2}-\frac{(m+n-1)^2}{4}=\frac{(m-n)^2+2(m+n)-1}{4}\ge\frac{1+6-1}{4}=\frac32 .\qquad\square$$

## 6. What is not proven

* The value of $J\,T_{\min}$ for the full problem is still open inside $[1.14,\sqrt{3/2}]$. No faster gate was found, and none is claimed.
* Floating-point pulse searches (24 segments, all three qubits pulsed, 12 random starts per time) reached zero error at $J\,T=1.23$. They did not at $1.20$ (best gate error $1.5\times10^{-3}$). For the single transfer $X_1\to X_1X_3$ alone, the error also vanished at $1.23$ but not at $1.22$ (best error $2.8\times10^{-4}$). This supports the conjecture $\sqrt{3/2}$ but proves nothing.
* Numerics suggest that certificates of this type cannot reach $\sqrt{3/2}$. For Theorem A the search still succeeded at $1.145$ (3000 segments) and failed at $1.15$ (2500 segments). For Theorem B it succeeded at $1.213$ (3000 segments) and failed at $1.215$ (2500 segments); a finer grid may gain a little more. These trials are floating-point only, and are not claimed as bounds. In another floating-point test, adding the other evolving operators of qubits 1 and 3 at quadratic order did not raise the threshold visibly. Closing the gap probably needs functions that are not quadratic in $O$.

## 7. How to check

Run `python3 verify_all.py`. It needs only the Python standard library and the two certificate files. It exits with 0 if all checks pass.

* Sections 1–4 are exact integer or rational arithmetic. They cover the matrices $L$ and $Q$, both certificates, the gate of Section 5 and the integer bound of Step 3 on a finite range. The proof of Step 3 above covers all integers.
* Section 5 has eight negative controls. Examples are certificates stretched past $\sqrt{3/2}$, a missing multiplier, and certificate B used for all controls. Each false claim is rejected.
* Section 6 is a floating-point sanity test. It follows $\varphi$ along random pulse sequences with independently built $8\times8$ matrices. No theorem uses it.

The certificates were found by floating-point semidefinite programming (Clarabel) and then rounded. The search is not part of the proof.
