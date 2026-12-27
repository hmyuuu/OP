# A nearly $2n$-qubit lower bound for one simultaneous exchange

## Result and scope

This is a partial result for [Physics Commons PC-2107](https://openrsi.foundation/openrsi-physics/commons/p/PC-002107/) and [PC-869](https://openrsi.foundation/openrsi-physics/commons/p/PC-000869/). The exponential existence question remains open.

Use the full diamond norm, base-two logarithms and finite-dimensional systems. For a difference of channels the norm bounds the output trace norm of their difference on every input with any untouched reference. The cost is the log of the smaller local dimension of the input-independent resource. Both messages can be arbitrarily large quantum systems. The following examples have **exactly $n$ input and $n$ output qubits on each side**.

Write $d=2^n-1$, $n\ge2$. Each input has an orthogonal vacancy $|\ast\rangle$ and a data space of dimension $d$ with basis indexed by $\mathbb Z_d$. Define the permutation $U$ by

```math
 |i,j\rangle\mapsto |i,j\rangle,\qquad
 |i,\ast\rangle\leftrightarrow |\ast,i\rangle,\qquad
 |\ast,\ast\rangle\mapsto |\ast,\ast\rangle
 \quad (i,j\in\mathbb Z_d).
```

Write $\mathcal U$ for its unitary channel. Let $\mathcal D$ first measure vacancy versus data locally, preserving coherence within each data space, then apply $U$ and discard the measurement record.

**Theorem.** For either $`\mathcal T\in\{\mathcal U,\mathcal D\}`$, every protocol of diamond error $`\varepsilon<1/6`$ has smaller resource dimension $r$ satisfying

```math
 \quad r\ \ge\ d^2(1-6\varepsilon)^4 .\quad                 \tag{1}
```

In fact the resource's Schmidt number obeys the same bound. Moreover

```math
 E_0(\mathcal D)=2\log d,\qquad E_0(\mathcal U)\le 3(n+1).
```

Thus at fixed small error the lower bound is $2n+2\log(1-2^{-n})+4\log(1-6\varepsilon)$. The loss due to error is independent of $n$. For example, at $\varepsilon=1/100$ and $n\ge3$, the smaller dimension exceeds $2^{2n-1}$, so whole-qubit resource registers need at least $2n$ qubits each. The bound is sharp at zero error for $\mathcal D$, and determines its leading coefficient at fixed small error. No superlinear lower bound follows.

The idea is to send data to opposite destinations by changing only the other input. Two experiments then hide different references from two different intermediate registers. A third experiment must return **both** references' entangled partners correctly, one to each side. The main estimate combines the two recovery tests multiplicatively even when they have correlated errors. It uses Schmidt rank across the division by **origin** and Bell tests across the division by **destination**.

## 1. Three experiments

The Schmidt number of a mixed state is the least $r'$ for which it is a mixture of pure states of Schmidt rank at most $r'$. Always $r'\le r$. We first analyze pure components and then use linearity of test probabilities. Local channels may be implemented isometrically with unused outputs kept locally. Indeed, stacking the Kraus operators with orthogonal labels gives such an isometry. All environments can be retained through the final tests.

Let $\Phi$ denote the normalized maximally entangled vector on two data spaces. Test these inputs with untouched references $A,B$.

1. Give both parties data, each half of a separate $\Phi$. Require a Bell projection to pass for $A$ with Alice's output and for $B$ with Bob's output, jointly.
2. Give Alice her half with $A$ and Bob a vacancy. Require the Bell test for $A$ at Bob.
3. Give Alice a vacancy and Bob his half with $B$. Require the Bell test for $B$ at Alice.

Each passes ideally. Write $\delta=\varepsilon/2$. For the original resource each failure is at most $\delta$, since the difference of the two output states is traceless and its positive part has trace at most $\varepsilon/2$. We first work with a pure resource, allowing different failure probabilities $`\delta_0,\delta_X,\delta_Z`$ in order. We will only need their weighted sum.

In experiment 1 denote the pure state just after the first isometries by $\psi$, on

```math
 X=Aa,\qquad Y=y,\qquad W=w,\qquad Z=Bb.
```

Here $a,y$ are Alice's retained and sent registers, and $w,b$ are Bob's sent and retained registers. Thus $\psi$ has Schmidt rank at most $r$ across $XY:WZ$, since the reference pairs are local at the start. The decoders act on $aw$ and $yb$, respectively. We can pad each decoder input with a fixed pure ancilla and extend its isometry to a unitary onto output times junk. For instance, enlarge the junk factor until the target dimension is a multiple of the original decoder input dimension and complete orthonormal bases. Include the padding in $a,b$ in every experiment.

Pull back the two Bell projections through those unitaries, obtaining projections $P$ on $XW$ and $Q$ on $YZ$. When $`\delta_0<1`$, set

```math
 \chi=(P\otimes Q)\psi/\sqrt{1-\delta_0},\qquad
 \rho_H=\mathrm{Tr}_{\widehat H}|\chi\rangle\langle\chi|
 \quad(H=X,Y,W,Z).
```

Here $\widehat H$ means all systems except $H$. Because a Bell projector has partial trace $I_d/d$, for arbitrary positive $`M_a,N_w,M_b,N_y`$,

```math
 \mathrm{Tr} P[(I_A/d\otimes M_a)\otimes N_w]
 \le \mathrm{Tr}M_a\,\mathrm{Tr}N_w/d^2,\qquad
 \mathrm{Tr} Q[N_y\otimes(I_B/d\otimes M_b)]
 \le \mathrm{Tr}N_y\,\mathrm{Tr}M_b/d^2.                    \tag{2}
```

The inequality accommodates the vacancy in the output, since tracing the reference gives the data projection divided by $d$.

In experiment 2 the pre-decoding marginal on $X$ is identical to that in experiment 1. Bob's changed input and isometry cannot affect it. Project onto success of the second experiment and normalize. The marginal on $X$ of this new vector is
$`\sigma_X=I_A/d\otimes M_a`$ for a density operator $M_a$. Indeed the successful Bell pair is pure, and Bob's decoder does not act on $a$. Alice's decoder can be omitted here. Experiment 3 likewise gives $`\sigma_Z=I_B/d\otimes M_b`$.

Define $`f_H=\mathrm{Tr}\sqrt{\sqrt{\rho_H}\sigma_H\sqrt{\rho_H}}`$ for $H=X,Z$. For failures below one,

```math
 a_H^2:=2(1-f_H)\ \le\ 2(\delta_0+\delta_H).                         \tag{3}
```

To see this, identify the two initial purifications of the common marginal on $H$ by an isometry on the complement, padding if necessary. This follows by using the same eigenbasis on $H$ in the Schmidt decompositions. The normalized success vectors now have inner products $`\sqrt{1-\delta_0},\sqrt{1-\delta_H}`$ with the same initial vector. Their overlap has real part at least
$`\sqrt{(1-\delta_0)(1-\delta_H)}-\sqrt{\delta_0\delta_H}`$.
Any purification overlap in absolute value is at most $f_H$, by factoring its two coefficient matrices as square roots of marginals times contractions and using trace-norm duality.
For $`u=\delta_0,v=\delta_H`$ with $u+v\le1$, subtracting $(1-u-v+\sqrt{uv})^2$ from $(1-u)(1-v)$ gives $(1-u-v)(\sqrt u-\sqrt v)^2\ge0$. This proves (3), which also follows from $f_H\ge0$ if $`u+v>1`$.

## 2. A four-register estimate

This is the step that makes the loss additive in the logarithmic cost. All vectors and operators in this section are finite dimensional. Suppose $\chi$ is a unit vector in the range of $P\otimes Q$ for projections on $XW,YZ$ and write $\rho_H$ for its marginals. Let $`C_X,C_Z`$ be any positive operators, with identities implicit elsewhere. Put

```math
 \nu=C_X C_Z\chi,\quad
 D_X=C_X\rho_X C_X,\quad D_Z=C_Z\rho_Z C_Z,\quad
 D_W=\mathrm{Tr}_X(C_X\rho_{XW}C_X),\quad
 D_Y=\mathrm{Tr}_Z(C_Z\rho_{YZ}C_Z).
```

In particular the $D$'s are formed with **one filter per block**. Define

```math
 p=\mathrm{Tr} P[(C_X \sqrt{D_X} C_X)^2\otimes D_W],\qquad
 q=\mathrm{Tr} Q[D_Y\otimes(C_Z \sqrt{D_Z} C_Z)^2].
```

For every unit vector $\psi$ of Schmidt rank at most $r$ across $XY:WZ$,

```math
             |\langle\psi,\nu\rangle|^4\le r\sqrt{pq}.                \tag{4}
```

**Proof.** We use the elementary three-lines inequality on a vertical strip. A bounded analytic scalar function continuous on the closed strip, bounded by $`M_0,M_1>0`$ on its edges, has midpoint modulus at most $`\sqrt{M_0M_1}`$. Indeed, rescale to $0\le\Re z\le1$, divide by $`M_0^{1-z}M_1^z`$, multiply by $\exp(\eta z(z-1))$ for $`\eta>0`$, and apply the maximum modulus principle on taller and taller rectangles. Then send $\eta$ to zero. Zero bounds follow by limits. For operator norm bounds apply this to each scalar matrix element between fixed unit vectors.

Take a Schmidt expansion across the other cut

```math
 \chi=\sum_k \sqrt{\lambda_k}\,\alpha_k^{XW}\otimes\beta_k^{YZ},
 \qquad \lambda_k>0 .
```

Each list is orthonormal in the corresponding projection range. Identify $`\alpha'_k=C_X\alpha_k,\ \beta'_k=C_Z\beta_k`$ with coefficient matrices $`A_k:W\to X,\ B_k:Z\to Y`$ in fixed bases. Under this identification $XY:WZ$ flattening gives $`A_k\otimes B_k`$. The definitions give

```math
 \sum_k\lambda_k A_k A_k^\dagger=D_X,\qquad
 \sum_k\lambda_k A_k^\dagger A_k=D_W^{\mathsf T},\qquad
 \sum_k\lambda_k B_k B_k^\dagger=D_Y,\qquad
 \sum_k\lambda_k B_k^\dagger B_k=D_Z^{\mathsf T}.
```

Here the transpose appears because a matrix $D$ acting on the second register of a vector multiplies its coefficient matrix on the right by $D^{\mathsf T}$. All powers below act on the support and are zero on the kernel, including at exponent zero. The primed vectors already lie on the respective supports by these identities.

On $-1\le\Re z\le1$ form the vector

```math
 F(z)=
 (D_X^{z/4}\otimes D_W^{z/4}\otimes D_Y^{z/4}\otimes D_Z^{z/4})
 \sum_k\lambda_k^{(1-z)/2}\,\alpha'_k\otimes\beta'_k
```

in $X,W,Y,Z$ order. These are bounded analytic finite sums on the strip and $F(0)=\nu$. Purely imaginary parts of the exterior powers are local unitaries on the supports and can be omitted when bounding norms.

*Positive edge.* At $z=1+it$, the coefficients inside the sum have modulus one. The two Gram matrices of the lists
$`(D_X^{1/4}\otimes D_W^{1/4})\alpha'_k`$ and
$`(D_Y^{1/4}\otimes D_Z^{1/4})\beta'_k`$
have squared Hilbert–Schmidt norms at most $p,q$, respectively. For example the first is the compression, to the orthonormal $\alpha_k$, of

```math
 T=(C_X\sqrt{D_X}C_X)\otimes\sqrt{D_W}.
```

The squared Hilbert–Schmidt norm of the compression is at most $\mathrm{Tr} PT^2=p$, by summing squared matrix entries in an adapted basis. Expanding the squared vector norm and using Cauchy–Schwarz on the entries of the two Gram matrices gives
$`\|F(1+it)\|_2^2\le\sqrt{pq}`$.

*Negative edge.* Under $XY:WZ$ flattening we claim $`\|F(-1+it)\|_{\rm op}\le1`$. Put $`c_k=\lambda_k^{1-it/2}`$. Interpolate once more, on $0\le\Re u\le1$, the matrices

```math
 \sum_k c_k
 \left[D_X^{-(1-u)/2} A_k (D_W^{\mathsf T})^{-u/2}\right]
 \otimes
 \left[D_Y^{-u/2} B_k (D_Z^{\mathsf T})^{-(1-u)/2}\right].
```

At $\Re u=0$, after stripping exterior imaginary powers, use

```math
 \left\|\sum_k L_k\otimes R_k\right\|_{\rm op}
 \le\left\|\sum_k L_k L_k^\dagger\right\|_{\rm op}^{1/2}
     \left\|\sum_k R_k^\dagger R_k\right\|_{\rm op}^{1/2}.
```

This follows by composing the column of $I\otimes R_k$ with the row of $L_k\otimes I$. Assign $\sqrt{\lambda_k}$ to each factor and the phase to either. The identities for $`D_X,D_Z`$ bound both factors by one. At $\Re u=1$ reverse row and column, using $`D_W,D_Y`$. The midpoint proves the claim.

Finally the flattening of $\psi$ has trace norm at most $\sqrt r$ by Cauchy–Schwarz on its singular values. Thus $\langle\psi,F(z)\rangle$ is bounded by $\sqrt r$ on the negative edge and $(pq)^{1/4}$ on the positive edge. Interpolation gives (4).

We may **increase** $`D_X,D_Z`$ in positive semidefinite order in (4), using the increased matrices throughout the interpolation and in $p,q$. Indeed the corresponding row or column sums after normalization are then bounded above by identity, which suffices. This observation will avoid inverse powers of singular densities. $\square$

**How (4) works for perfect tests.** In this case $\chi=\psi$, and (3) or direct inspection gives $`\rho_X=\sigma_X,\rho_Z=\sigma_Z`$. Choose identity filters. Then (2) gives $p,q\le d^{-2}$, so $1\le r/d^2$. For approximate tests an additive error in either $p$ or $q$ could overwhelm $d^{-2}$. The next step moves the error to the left side of (4), where the ideal value is one.

## 3. Choosing the filters

The square in $p$ surrounds a product of three matrices. We need to control this product without commuting the factors.

For positive definite matrices $R,S$ of equal trace $m$, there exists a positive definite $G$ satisfying

```math
 G R G=\sqrt S\,G^{-1}\sqrt S.                                      \tag{5}
```

In fact start at $G_0=I$ and iterate

```math
 G_{j+1}=R^{-1/2}\left(R^{1/2}\sqrt S\,G_j^{-1}\sqrt S R^{1/2}\right)^{1/2} R^{-1/2}.
```

If $e^{-b}H\le K\le e^b H$, their images satisfy the same inequalities with $b/2$. Inversion reverses order by conjugation and diagonalization, and square root preserves order by the scalar identity
$`\sqrt x=\pi^{-1}\int_0^\infty t^{-1/2}x/(t+x)\,dt`$
applied spectrally. The identity follows by $t=xu^2$, and the operator integrand is monotone since $x/(t+x)=1-t/(t+x)$. The consecutive comparison exponents are summable, starting with any finite bound for the first pair. Hence all iterates stay between fixed positive multiples of identity and are Cauchy in operator norm. The limit satisfies (5).

With $C=\sqrt G$, (5) gives

```math
             C\sqrt{C R C}\, C=\sqrt S.                              \tag{6}
```

Indeed both sides are positive solutions $T$ of $TG^{-1}T=GRG$, unique by conjugating with $G^{-1/2}$ and taking the positive square root.

For $M_j=\mathrm{Tr}(R G^j)/m$, write $H=\sqrt S$. Tracing (5) directly and after multiplying by $G^{-1}$ gives

```math
 mM_2=\mathrm{Tr}(H^2 G^{-1}),\qquad
 mM_1=\mathrm{Tr}(H G^{-1} H G^{-1}).
```

Cauchy–Schwarz on $H$ and $H^{1/2}G^{-1}H^{1/2}$ yields $`M_2^2\le M_1`$. Ordinary moments of $G$ in $R/m$ give $`M_1^2\le M_2`$, so both are at most one. Write $`f=\|\sqrt R\sqrt S\|_1/m`$. Inserting $G^{1/2}G^{-1/2}$ in this product and applying Hilbert–Schmidt Cauchy–Schwarz with the polar unitary gives

```math
 f\le\sqrt{M_1M_2}\le(M_1+M_2)/2,\qquad
 M_2\le\sqrt{M_1}\le(1+M_1)/2.
```

Consequently

```math
 1-M_1\le\tfrac43(1-f),\qquad
 M_2-2M_1+1\le 2(1-f).                                               \tag{7}
```

For the second inequality use $`2M_2\le1+M_1`$.

For $H=X,Z$ use $`R=\rho_H+\eta I,\ S=\sigma_H+\eta I`$, where $`\eta>0`$, and the corresponding $`G_H,C_H`$. Set $`D_H=C_H R C_H`$ as allowed after (4). Equations (6) and (2) give

```math
 p\le d^{-2}\mathrm{Tr}D_W+\eta\dim(X)\mathrm{Tr}D_W,
 \qquad
 q\le d^{-2}\mathrm{Tr}D_Y+\eta\dim(Z)\mathrm{Tr}D_Y .
```

Here $`\mathrm{Tr}D_W=\mathrm{Tr}(\rho_X G_X)\le m_X`$, where $m_X=1+\eta\dim X$, and analogously for $D_Y$. In particular $\limsup_{\eta\downarrow0}\sqrt{pq}\le d^{-2}$ for each fixed protocol, regardless of its finite message sizes.

Use $\mathbb E$ for joint spectral expectation in $\chi$ of $`g=G_X,h=G_Z`$, which act on different systems. With $`s=a_X^2+a_Z^2`$, (7) yields

```math
 \mathbb E[(g-1)^2+(h-1)^2]\le s+o(1),\qquad
 \mathbb E[(g+h)/2]\ge1-s/3-o(1).
```

Indeed for the squared deviations the true density is bounded by $R$. For the means the omitted term $\eta\mathrm{Tr}G_H$ tends to zero by Cauchy–Schwarz, since $`\eta\mathrm{Tr}G_H^2\le m_H`$. Fidelity converges by continuity of finite matrix square roots.

For nonnegative scalars $g,h$ we use

```math
 \sqrt{gh}\ge(g+h)/2-\tfrac58[(g-1)^2+(h-1)^2],\qquad
 (\sqrt{gh}-1)^2\le(g-1)^2+(h-1)^2.
```

For the first put $b=(g+h)/2,\ t=(g-h)/2$. For $`b>0`$ the deficit is at most $t^2/b$. This is at most $`\tfrac54[(b-1)^2+t^2]`$, since for $`b<4/5`$ the worst case is $t^2=b^2$ and $`10b^2-14b+5>0`$. For $b\ge4/5$ it is immediate, as is $b=0$. The second inequality uses that the geometric mean is between the two numbers.

Consequently $\mathrm{Re}\langle\chi,\nu\rangle\ge1-s-o(1)$ and $`\|\nu-\chi\|^2\le s+o(1)`$. Decomposing $\psi=\sqrt{1-\delta_0}\chi+\xi$ with $\xi\perp\chi$, $`\|\xi\|=\sqrt{\delta_0}`$, gives

```math
\begin{aligned}
 \liminf_{\eta\downarrow0}\mathrm{Re}\langle\psi,\nu\rangle
 &\ge 1-\delta_0-s-\sqrt{\delta_0 s}\\
 &\ge 1-3\delta_0-\tfrac98 s\\
 &\ge 1-\tfrac{15}{2}\delta_0-\tfrac94(\delta_X+\delta_Z).
\end{aligned}                                                       \tag{8}
```

Here $`\sqrt{\delta_0s}\le2\delta_0+s/8`$ and (3) gives $`s\le4\delta_0+2(\delta_X+\delta_Z)`$.

For a mixed resource of Schmidt number $r'$, choose a decomposition into pure states of Schmidt rank at most $r'$. By linearity of the three failure probabilities, some component has the weighted failure in (8) at most $12\delta$. For this component all failures are less than one because $`12\delta<1`$ and each weight exceeds one. Apply (4) and (8) to it to get

```math
 (1-12\delta)^4\le r'/d^2.
```

Since $r'\le r$, this proves (1) for every protocol and hence the logarithmic bound for the infimum.

### Consequences for the resource spectrum

At zero error the reduced state of each pure resource component has purity at most $1/d^2$.

With perfect tests use $`C_X=C_Z=I`$ and $\chi=\psi$. Let $`s_i>0`$ be the nonzero singular values of the $XY:WZ$ flattening of $\psi$, with left and right vectors $`u_i,v_i`$. Write $`w_i=s_i^4/\sum_j s_j^4`$. Apply three-lines to
$`\sum_i w_i^{(3-z)/4} u_i^\dagger F(z)v_i`$, using the same flattening. Its edge bounds are 1 and $1/d$ by the operator and Hilbert–Schmidt estimates, respectively. At zero this gives $(\sum s_i^4)^{1/4}\le1/\sqrt d$. The local initial isometries preserve the resource Schmidt coefficients. Every component of positive weight in any finite pure-state decomposition passes all three tests perfectly, so its entanglement entropy is at least $2\log d$ by Jensen applied to $-\log$ with weights $s_i^2$. This also bounds entanglement of formation at zero error.

There is a robust version for nonuniform resource spectra. For a pure component let $P_k$ be the sum of the $k$ largest squared Schmidt coefficients, padding with zeros. Put $`L=\tfrac{15}2\delta_0+\tfrac94(\delta_X+\delta_Z)`$. Then

```math
 \sqrt{P_k}\le (k/d^2)^{1/4}+\sqrt{2L},\qquad k\ge1.                 \tag{9}
```

It suffices to consider $`L<1/2`$. By the bound $M_2\le1$ preceding (7) and Cauchy–Schwarz, $`\|\nu\|^2=\mathbb E[gh]\le 1+o(1)`$. Thus (8) gives $`\limsup\|\psi-\nu\|^2\le 2L`$. Use as the test vector in (4) the normalized truncation of $\psi$ to its first $k$ Schmidt terms, whose overlap with $\psi$ is $\sqrt{P_k}$. Taking the limit bound proves (9).

In particular if $E_F$ denotes the infimum of average pure entanglement entropy over decompositions of the resource, then

```math
 E_F\ \ge\ (1-12\varepsilon)\,2\log d-
             \frac{2+8\sqrt{12\varepsilon}}{\ln 2}.                  \tag{10}
```

Indeed sample the index $I$ with probabilities $p_i$ given by the squared Schmidt coefficients in decreasing order. At most $\lfloor2^t\rfloor$ entries can be at least $2^{-t}$. Integrating $`\Pr[-\log p_I>t]`$ from zero to $T=2\log d$ lower-bounds the entropy. By (9) the integrand is at least
$`1-2L-2^{(t-T)/2}-2\sqrt{2L}\,2^{(t-T)/4}`$.
The last two terms cost at most $(2+8\sqrt{2L})/\ln 2$ after integration. Average over any decomposition using $\mathbb E L\le6\varepsilon$ and concavity of the square root. This proves (10). The direct dimension bound (1) has a smaller asymptotic error penalty.

## 4. Matching protocol for the measured channel

Measure the two local occupancy flags and include them in the one simultaneous exchange. Each possible sender of data uses a separate maximally entangled pair of dimension $d$ shared with the other party. The following description is for Alice's data $i$. Bob does the same with the other pair.

If occupied, Alice maps her data and her half $k$ of the pair to

```math
        (u,v)=(i+k,\,2i+k)\pmod d .
```

This is a basis permutation, since the pair determines $i=v-u$ and $k=2u-v$. She keeps $u$ and sends $v$. Bob sends his half $k$ to Alice if **Bob** is occupied, and retains it otherwise. This uses only his own flag. If Alice is vacant her pair is unused and her receiver discards any associated registers once the flags are known.

When both are occupied Alice has $(u,k)$. She decodes to $`(u-k,\,2u-k)=(i,v)`$. When only Alice is occupied Bob has $(v,k)$. He decodes to $`((v-k)/2,\,(v+k)/2)=(i,u)`$, valid because $d$ is odd. Both maps are reversible. In either case the second decoded register and the unused share on the other side are a uniform entangled pair independent of $i$, since for fixed $i$ the unused label runs bijectively over $\mathbb Z_d$. This proves recovery on superpositions with any reference. Applying the two directions in parallel and filling empty outputs with $\ast$ realizes $\mathcal D$. The resource has smaller dimension $d^2$. This is a two-out-of-three quantum sharing construction in the spirit of [Cleve, Gottesman and Lo](https://doi.org/10.1103/PhysRevLett.83.648).

## 5. Linear upper bound for the coherent permutation

Locally embed each input in $m=n+1$ qubits using a vacancy bit and an $n$-qubit payload, with all-zero payload on vacancy. Swap the two payloads controlled by the parity of the flags, and swap the flags. The resulting full unitary $V$ preserves the code and realizes $U$ there.

For every Pauli $P_0$, $VP_0V^\dagger$ is a Clifford, meaning it conjugates Paulis to Paulis up to phases. Indeed, a CNOT computes flag parity into one flag and is undone afterwards. For payloads $a,b$ the controlled swap with bit $c$ is three operations

```math
 b\gets b\oplus a,\qquad a\gets a\oplus c b,\qquad b\gets b\oplus a.
```

Conjugate the middle operation by Hadamards on $a$ to get the diagonal phase $`(-1)^{\sum_\ell c b_\ell a_\ell}`$. Conjugating any Pauli by this phase adds a sign whose exponent is a finite difference of a cubic Boolean polynomial, hence has degree at most two. Quadratic signs are products of $Z$, controlled- $Z$ and a global sign, all Clifford. The surrounding basis changes, CNOTs and swaps are Clifford, as is seen on the single-qubit $X,Z$ generators.

For completeness apply [May, *Quantum tasks in holography*, protocol 7](https://doi.org/10.14288/1.0401122). Alice teleports her $m$ encoded qubits to Bob without transmitting the Pauli key $P_0$, extended by identity on his input. Bob applies $V$ and teleports all $2m$ qubits back, holding key $P_1$. The teleportation identity used here follows by contracting the input and half a normalized Bell pair with the bra of $(I\otimes X^j Z^k)\Phi_2$, giving $X^j Z^k|\psi_{\rm in}\rangle/2$ on the last qubit, and tensoring. Alice applies $K^\dagger$ for $K=VP_0V^\dagger$. Thus the state is $`K^\dagger P_1 K V|\psi_{\rm in}\rangle`$ up to normalization in each branch. The remaining error is a tensor product Pauli. In the single exchange Alice sends Bob's encoded output and her key, and Bob sends his key. Both correct locally and undo the embeddings. All pre-exchange steps on opposite sides commute as local operations on preallocated pairs. The count is $3m$ Bell pairs.

## 6. Comparison and limitations

* [Beigi and König, 2011](https://doi.org/10.1088/1367-2630/13/9/093036) gave a general exponential construction and a linear measurement lower bound with classical communication. [May, chapters 2, 5 and 15](https://arxiv.org/abs/2605.02840) gives the single-direction routing entropy argument, a port-teleportation construction, and the motivating open problem. A single transfer of $d$-dimensional data controlled by the remote input gives the familiar $\log d$ benchmark. Applying that argument separately twice would take a maximum. Equation (4) allows the two requirements to be combined even with a common resource and joint encoders. At fixed small error (1) gives nearly twice that benchmark for explicit unitaries.
* [Hasegawa and May, Theorem 11](https://arxiv.org/abs/2611.23378) use a scrambling quantity $J$ with lower bound $J/2$. In their Choi expression each of two mutual informations involving the $n$-qubit reference is at most $2n$, and $2n$ is subtracted, so this particular bound is at most $n$. For the permutation in this note the identity channel already has normalized Choi overlap amplitude $1-2d/(d+1)^2$ with $U$, by counting fixed points. Its error on a singleton input is maximal. This illustrates the importance of using several chosen reference tests for diamond error.
* The accepted [PC-869 community result, submission 4060](https://openrsi.foundation/openrsi-physics/commons/p/PC-000869/) includes robust bounds from scrambling, paired CNOT protocols and improved port-based estimates. The construction of [Ishizaka and Hiroshima](https://doi.org/10.1103/PhysRevLett.101.240501) and developments on [port-based asymptotics](https://arxiv.org/abs/1809.10751) and [unitary estimation](https://arxiv.org/abs/2408.11902) concern a powerful upper-bound method. The $2n$-qubit port dimension is $2^{2n}$, so even a port count quadratic in that dimension at fixed small error is exponential in $n$. Port counts alone do not lower-bound arbitrary protocols.
* [Bogner](https://arxiv.org/abs/2611.30947) gives a linear shared-state protocol for routing one qubit using long messages. [Moreno-Cuadrado, Perez-Garcia and Palazuelos](https://arxiv.org/abs/2609.35592) obtain exponential auxiliary-dimension bounds for strategies with low-degree first-round dependence on a public sign table, counting communication registers. Here there is no such dependence assumption or communication charge. The examples are different, and the growth established here is linear. [Folkertsma et al.](https://arxiv.org/abs/2609.40228) rule out exact finite-resource protocols for almost every unitary. That obstruction alone gives no rate for fixed positive error.
* The result improves the coefficient available from these general benchmarks and gives a matched family for the measured case. It does not prove exponential growth even for a restricted strategy class, nor a uniform subexponential protocol. Both examples admit linear protocols. The conclusion for PC-2107 is a lower bound on the worst case with unrestricted messages. Its scaling remains below the proposed exponential target.

## 7. Verification scope

The standalone Python 3 verifier uses integer and rational arithmetic to check finite examples of the three tests, both protocol constructions, equality cases of (4), noncommuting filter identities and scalar estimates. Two intentionally incorrect calculations must fail. The captured output reports these as expected failures. These checks exercise the algebra. The proof supplies the interpolation, limits and quantification over arbitrary protocols.
