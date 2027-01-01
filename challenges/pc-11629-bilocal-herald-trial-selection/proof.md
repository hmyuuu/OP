# PC-11629 · What counts as a trial in a bilocal Bell test?

**Claim.** A setting-independent success flag at the middle station can select a classical sample with exactly the ideal quantum distribution for the four-outcome bilocality test. The flag can even be independent of each source separately. The distinction matters whenever the proposed event-ready procedure defines a trial by that flag.

[PC-11629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/) asks for an experiment. The counterexample below concerns the definition of an eligible trial in item (3) and the suggested first step. It leaves that experimental goal open. If independence is already required *within the tested ensemble* for every allowed classical explanation, the example is excluded. The requested edit makes that requirement operational.

## 1. The test and the hypothesis it needs

Use bits throughout, with $\oplus$ for addition modulo two. Alice and Charlie choose $x,z$ independently of each other and of all hidden data. They report $a,c$. Bob has a fixed measurement with one four-valued output $(b_0,b_1)$. A bilocal distribution factors as

$$
P(a,b,c\mid x,z)=\int d\mu(\lambda)\,d\nu(\kappa)\,
 P_A(a\mid x,\lambda)P_B(b\mid\lambda,\kappa)P_C(c\mid z,\kappa).
$$

For $j=0,1$ write $E_j(x,z)=\mathbb E[(-1)^{a+b_j+c}\mid x,z]$. The test uses

$$
 I=\frac14\sum_{x,z}E_0(x,z),\qquad
 J=\frac14\sum_{x,z}(-1)^{x+z}E_1(x,z),\qquad
 S=\sqrt{|I|}+\sqrt{|J|}\le 1.
$$

These are the source assumption and the single-input, four-output test in [arXiv:1112.4502, Eqs. (5)–(6) and (21)–(23)](https://arxiv.org/pdf/1112.4502).

For a direct proof let $A_x(\lambda)$ and $C_z(\kappa)$ denote conditional means of the endpoint signs. Put $A_\pm=(A_0\pm A_1)/2$ and likewise for $C$. Bob's conditional signs have absolute mean at most one. The product measure gives

$$
 |I|\le\mathbb E|A_+|\,\mathbb E|C_+|,\qquad
 |J|\le\mathbb E|A_-|\,\mathbb E|C_-|.
$$

Cauchy–Schwarz gives $S\le1$ since $|A_+|+|A_-|=\max(|A_0|,|A_1|)\le1$ and likewise for $C$. The products of expectations are precisely where conditioning can invalidate the proof.

## 2. A classical relay that passes the setting check

Each source sends a pair of independent fair bits to its two adjacent stations. Write $\lambda=(t,r)$ on the left and $\kappa=(u,s)$ on the right. All four bits are independent. On every attempt the endpoints return

$$
 a=r\oplus tx,\qquad c=s\oplus uz .
$$

Bob records a success $H=1$ exactly when $t=u$. On success, using a fresh independent fair bit $d$, he returns

$$
 (b_0,b_1)=
 \begin{cases}
 (r\oplus s,d)&t=u=0,\\
 (d,r\oplus s)&t=u=1 .
 \end{cases}
$$

On failure he records $\varnothing$. This is a local relay response to the two incoming systems. It can be implemented on classical registers. On the two type registers the success effect is $|00\rangle\langle00|+|11\rangle\langle11|$. It can be read without touching $r,s$. The decision uses no setting, detector record at an endpoint, or final outcome bit.

Two timings give the same accepted law. Bob can log the flag locally, spacelike to the endpoint measurements, and compare logs later. Alternatively, if a herald defines the start of a trial, the relay can announce the single readiness bit first. Store the registers, draw fresh independent settings after readiness, and perform the three final readouts at spacelike separation. The announced bit is constant on those trials. Every started trial returns all outcomes. This second timing assumes independent random generators explicitly. If the protocol instead counts the herald operation as part of each attempt, every failure must also enter the test.

For every $x,z$, $\Pr(H=1\mid x,z)=1/2$. Also $\Pr(H=1\mid\lambda)=\Pr(H=1\mid\kappa)=1/2$. Nevertheless the type probabilities (rows $t$, columns $u$) change as follows.

$$
 P(t,u)=\frac14\begin{pmatrix}1&1\\1&1\end{pmatrix},
 \qquad P(t,u\mid H=1)=\frac12\begin{pmatrix}1&0\\0&1\end{pmatrix}.
$$

The second matrix has determinant $1/4$. The two source marginals remain uniform but their joint law no longer factors.

## 3. Every accepted probability agrees with the quantum experiment

In the first accepted branch $a\oplus c=b_0$. In the second $a\oplus c=b_1\oplus x\oplus z$. Within each branch, $a,c$ and the unused Bob bit are independent and fair. Each branch therefore assigns probability $1/8$ to each of its eight allowed outcomes for a given setting pair. Mixing with equal weights gives

$$
 Q(a,b_0,b_1,c\mid x,z)
 =\frac1{16}\left[1+\frac{(-1)^{a+c}}{2}
 \left((-1)^{b_0}+(-1)^{x+z+b_1}\right)\right].
$$

This is exactly [Eq. (30) of arXiv:1112.4502](https://arxiv.org/pdf/1112.4502#page=10). In particular $E_0=1/2$ and $E_1=(-1)^{x+z}/2$, giving $I=J=1/2$ as in Eq. (31). **The accepted sample gives $S=\sqrt2$.** Even $P(a,c\mid x,z,H=1)=1/4$ for every $a,c$. A check for observable endpoint dependence misses the failure.

For an independent Born-rule check, use two singlets in the order $A,B_L,B_R,C$. Bob's Bell vector is $(|0,b_0\rangle+(-1)^{b_1}|1,1\oplus b_0\rangle)/\sqrt2$. The endpoints use effects
$M_{a|x}=[\mathbf1+(-1)^a(Z+(-1)^x X)/\sqrt2]/2$, with the analogous $M_{c|z}$. These are the settings and label order of [Sec. III A, pp. 9–10](https://arxiv.org/pdf/1112.4502#page=9). With $i,j,k,l$ computational bits, the projection onto Bob's vector leaves the unnormalized endpoint vector $g/(2\sqrt2)$ where

$$
 g_{il}=\sum_{j,k}(j-i)(l-k)\,\mathbf1_{j\oplus k=b_0}(-1)^{j b_1}.
$$

Here $j-i$ and $l-k$ are the two singlet coefficients with their common normalizations removed. Contraction with the endpoint effects gives $g^\mathsf{T}(M_{a|x}\otimes M_{c|z})g/8$. The verifier evaluates this expression independently for all 64 cells, checking cancellation of the coefficient of $1/\sqrt2$ before comparing to $Q$.

**Counting attempts changes the conclusion.** Without discarding failures the success cells have mass $Q/2$, and $P(a,\varnothing,c\mid x,z)=1/8$ for each pair $a,c$. These are exactly the statistics of an independent half-probability erasure at Bob on the ideal experiment, even with the erasure symbol retained. If Bob locally fills a failure with two independent fair bits, it contributes zero to both correlators. The full data give $I=J=1/4$ and $S=1$. The random assignment is a local operation on every failure, in line with [Sec. III C 1](https://arxiv.org/pdf/1112.4502#page=12). No independence assumption about the mechanism that caused the erasure is warranted from these frequencies alone.

## 4. Sharp dependence on the success rate

Consider only the geometry above with a flag generated at Bob from the two inputs and private randomness, independent setting choices, binary endpoint readout on every attempt, and $h=\Pr(H=1)>0$. Let $S_H$ be the score on successes. Every bilocal model on attempts obeys

$$
 S_H^2\le\min(2,1/h).
$$

Indeed, replacing failures locally by uniform bits gives $I_{\rm all}=h I_H$ and $J_{\rm all}=h J_H$. Section 1 proves $h S_H^2\le1$. On successes the classical model still has a shared hidden variable (the pair of source variables with its posterior law). Thus $|I_H|+|J_H|\le\mathbb E_H[|A_+ C_+|+|A_- C_-|]\le1$ by the pointwise endpoint bounds. This implies $S_H^2\le2$.

Here is an explicit saturation proof that also keeps the failure cells. Write $Q_V=VQ+(1-V)/16$ with $0\le V\le1$, the white-noise family in [Eq. (33)](https://arxiv.org/pdf/1112.4502#page=10). For the full table
$$
 P(a,b_0,b_1,c\mid x,z)=hQ_V,\qquad
 P(a,\varnothing,c\mid x,z)=(1-h)/4,
$$
**a bilocal model exists exactly when $hV\le1/2$.** Necessity follows from $S_H^2=2V$. For sufficiency set $m=\min(1,2h)$ and $w=hV$. Use the same sources and endpoints. At Bob use the following probabilities conditional on the types, before conditioning on success.

| Types | Signal pair from Section 2 | Two uniform independent bits | Failure |
|---|---:|---:|---:|
| $t=u$ | $2w$ | $m-2w$ | $1-m$ |
| $t\ne u$ | $0$ | $2h-m$ | $1-2h+m$ |

All entries are nonnegative since $2w\le\min(1,2h)$ and $0\le 2h-m\le1$. Each row sums to one. The two rows occur with equal probability. The signal contributes $wQ$, the uniform branch contributes $(h-w)/16$ per cell, and on failure $r,s$ still make the two endpoints uniform and independent. This proves the full-table claim. Taking $V=\min(1,1/(2h))$ attains the bound at every $h$. For instance at $h=99/100$ and $V=50/99$, dropping just one percent gives $S_H^2=100/99>1$ while $S_{\rm all}^2=1$.

The result concerns this measurement scenario and noise family. It imposes no universal efficiency threshold on other experiments.

## 5. How to repair the trial rule

For a classical relay with acceptance probability $q(\lambda,\kappa)$ the posterior measure is $q\,d\mu\,d\nu/h$. A product filter $q=f(\lambda)g(\kappa)$ preserves independence by separate normalization. Conversely, for these fixed priors a product posterior forces this factorization almost everywhere, by taking the two marginal densities relative to $\mu,\nu$. This is a statement about preservation of the actual latent variables. Failure of the factorization alone would not prove an observed violation. Section 3 supplies the explicit violation.

[arXiv:2501.14027, Eqs. (1)–(3) and Propositions 1–2, pp. 2–3](https://arxiv.org/pdf/2501.14027#page=2) characterizes a quantum fair-sampling measurement by a product conclusive effect on its incoming systems and proves a same-network realization under fair sampling. Its discussion on p. 3 distinguishes assuming that property from certifying it. The classical argument here is independent of the quantum theorem. The [review cited by the card, p. 28](https://arxiv.org/pdf/2104.10700#page=28) discusses an ordinary Bell test on swapped pairs as an indirect test. Its local bound admits shared randomness, so the same conditioning issue need not invalidate that test.

Define attempts before any joint success filter and keep every outcome, or prove the bound for the actual inclusion procedure. To reuse an unmodified independent-source bound on heralded trials, justify the required causal structure after selection for the full null class, including the independence of the settings. Separate source flags with justified independent generation can meet that condition. A flat success rate alone cannot.
