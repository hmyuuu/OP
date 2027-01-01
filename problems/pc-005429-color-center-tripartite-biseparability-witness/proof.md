# PC-5429 · When do three-emitter measurements force genuine tripartite entanglement?

**Partial Result**  
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Physics Commons PC-5429](https://openrsi.foundation/openrsi-physics/commons/p/PC-005429/) asks for a common-cavity preparation and validated joint readout. This paper solves the certification problem for a specified incomplete set of measurements. It gives an ideal cavity transfer and a noise budget as design calculations. There are no experimental data.

## 1. Observables and scope

Use a fixed two-level encoding per emitter. All probabilities refer to the same ensemble, possibly conditional on a declared preparation herald obtained **before** random readout choice. Retain every accepted trial regardless of its readout, including vacuum, double and triple excitations. Assume a trusted encoding and readout or independently bounded errors as in §6. A trace-preserving local reduction to qubits also suffices, because it maps every product across any cut to a product across that cut. Undetected leakage or correlated readout without such justification is outside the guarantee.

Index the computational basis by subsets of $\{1,2,3\}$ of excited emitters, with $\varnothing$ the vacuum. Measure

$$
x=\rho_{\varnothing,\varnothing},\quad R_{ij}=\langle i|\rho|j\rangle,\quad
d_{ij}=\rho_{ij,ij}\ (i<j),\quad u=\rho_{123,123}.
$$

Here $|i\rangle$ denotes a singleton and $|ij\rangle$ a double. Write $p=\operatorname{tr}R$, $d=\sum_{i<j}d_{ij}$ and $d_{ji}=d_{ij}$. Physical data require $R\succeq0$, nonnegative populations and $x+p+d+u=1$. These conditions suffice for some state by filling unmeasured entries with zero. No condition on the actual unmeasured entries is imposed. In particular, $R$ is **unnormalized**. Conditioning on a later one-excitation measurement could manufacture apparent entanglement.

A biseparable state is a convex mixture of product states across the three possible singleton cuts, with the cut allowed to vary. A completion is any density operator giving the specified data. A PPT mixture is a sum of subnormalized positive operators each positive under partial transpose on its own singleton cut.

For comparison, [Häffner et al., Eq. (3) and Eqs. (5)–(6)](https://arxiv.org/pdf/quant-ph/0603217) give the usual $2/3$ W-fidelity threshold for three qubits and a method for refining witnesses. [Gangopadhyay et al., Appendix A, Eq. (A1)](https://arxiv.org/pdf/2507.22796v2) consider vacuum mixed with a pure W-class state. Here both arbitrary mixed $R$ and individually resolved double errors are allowed. The proofs below do not depend on a rank-to-determinant inference or on the exactness of a general PPT relaxation.

## 2. Exact projected biseparability test

**Theorem 1.** For physical data the following are equivalent.

1. A biseparable completion exists.
2. A PPT-mixture completion exists.
3. There are three Hermitian $3\times3$ matrices $X_i\succeq0$, three nonnegative reals $x_i$ and six directed nonnegative reals $z_{ij}$ satisfying
$$
\sum_i X_i=R,\qquad \sum_i x_i\le x,\qquad z_{ij}+z_{ji}\le d_{ij},\qquad
\begin{pmatrix}
x_i &(X_i)_{ij}\\
\overline{(X_i)_{ij}} &z_{ij}
\end{pmatrix}\succeq0\quad(i\ne j). \tag{1}
$$

This is a small semidefinite feasibility problem with no unmeasured many-body coherences. Infeasibility forces genuine tripartite entanglement (GME). Feasibility supplies a countermodel to any certification using only these data, even if the true state is GME. The equivalence concerns the projection, not the full density matrix. For simultaneous confidence intervals, allow the data to vary within all their intervals in (1). Only certified infeasibility of that enlarged problem, together with consistency of the measurement model, warrants rejection. Below we also give directly evaluable witnesses.

**Proof.** Product terms are PPT on their own cut since transposition preserves positivity. Group a PPT mixture by cut $i$ and take its singleton block $X_i$, vacuum weight $x_i$ and population $z_{ij}$ of $|ij\rangle$ from group $i$. Under transposition of emitter $i$, the singleton coherence between $i$ and $j$ moves to the vacuum–$ij$ entry. Its principal minor gives (1). Each pair also admits a nonnegative contribution from the third group, explaining the inequality.

Conversely, fix $i$ and put $t=(X_i)_{ii}$. If row $i$ has no off-diagonal entries, realize $t|i\rangle\langle i|$ and the remaining positive block separately. The latter has emitter $i$ fixed in its ground state. This includes all cases $t=0$ or $x_i=0$, by positivity. Otherwise $t,x_i>0$. Set $r_i=\sqrt t$ and $r_j=(X_i)_{ji}/\sqrt t$ for $j\ne i$. Then $X_i-rr^\dagger$ is positive with row and column $i$ zero, by the Schur complement (equivalently Cauchy–Schwarz in $X_i$). Realize this residual with emitter $i$ in its ground state. Add the projector of the unnormalized product vector

$$
\left(|0\rangle_i+\frac{r_i}{\sqrt{x_i}}|1\rangle_i\right)
\otimes\left(\sqrt{x_i}|00\rangle_{\bar i}+\sum_{j\ne i}r_j|j\rangle_{\bar i}\right). \tag{2}
$$

It has singleton vector $r$, vacuum weight $x_i$ and double weights $|r_i r_j|^2/x_i=|(X_i)_{ij}|^2/x_i\le z_{ij}$. It has no triple excitation. Fill unused vacuum, double and triple weights with the corresponding basis projectors. All contributions are positive and biseparable, and the diagonal sum gives trace one. This proves the equivalence including boundary points. $\square$

**Corollary 1 (pure singleton block).** Suppose $R=aa^\dagger$ with all $a_i\ne0$. Set $c_{ij}=d_{ij}/(|a_i|^2|a_j|^2)$ and
$$
L=\min\left\{\tfrac12\sum_{i<j}c_{ij},\ \sum_{i<j}c_{ij}-\max_{i<j}c_{ij}\right\}.
$$
A biseparable completion exists exactly when $xL\ge1$. If any amplitude vanishes, $R$ is supported on at most two emitters and a completion always exists.

Indeed positivity forces $X_i=\lambda_i R$ with $\lambda_i\ge0,\ \sum_i\lambda_i=1$ by testing the kernel of $R$. For full support define $w_i=\lambda_i^2/x_i$, taking $0/0=0$ since $x_i=0$ forces $\lambda_i=0$. Then $w_i+w_j\le c_{ij}$ and $1\le x\sum w_i$ by Cauchy–Schwarz. The maximum sum of nonnegative $w_i$ is $L$. Summing all three constraints or any two gives the upper bounds. If the capacities satisfy the triangle inequalities use $w_i=(c_{ij}+c_{ik}-c_{jk})/2$. Otherwise for the largest edge $ij$ use $w_k=0,w_i=c_{ik},w_j=c_{jk}$. When $xL\ge1$ rescale these weights down to sum $1/x$ and choose $\lambda_i=xw_i,\ x_i=x\lambda_i,\ z_{ij}=w_i|a_i a_j|^2$. This attains (1).

## 3. Exact limit with only aggregate excitation counts and W fidelity

After fixed local phase choices write $|W\rangle=\sum_i |i\rangle/\sqrt3$ and $F=\langle W|\rho|W\rangle$. Suppose only $x,p,d,u,F$ are retained. For $p>0$ put
$$
h=\min\!\left(\frac{\sqrt{xd}}p,\frac{\sqrt2}3\right),\qquad
g(h)=\frac{1-\sqrt{1-4h^2}}{2}.
$$

**Theorem 2.** The complete biseparable interval is
$$
0\le F\le \frac p3\left(2-g(h)+2\sqrt2\,h\right). \tag{3}
$$
For $p=0$ only $F=0$ is possible.

**Proof.** For a subnormalized pure product across $i|\bar i$ let $t$ be its singleton weight on $i$, $y$ the sum on the other two, $x'$ its vacuum weight and $d'$ its total double weight. Product amplitudes give $ty=x'(d'_{ij}+d'_{ik})\le x'd'$. Its W weight is at most $(\sqrt t+\sqrt{2y})^2/3$. Summing over pure terms, put $T=\sum t$, $H=\sum\sqrt{ty}$. Cauchy–Schwarz gives $H\le\sqrt{xd}$ and $H\le\sqrt{T(p-T)}$. Thus
$$
3F\le2p-T+2\sqrt2 H,\qquad T\ge p g(H/p).
$$
On $[0,1/2]$ the objective $2-g(v)+2\sqrt2 v$ increases to $v=\sqrt2/3$ and then decreases, since $g'(v)=2v/\sqrt{1-4v^2}$ in the interior. This proves (3).

For $h>0$ use (2) on one cut with $x_i=x$, $t=p g(h)$, $y=p-t$, $r_i=\sqrt t$ and $r_j=r_k=\sqrt{y/2}$. Its double weight $ty/x=p^2h^2/x$ fits the budget. Fill the residual by diagonal terms. At $h=0$ put all singleton weight on the equal superposition of two emitters with the third in its ground state. The antisymmetric pair attains zero for every choice of counts. Mixing the endpoints preserves the counts and realizes the whole interval. $\square$

In particular a perfect conditional W fringe ($F=p>0$) is compatible with biseparability exactly when $xd\ge 2p^2/9$ for these aggregate data.

## 4. A sharp witness for concentrated excitation errors

Keep the individual doubles. Relabel in advance so that $12$ is the expected noisy pair, and put
$$
q=d_{13}+d_{23},\qquad C=\sum_{i<j}\operatorname{Re}R_{ij}=(3F-p)/2.
$$
For every biseparable state,
$$
C-p/2\ \le\ 2\sqrt{xq}\ \le\ \lambda x+q/\lambda\qquad(\lambda>0). \tag{4}
$$
The coefficient 2 is optimal, and the linear bound has equality examples for every fixed $\lambda$.

To prove this, for any positive $X$ and chosen edge $ab$, let the sign vector $s$ have entries $+1$ on $a,b$ and $-1$ on the remaining site. Then
$$
\tfrac12 s^\dagger Xs=\tfrac12\operatorname{tr}X-C(X)+2\operatorname{Re}X_{ab}\ge0 .
$$
Use edges $13,23,31$ respectively for $X_1,X_2,X_3$. By (1) the sum of the three selected absolute entries is at most $\sqrt{x(z_{13}+z_{23}+z_{31})}\le\sqrt{xq}$. The final inequality is a square. For sharpness use (2) on cut 1 with positive real singleton amplitudes $(a,a+b,b)$ and vacuum weight $ab/\lambda$. Before normalization $q=a^2b^2/x$, $C-p/2=2ab$, and both bounds are equalities. Common normalization preserves them. The witness ignores the size of $d_{12}$ without discarding trials on that edge.

## 5. Common-mode mixing and a strict separation

[Daggett et al., pp. 11–12](https://arxiv.org/pdf/2511.20797v1) discuss cavity exchange in solid-state emitters. Use the two traveling modes in [Lukin et al., p. 3, unnumbered interaction Hamiltonian next to Fig. 1](https://arxiv.org/pdf/2504.09324v1). In a resonant rotating frame, take the ideal specialization
$$
H=\sum_{j=1}^3 \frac{g}{\sqrt2}\sigma_j^+
(e^{i\phi_j}a+e^{-i\phi_j}b)+\mathrm{h.c.},\qquad
\phi_j=2\pi(j-1)/3,\quad g>0.
$$
Here $a,b$ annihilate the common cavity modes and $\sigma_j^+$ raises emitter $j$. Equal couplings, chosen positions, exact resonance, no backscattering, no Kerr drive and negligible dissipation during transfer are design assumptions. They are not claims about the measured device.

Starting with all emitters in the ground state, the two single-photon input vectors couple to
$|W_\pm\rangle=\sum_j e^{\pm i\phi_j}|j\rangle/\sqrt3$.
Their overlap vanishes by the sum of cube roots of unity. Thus $H$ splits on these four vectors into two independent exchange blocks, each $\sqrt{3/2}g\,\sigma_x$. At time $\pi/(2\sqrt{3/2}g)$ the mode qubit transfers to the emitters up to a common phase. An arbitrary input mode density matrix $M$ maps to $VMV^\dagger$ with columns $V=(W_+,W_-)$. Local phase shifts by $-\phi_j$ convert these columns to $W$ and $D=(1,\omega,\omega^2)^T/\sqrt3$, $\omega=e^{2\pi i/3}$. With weight $p$ on this output and otherwise only vacuum and diagonal excitation errors, $F=pM_{aa}$ even for coherent mode mixing. Thus (4) certifies whenever $p(3M_{aa}-2)/2>2\sqrt{xq}$. The general test (1) needs no source model.

**Synthetic benchmark.** Consider the physical block-diagonal state with
$$
x=1/2,\quad p=3/10,\quad u=0,\quad
R=p(9|W\rangle\langle W|+|D\rangle\langle D|)/10,\quad
(d_{12},d_{13},d_{23})=(198,1,1)/1000.
$$
This models wrong-mode admixture and an independent specification of the final excitation distribution. It makes no prediction of a heralding probability or of a particular microscopic error mechanism. Here $F=27/100$, $C=51/200$ and $q=1/500$. The score
$$
S=C-p/2-x/16-16q=167/4000>0 \tag{5}
$$
excludes every biseparable completion. It tolerates a decrease in $M_{aa}$ down to the strict threshold $1453/1800$ at these fixed populations, from solving $p(3M_{aa}-2)/2>x/16+16q$.

**Countermodel after pooling doubles.** Keep even the *entire* same $R$ but replace the three doubles by $1/15$ each. For either pure component separately choose $X_i=R_{\rm pure}/3$ where $R_{\rm pure}=p|W\rangle\langle W|$ or $p|D\rangle\langle D|$. Use $x_i=1/6$, $z_{ij}=1/150$ since $(1/30)^2/(1/6)=1/150$. Each pair consumes only $1/75$. Construct (2), fill unused double weights, and mix the two completions in the stated ratio. Hence even full singleton tomography plus the total double probability would be inconclusive. The distinction persists for a mixed singleton block with nonzero populations on all pairs.

## 6. Joint emitter readout and error control

For each pair $ij$ let $P_k^0=(I+Z_k)/2$ on the spectator. Use Pauli matrices in the locally phase-corrected frame with $Y|0\rangle=i|1\rangle$. Direct expansion gives
$$
\operatorname{Re}R_{ij}=\tfrac14\langle(X_i X_j+Y_i Y_j)P_k^0\rangle,\quad
\operatorname{Im}R_{ij}=\tfrac14\langle(Y_i X_j-X_i Y_j)P_k^0\rangle . \tag{6}
$$
Here $X_i,Y_i$ denote Pauli operators only in this section. In the ordered basis $|i\rangle,|j\rangle$, the second operator including $1/4$ has upper entry $i/2$ and lower entry $-i/2$. Both operators vanish on all other basis vectors. The spectator projector is scored as zero when it fails, with **no renormalization**. One all-$Z$ measurement setting plus four pair settings per pair give (1) in 13 settings. Only the six equal-axis pair settings and all-$Z$ are needed for (5). Common cavity brightness alone is not the joint emitter observable in (6).

For a concrete statistical design fix all phases, pair labels, herald rule, score and sample size independently of the evaluation data. Assume independent identically prepared accepted trials and trusted random settings independent of the state. On the all-$Z$ setting return the value $f_Z$ equal to $-1/16$ for vacuum, $-1/2$ for a singleton, $-16$ on pairs 13 or 23, and zero otherwise. Each other setting returns $f_s$ equal to the product of the two local signs times the spectator ground indicator divided by four. Their seven ideal means sum to $S$. Let $l_s$ be the minimum and $b_s$ the range of each function. These ranges are 16 and six copies of $1/2$, summing to 19. Draw setting $s$ with probability $b_s/19$ and score
$$
Y=\sum_s l_s+19(f_s-l_s)/b_s .
$$
Its mean is the sum of the seven actual means and its range is at most 19.

Assume calibration bounds the total variation distance between the actual and ideal outcome laws by $\epsilon$ per setting on this ensemble, including any correlated readout mixing. The mean shift is at most $19\epsilon$ by the range bound. Under biseparability,
$$
\Pr(\bar Y\ge19\epsilon+t)\le \exp(-2nt^2/19^2),\qquad t>0. \tag{7}
$$
Indeed the log moment generating function of a centered bounded score starts with value and slope zero and its second derivative is the variance under exponential tilting, at most $19^2/4$ by comparison to the midpoint. Integrate twice and apply Markov's inequality to the product of moment generating functions with parameter $4t/19^2$. For $\epsilon=1/2000$, $t=3/100$ and $n=4{,}000{,}000$ this gives threshold $79/2000$ and exponent $7200/361>19$. This is an illustrative type-I error guarantee conditional on calibration. The ideal mean in (5) exceeds the threshold, but this does not guarantee power under worst-case bias. Any probability of calibration failure must be included separately.

## 7. Remaining work

The experimental question remains open. The ideal transfer needs a prepared cavity excitation, independently addressed emitters, phase and timing control, and validation under loss, disorder and dephasing. A real test needs a declared ensemble, measured herald rate if applicable, leakage and joint readout calibration, and data with uncertainty bounds. The exact completion theorem cannot recover hidden entanglement from unmeasured matrix entries. No optimality of the number of settings, sample size or preparation is asserted.
