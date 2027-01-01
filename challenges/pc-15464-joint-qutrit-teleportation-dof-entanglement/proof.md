# PC-15464 · What does joint teleportation require?

[The live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015464/) asks for an experiment. The counterexamples below concern the inference from its input-output specification to the physical resources in its last sentence. Neither is a report of an experiment. Ideal noiseless operations suffice to test a claimed necessity.

## Target and interpretation

Choose one photon with orthogonal basis modes $|i,j\rangle$, where path $i$ and orbital angular momentum label $j$ each take three values. Label the output modes of another photon the same way. Write $H=\mathbb C^3\otimes\mathbb C^3$. The ideal target is the identity from the first copy of $H$ to the second, including on states correlated with an arbitrary external reference. This meets the coherent transfer criterion for both DOFs and their correlations.

Allow preshared entanglement, classical communication and arbitrary local operations. No quantum system carrying the unknown state travels between laboratories. The card specifies neither passive optics only nor a fixed physical encoding throughout. The [posing review](https://arxiv.org/pdf/1911.10006v2#page=15), §V, p. 15 (28 November 2019), asks how several high-dimensional DOFs can be teleported experimentally. The [binary demonstration](https://arxiv.org/pdf/1409.7769v2), Eqs. (1)–(2) (12 December 2014), uses a hyperentangled pair. This particular resource choice is also present in qutrit form in [the proof for #17504](https://github.com/QingyunQian/OpenProblemHunter/blob/bae9d77c8996d02a197281ed1782abc2fe125863/problems/quantum-information/PC-015464-nine-rail-teleportation/submission/solution.md), under “Constructing the optical resource”.

## A common contraction formula

Work over $\mathbb F_p$ for $p=2,3$, with $\omega=\exp(2\pi i/p)$. For $n$ digits set $D=p^n$. For vectors $s,t$ use the Bell ket on input $X$ and sender resource $A$

$$
|B_{s,t}\rangle=D^{-1/2}\sum_x\omega^{t\cdot x}|x\rangle_X|x+s\rangle_A .
$$

The inner product vanishes for unequal shifts. With equal shifts, the sum over each digit gives $p$ for equal phase labels and zero otherwise by the finite geometric series. Hence these $D^2$ vectors are an orthonormal basis. Each ket factors into single-digit Bell kets. Measuring each digit pair separately, in any order, implements these projectors because the factors act on disjoint registers.

Share $|R_f\rangle=D^{-1/2}\sum_a|a\rangle_A|f(a)\rangle_B$ for a permutation $f$. On input $|x\rangle$, contraction with the Bell bra forces $a=x+s$, leaving

$$
D^{-1}\omega^{-t\cdot x}|f(x+s)\rangle_B .
$$

Bob applies the inverse permutation, subtracts $s$ and multiplies the resulting basis vector $|y\rangle$ by $\omega^{t\cdot y}$. The resulting branch operator is $I_D/D$. Its probability is $1/D^2$ for every normalized input. This derivation uses only the displayed states and their inner products.

## Witness 1 · Four independently consumed binary links

Let $e(0)=00$, $e(1)=01$, $e(2)=10$, and $E|i,j\rangle=|e(i)e(j)\rangle$. This is an isometry. Alice uses the following local operation on her input photon and four blank qubits,

$$
|i,j\rangle|0000\rangle\longmapsto |0,0\rangle|e(i)e(j)\rangle.
$$

It extends to a unitary by swapping each input basis ket on the left with its partner on the right for $(i,j)\ne(0,0)$ and fixing all remaining basis kets. The eight swaps are disjoint. Bob performs the inverse with his own blank photon after correction. These operations preserve the single-photon sector and erase no unknown amplitudes. The unused bit pattern $11$ per digit never occurs after ideal correction.

Take $p=2,n=4,f(a)=a$. The shared resource factors into four ordinary two-qubit Bell pairs. Each physical carrier may be a separate two-level memory. Each measurement acts on just one encoded qubit and one local half of one pair. The rule above gives $Z^t X^s$ on each receiver qubit, with $X$ flipping the bit and $Z$ multiplying $|1\rangle$ by $-1$. The four rounds can take place successively with corrected qubits stored at Bob. No simultaneous multi-DOF analyzer is required.

For each of $16^2=256$ outcomes the decoded operator is $E^\dagger I_{16} E/16=I_9/16$. Summing the branch density matrices gives the original input. This also holds tensored with any reference identity. In particular the protocol preserves the off-diagonal entries of the intra-photon entangled state $\sum_i|i,i\rangle/\sqrt{3}$. The product resource has total Schmidt rank 16. No individual shared pair even has a third level.

One can group the four links mathematically into larger systems or call the product of Bell measurements a logical joint measurement. Such a description imposes no requirement on the dimension of an individual physical link or the simultaneous operation of the analyzers. This is why the physical and logical readings change the class of experiments admitted by the last sentence.

## Witness 2 · One pair of photons with fixed ternary DOFs

Now take $p=3,n=2$, with the physical DOF ordering $A_1,A_2,B_1,B_2$. Use

$$
|R_f\rangle=\frac13\sum_{a,b=0}^2 |a,b\rangle_A|a+b,a+2b\rangle_B ,
\qquad
f^{-1}(u,v)=(2u-v,v-u)\pmod 3 .
$$

The four coefficient rows are $(1,0),(0,1),(1,1),(1,2)$. Every pair has nonzero determinant modulo three. For any two retained coordinates the complementary pair therefore labels the nine summands injectively, so the partial trace kills every off-diagonal term. The retained pair takes each value once. All six two-coordinate reductions equal $I_9/9=(I_3/3)\otimes(I_3/3)$. In particular, neither matching nor crossed individual physical DOF pairs share any entanglement.

The resource has Schmidt rank nine across photons. Alice measures the two qutrit Bell pairs of registers separately. Bob applies $f^{-1}$ locally **after** the measurement, then the shifts and phases above. All 81 branches yield $I_9/9$ as an amplitude operator, with probability $1/81$ each. The protocol never needs to supply two entangled matched DOF marginals. An inverse permutation on Bob's side could turn the initial resource into a product of qutrit Bell states. Pairwise entanglement in a given physical basis is thus a property of the encoding. This witness makes no claim of separability between one qutrit and the whole opposite photon.

## A dimension test that survives recoding

Prepare $|\Phi_9\rangle=\sum_{j=0}^8|j\rangle_R|j\rangle_X/3$ locally at Alice, using a reference $R$. Either identity protocol produces this state on $R$ and Bob's photon. Its normalized Choi overlap with $|\Phi_9\rangle$ is one.

Suppose instead the **total** shared resource has Schmidt number at most $k$, meaning it has a decomposition into pure states of Schmidt rank at most $k$. Including the local test state does not change that bound across laboratories. Each refined local branch acts by a product of linear maps, so it cannot increase the number of product terms in a Schmidt expansion. Local discards can be refined by projections on a basis of each discarded register. Mixing branches, including conditioning on a success event of nonzero probability, preserves the bound by convexity.

For a normalized rank-$r$ pure output with Schmidt amplitudes $c_i$, every normalized product vector has overlap modulus at most $1/3$ with $|\Phi_9\rangle$ by Cauchy–Schwarz. Thus

$$
|\langle\Phi_9|\psi\rangle|^2\le\frac{(\sum_i c_i)^2}{9}
\le \frac{r\sum_i c_i^2}{9}=\frac r9 .
$$

The bound extends to the mixed output by linearity. Total Schmidt number at most eight therefore limits the normalized overlap to $8/9$, strictly below both witnesses. This is a process test, with no assertion about an arbitrary finite ensemble of input fidelities.

## Verification scope

The verifier computes the single-digit Bell Gram matrices by reducing phase polynomials with $1+\omega+\cdots+\omega^{p-1}=0$. It enumerates all shifts and phase vectors, checks every encoded column including leakage and relative phases, and sums exact rational branch probabilities and normalized squared traces. A scalar branch $cI_9$ maps every matrix unit to $|c|^2$ times itself. The second resource's partial traces are computed by explicit bra–ket matching. The dimension inequality is proved above. No calculation here estimates optical loss, engineering feasibility or experimental fidelity.
