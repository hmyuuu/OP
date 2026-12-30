# PC-5229 · Polynomial conditioning and the leading quasihole free energy

**Partial Result** for [PC-005229, Asymptotic orthonormality of Moore–Read quasihole conformal blocks](https://openrsi.foundation/openrsi-physics/commons/p/PC-005229/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

For the fermionic $\nu=1/2$ Moore–Read disk with Gaussian plane inner product, even $N$ and any fixed $2M\ge4$ charge-$e/4$ holes, let $R=2\sqrt N\,\ell_B$. The results hold uniformly for physical positions $u$ with $|u_a|\le R$ and $|u_a-u_j|\ge RN^{-b}$ for any fixed $b>0$. Taking $b=1$ covers the separated bulk sequences of the question. The proof uses no screening hypothesis.

* **Fusion dependence.** For all sufficiently large $N$, the Gram matrix has full rank and $\lambda_{\max}/\lambda_{\min}\le N^{1000(b+5)M^4}$. The exponent is deliberately coarse. This bounds the norm loss for every unit linear combination, including combinations that cancel the spin-only amplitude.
* **Position dependence.** There is a common scale $C_N^*$ expressed in terms of the no-hole norm in [equation (3)](proof.md#1-statement). Every eigenvalue satisfies

$$
 \sup_{u,j}\left|\frac1N\log\frac{\lambda_j(G_N(u))}{C_N^*}\right|
 \le C_{M,b}\frac{(\log N)^{3/2}}{\sqrt N}.
$$

  This identifies the order-$N$ position-dependent contribution before adding the hole Gaussian and proves its cancellation.
* **Curvature.** For a smooth average over a physical disk of radius $s$ in one analytic chart, the scalar density $\partial_u\partial_{\bar u}\log\|\Psi_{\rm hol}\|^2$ of a fixed unit combination differs from $1/(8\ell_B^2)$ by $O(\sqrt N(\log N)^{3/2}/s^2)$. Its average differs from the average trace density per channel by $O((\log N)/s^2)$. See [Section 9](proof.md#9-an-averaged-curvature-consequence) for the test functions and conventions.

**Open gap.** The card asks for $\|G_N/C_N-I\|\to0$. A sublinear log error can still permit large position-dependent factors, and a polynomial condition bound can still permit unequal eigenvalues. These results do not establish asymptotic orthogonality, pointwise flatness, or equality of braiding and monodromy.

## How to read the argument

[proof.md](proof.md) is the research note. Sections 2–3 convert the chiral block data into a finite exterior expansion and find a nonvanishing scalar coefficient after fixing at most $2M$ electrons. Section 4 bounds the norm of a minor by pairing electrons at half of the removed points and taking a geometric mean over the choices. Section 5 uses those bounds to compare channels. Sections 6–8 compare with the no-hole state by analytic approximation away from the square-root cuts, the fermionic density bound, and a direct logarithmic energy estimate.

The proposed new results are the two uniform Gram estimates and their curvature consequences. The external Ising inputs, including OPE normalization, fusion-tree rules and the spin-only formula, are identified in [Section 2](proof.md#2-normalization-and-the-finite-ising-input). The known [finite zero-mode count](https://arxiv.org/abs/cond-mat/9609079) and [plasma analysis](https://arxiv.org/abs/1008.5194) are useful context. Neither a parent-Hamiltonian gap nor a conclusion about plasma decay is invoked.

## Reproduction

Run from the directory containing the four files.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[verify_all.py](verify_all.py) uses integer and rational arithmetic, the Python standard library, one thread and no network or data files. Its expected stdout is [verification_output.txt](verification_output.txt). A byte comparison can be made with

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The checker tests Clifford and Walsh identities, a four-hole evaluation example with exact relative channel weights, exterior inversion including a cancelled vacuum coefficient, direct polynomial expansion and Gaussian integration with four electrons, coincident derivatives, balanced-subset powers, analytic estimate arithmetic and the final exponent inequalities. It rejects ten deliberately incorrect mutations. The rational four-hole nodes $(0,4,16,196)$ are chosen for exact algebra and do not represent a bulk asymptotic sample. For these nodes the two square roots in the spin sum have ratio $7/8$. Writing the two polynomial coordinates as $8\operatorname{Pf}K_0\pm7\operatorname{Pf}K_1$ leaves relative squared multipliers $1,15$. The printed determinant includes these weights and omits the common scalar and hole Gaussian. The finite checks do not certify the infinite-size proof or the external CFT identities. No Lean proof is claimed.

## Public status check

On 2026-12-30 the [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005229/) was marked open. Public searches of [physics-commons](https://github.com/OpenRSI-Foundation/physics-commons) for [PC-5229](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-5229%22), [PC-05229](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-05229%22) and [PC-005229](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-005229%22) found one cross-reference in [issue 4113](https://github.com/OpenRSI-Foundation/physics-commons/issues/4113), a distinct bosonic gap problem. No competing solution for this card was located. A targeted literature search did not locate the two estimates above. This is a limited priority check. Nothing was posted.

