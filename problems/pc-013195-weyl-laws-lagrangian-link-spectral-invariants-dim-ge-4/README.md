# PC-13195 · A linear obstruction to the symmetric-product link criterion

**Proposed Full Solution — negative answer to the construction problem under the stipulated Floer hypotheses**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Live card PC-013195](https://openrsi.foundation/openrsi-physics/commons/p/PC-013195/) · [Proof](proof.md) · [Exact checks](verify_all.py) · [Recorded stdout](verification_output.txt)

## Result

On every fixed closed rational symplectic manifold of real dimension $2n\ge4$, there is a constant $C>0$ independent of $k$, the link and the bulk, such that each unitary Morse point in the card's Floer framework satisfies

$$
\frac{1}{k}\nu\!\left(\det\operatorname{Hess}_b W_B\right)\ \ge\ \frac nC>0.
$$

Thus **no sequence or unbounded subsequence meets the requested sublinear Hessian condition**. The closed part also rules out the proposed route through rank-one idempotents of sublinear valuation. This leaves open Weyl laws obtained by other criteria and the broader higher-dimensional closing problem.

## Why the bound holds

A bulk marked point adds two real dimensions to a primary genus-zero count. On a symmetric product, a permutation with $\ell$ cycles shifts the degree by $n(k-\ell)$. Thus every nontrivial sector offsets at least those two dimensions. The surface transposition has shift one, explaining the dimension threshold.

A two-form representing the first Chern class on the base is bounded above on complex lines by $C\omega$. The same constant works on every power by summing over coordinates. Combining this estimate with the virtual dimension formula bounds the degree loss in a quantum product by $2C$ times its Novikov cost. A common eigenline then forces the eigenvalue of a degree-$d$ class to have valuation at least $d/(2C)$. The two degrees paired in the open–closed trace add to $2nk$, giving the bound above.

## Dependencies and scope

* [The closed theory](https://arxiv.org/pdf/2502.11290v3) supplies the age shift, virtual dimension and primary bulk product. The obstruction includes all nonidentity sector bulks in the link criterion and extends on the closed side to ordinary parity-even primary bulk.
* [The link criterion](https://arxiv.org/pdf/2512.00454v1) appears in Proposition 1.9. Its §3.2, especially Proposition 3.11, Assumption 3.12 and Corollary 3.15, supplies the conditional link to the Hessian. The proof states the precise identities used and gives a second derivation using just the idempotent implication. The analytic open–closed package remains an assumption exactly where needed.
* “Unitary” means valuation zero for the additive Novikov valuation. See the convention discussion in [§1](proof.md). The additional unit-insertion argument for general even bulk is unnecessary for the bulk in the link criterion.

## Reproduction

Run in this directory with standard Python 3.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The first command prints the checks. The second exits successfully and silently on byte equality. The single-threaded verifier uses integer and rational arithmetic, reads no data files and makes no network calls. It checks 13 symbolic identities, 117 rational covering examples, all 271 cycle types for $1\le k\le12$, and 11,372 ordered basis pairs in five explicitly solvable Frobenius algebras. Nine mutations must each trigger their intended failure. They alter age multiplicity, the marked-point dimension, the sign of bulk cost, area normalization, dual degree, the Hessian inequality, a multiplication coefficient, an eigenvector or the trace.

These computations test the algebra. The universal argument is the written proof. The script does not verify virtual cycles, construct Floer maps or count discs.

## Public checks

On 2026-12-30 (Asia/Taipei) the live card displayed open status. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-13195, PC-013195, PC-0013195, the link terminology and the preprint identifier found no competing solution for this card. A comment-inclusive hit on the first spelling was an unrelated quantum-walk issue. These checks cannot establish priority. The argument awaits independent review. Nothing was posted.
