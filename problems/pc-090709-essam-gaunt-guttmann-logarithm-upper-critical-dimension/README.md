# PC-90709 · Partial Result

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Physics Commons card PC-090709](https://openrsi.foundation/openrsi-physics/commons/p/PC-090709/) · [Proof](proof.md) · [Exact verifier](verify_all.py) · [Captured stdout](verification_output.txt)

## What is proved

For independent nearest-neighbour bond percolation on $\mathbb Z^6$, **Milestone 2 is equivalent to a polylogarithmic bound on a sum of products of connection probabilities in finite free boxes**. The comparison is unconditional. Whether the sum obeys that bound at $p_c$ is open.

Let $t_{p,r}(x)$ be the probability of connection from 0 to $x$ inside $[-r,r]^6$, zero outside. Define $D_p(r)=\sum_{x,y}t_{p,r}(x)t_{p,r}(y-x)t_{p,r}(y)$ and $L(u)=1+\log u$. The main finite-scale bound holds for every fixed $0<p<1$.

$$
 \sqrt n\,\mathbb P_p(|C(0)|\ge n)
 \le \frac{\mathbb E_p[|C(0)|\wedge n]}{\sqrt n}
 \le C_p D_p(16n) L(D_p(16n)).
$$

The converse bounds $D_p(r)$ by a constant times $L(m)$ times the fourth power of the largest rescaled tail $\sqrt j\,\mathbb P_p(|C(0)|\ge j)$ up to $m=(2r+1)^6$. The proof also relates these bounds to sums over arbitrary sets of sites.

A further comparison preserves the log power $a$ between free-box triangles, full-space triangles truncated in displacement, and the full triangle at $p-t$ as $t\downarrow0$. For $a>0$, a subcritical triangle bound of order $L(1/t)^a$ now gives a rescaled tail bound of order $L(n)^a L(L(n))$. Compare the power $2a$ in [Corollary 1.6 of the earlier triangle argument](https://arxiv.org/pdf/2106.06400). The improvement comes from grouping Fourier factors of every tree diagram into three integer bases and controlling the finite-box boundary weights before applying Hölder.

## What remains open

The card asks for two-sided bounds of order $n^{-1/2}(\log n)^{2/7}$. **Neither direction of the yes/no question is settled.** No numbered milestone is claimed unconditionally.

Under the card's unproved two-sided spatial prediction $\tau_{p_c}(x)\asymp \|x\|^{-4}(\log\|x\|)^{1/21}$ at large distances, the proof gives the following conclusions.

| Quantity | Conditional conclusion |
| --- | --- |
| Free triangle $D_{p_c}(r)$ | Order $L(r)^{8/7}$ |
| Rescaled tail at every $n$ | At most $C L(n)^{15/14}$ |
| Rescaled tail at some $j$ in each $[n/L(n)^3,n]$ for large $n$ | At least $c L(n)^{1/28}$ |

The upper estimate uses only the upper spatial bound. The window estimate needs a matching lower bound on the expected cluster mass in balls. It leaves the lower bound at a prescribed index unresolved. The spatial estimates use a separate argument that retains sites with moderate local mass.

## How to reproduce the checks

Run in this directory with Python 3.9 or later.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

For an exact comparison in a shell supporting pipefail, use

~~~sh
set -o pipefail
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The verifier runs in one process and one thread, using standard-library integers and rational arithmetic. It takes no input, reads no data files, uses no network and prints deterministic output. It checks 11,464 labelled trees through order six, 34,392 basis determinants, 38 exact spatial/Fourier comparisons, and all bond configurations of a path, a ladder and a six-axis star. Further tests cover local splitting, stopped exploration, translated kernels, retained sets, first exits and the exponents. Each of eleven deliberate mutations must trigger its designated failure. Any unexpected outcome terminates the run with an error.

The finite checks are a reproducibility aid. The analytic proof supplies the all-orders and infinite-lattice arguments. It invokes the classical BK inequality for finite products and gives the needed local moment and exploration arguments explicitly. See [proof §1](proof.md) for prior results and the scope of the proposed contributions.

## Public status check

On 2026-12-30 the live card displayed open status. A public repository search including titles, bodies and comments for PC-90709, PC-090709 and PC-0090709 found [the original proposal and acceptance](https://github.com/OpenRSI-Foundation/physics-commons/issues/5713) and [a math rendering report](https://github.com/OpenRSI-Foundation/physics-commons/issues/6665). No competing solution surfaced under those identifiers. This search cannot certify priority. No submission or public comment was made.
