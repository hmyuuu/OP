# PC-12100 · On-shell glueball radiation in a slow singlet passage

**Status — Partial Result**

**Sole contributor**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is established

[The problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012100/) asks for the probability of at least one escaping glueball and the unconditional mean radiated energy per close passage. [The proof](proof.md) gives a conditional prediction in a singlet model that couples the passing pair to the trace of the pure gauge stress tensor.

Let $u$ be relative speed, $M$ the lightest scalar glueball mass, $m$ the quirk mass, $b$ the impact parameter, $K$ the local pair kinetic energy, and $J$ orbital angular momentum. Take $u\to0$ at fixed $z=Mb/u=MJ/(2K)>0$ with $m u^3/M\to\infty$. The two limits are

$$
\frac{(P_{\ge1},\,\mathbb{E} E_{\rm esc}/M)}{u^6\log^2(1/u)}
\longrightarrow (C_0(z), C_1(z)).
$$

Both coefficients are positive integrals of a single zero-momentum Euclidean correlator at times $\tau\ge 2b/u$. Three samples and a pole residue give sharp bounds over positive spectral measures with the prescribed support. The derivation includes many-glueball states and proves independence of the smooth outer cutoff.

At $z=2$, treating [lattice pole parameters](https://arxiv.org/pdf/0808.3151) and [three correlator estimates](https://arxiv.org/pdf/1002.3343) as exact central inputs gives $10^6 C_0\in[355.32,655.66]$ and $10^6 C_1\in[438.72,771.62]$. These illustrative numbers bound scaled coefficients. Section 6 of the proof shows wider ranges when inputs vary.

**Open gap.** The scalar, single-insertion response and escape assumptions have yet to be established for a moving confining string. The proxy data have uncontrolled systematics here. The general SU(3) probability and energy loss at finite speed and arbitrary close-passage angular momentum remain open.

## Verification

Run from this directory with standard-library Python 3.9 or later.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[The verifier](verify_all.py) runs offline on one thread. It uses integer and rational intervals for quadrature, tail bounds, the energy identity, spectral bounds and table rounding. It also checks normalization and finite product moments and requires ten mutated calculations to fail. The reference run exited with code 0 and reproduced [the saved stdout](verification_output.txt) byte for byte. These checks certify arithmetic under the stated assumptions. They cannot validate microscopic matching or the lattice inputs.

## Public status check

On 2026-12-30 the [padded card URL](https://openrsi.foundation/openrsi-physics/commons/p/PC-012100/) listed the problem as open. The supplied short URL returned HTTP 404. Searches of [the public repository](https://github.com/OpenRSI-Foundation/physics-commons/issues) found no matching issues under [PC-12100](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-12100%22), [PC-012100](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-012100%22), or [PC-0012100](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0012100%22). This is a limited search and does not establish priority.
