# PC-14882 · Fixed-depth lower bounds for hyperbolic resonances

**Partial Result** · [Physics Commons PC-014882](https://openrsi.foundation/openrsi-physics/commons/p/PC-014882/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

The question asks whether the resonance count in a moving energy rectangle, multiplied by \(h^\delta\), tends to a positive limit for every sufficiently large fixed depth parameter. This work proves lower bounds for a class of surfaces with arithmetic traces. **Convergence and the sharp lower exponent remain open**, even for the explicit example here.

## What the bounds say

Write \(R=1/h\), and let \(D_\gamma(R)=N(1/R,\gamma)\) use the card's exact rectangle. Assume \(\delta>3/4\) and the trace condition in [proof.md, §1](proof.md). For example, the condition holds for subgroups of the modular group. Set \(p_0=2\delta-3/2>0\). Here are three consequences on every sufficiently high interval \([T,2T]\).

| Fixed depth | Lower bound |
|---|---|
| \(\gamma>3/2-\delta\) | The mean of \(D_\gamma\) is at least \(c T^{p_0}\). |
| \(\gamma>3/2\) | On a set of \(R\) of measure at least \(c_\epsilon T^{1-\epsilon}\), the count is at least \(cT^{p_0/2}\). |
| \(\gamma>4\delta+3/2\) | For every \(0<q<p_0/6\), a positive fraction of \(R\) have count at least \(T^q\). |

In particular the first result gives a superlinear number of poles in a fixed strip. Theorems 1–2 also give estimates on shorter intervals, a second moment bound and improvements from any available essential gap. Section 4 gives an asymptotic for a weighted oscillatory sum when traces are integral.

The explicit example in §8 has \(\delta>5/6\). At \(\gamma=1\) its mean count grows at least as \(T^{1/6}\). At \(\gamma=6\) a positive fraction of centers have at least \(T^{1/36}\) poles in the exact rectangle. All fractions and means use Lebesgue measure in \(R\).

## What changes in the argument

[Earlier arithmetic lower bounds](https://msp.org/apde/2010/3-2/apde-v3-n2-p05-p.pdf), Theorem 1.3 and §3, find large counts along a sequence of disks allowed to move to logarithmic depth. The proof here uses a test phase nearly constant modulo \(2\pi\) on the length spectrum. Its derivative selects the desired frequency interval, while curvature of the phase bounds each pole's contribution. For abundance of individual windows, the proof controls the fourth moment by separating sums of two lengths and accounting for their exact coincidences. Repeated convolution in the length variable controls leakage from outside a fixed frequency neighborhood.

The analytic inputs and their precise uses are given in §2. The strongest short-interval range in Theorem 1 uses [the cumulative counting bound, Theorem 1.1](https://arxiv.org/pdf/2301.03023). The three displayed consequences above do not need this additional result.

## Reproduction

Run in the directory containing the four files.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

* [proof.md](proof.md) contains the arguments, external theorem references and the finite construction.
* [verify_all.py](verify_all.py) uses only Python standard-library integer and rational arithmetic, one process and one thread. It reads no input data, writes only stdout and needs no network.
* [verification_output.txt](verification_output.txt) is the exact saved stdout. The comparison exits successfully without output on equality.

The main finite check enumerates 78,732 reduced words, builds a 44-state matrix in two ways and proves a strict weighted return bound implying \(\delta>5/6\). Nine deliberate mutations must be rejected. The checks support the concrete example and finite identities. The spectral theorems and the infinite estimates in the proof require expert review. No numerical resonance approximations enter the argument.

## Public status check

On 2026-12-30 (Taipei), the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014882/) matched the supplied statement and showed open status. Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) across titles, bodies and comments found no matching issue for [PC-14882](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-14882%22), [PC-014882](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-014882%22) or [PC-0014882](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0014882%22). A title-fragment search found [a different problem concerning an upper bound with cusps](https://github.com/OpenRSI-Foundation/physics-commons/issues/4972). The literature and tracker checks cannot establish priority conclusively. No submission was made.
