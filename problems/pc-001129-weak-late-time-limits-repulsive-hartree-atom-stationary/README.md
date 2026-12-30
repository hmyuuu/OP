# PC-1129 · Weak limits of a repulsive Hartree atom

**Partial Result** for [Physics Commons PC-001129](https://openrsi.foundation/openrsi-physics/commons/p/PC-001129/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

Given a sequence with weak $H^1$ limit $\phi$, the time translates converge locally in $L^2$, uniformly on bounded time intervals, to the Hartree solution $v$ through $\phi$. The [proof](proof.md) gives two sufficient conditions for $v(t)=e^{-i\mu t}\phi$ with $-Z^2/4\le\mu\le0$. The zero profile is included.

| Observation of the limit trajectory | Sufficient hypothesis |
|---|---|
| Wave on one infinite planar slab of any positive width | After an optional common phase with bounded phase derivative, the points with compact temporal Fourier support occupy positive measure in every open ball in the slab. |
| Mass inside concentric balls for a radial limit | For some $R>0$, the enclosed mass has compact temporal Fourier support at every radius in $(0,R)$ except possibly countably many. |

Neither test needs a common frequency bound. The radial test uses no phase information. Equation (3a) also gives an equivalent test on the original trajectory along the chosen sequence, using a single fixed temporal filter. Its output is tested on unit intervals, and its input uses the full time axis.

The main new steps proposed here are the elimination of the Coulomb field on measurable sets, the joint continuation estimate through the nuclear plane, and the contraction of the frequency band of the radial mass derivative. The last argument works across zeros of the wave. The frequency sign has an independent proof by truncated moments.

**What remains open.** The unrestricted problem asks for stationarity of every weak late-time limit. We have no general estimate forcing the filtered output in (3a) to vanish. A nonstationary limit would have unbounded temporal spectrum at almost every point of some ball in each slab, for every allowed common phase. A nonstationary radial limit would have unbounded enclosed-mass spectrum at uncountably many radii in every centered ball. These possibilities remain open.

## Reproduce the checks

Run in this directory with Python 3 and the standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) is single-threaded and reads no files or network data. The exact rational polynomial checks cover the wave and radial eliminations, spectral endpoint algebra, strip estimates, and virial remainder. Ten negative controls must fail at their designated checks. [verification_output.txt](verification_output.txt) is the captured stdout. The script does not formalize PDE analysis or certify the conjecture in Lean. The analytical inputs and arguments appear in [proof.md](proof.md).

## Public record and scope of the literature check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-001129/) displayed open status with a 2026-11-30 review date. Searches of the public [Physics Commons tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-1129, PC-001129, PC-0001129 and the Hartree atom title terms found no competing solution. [Issue 1129](https://github.com/OpenRSI-Foundation/physics-commons/issues/1129) concerns PC-428. This was a bounded search and cannot establish priority.

The target is [Conjecture 1 in the published source](https://msp.org/apde/2013/6-5/apde-v6-n5-p07-p.pdf). The [linked survey](https://github.com/MColbrook/AIM/blob/main/problems/1062-late-time-local-mass-and-kinetic-energy-of-hartree-atoms.md) addresses related local limsup bounds. The proof discusses the distinction from [compact-spectrum results for local nonlinearities](https://arxiv.org/abs/1810.09047). The result here is a proposal for mathematical review. No online submission was made.
