# PC-1340 · First-band spectrum of a dilute spin-1/2 Fermi gas

**Proposed Full Solution** to the [Physics Commons existence question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001340/), subject to expert review.

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

Use integer Fermi radius $R$ in lattice units, fill both spins, and take $R$ to infinity. In fixed length units set

$$
N=2\#\{k\in\mathbb Z^3: |k|^2\le R^2\},\qquad
L=R^{47/8},\qquad u=(2\pi/L)^2.
$$

For any fixed nonzero nonnegative radial compactly supported square-integrable potential, [proof.md](proof.md) gives a proposed comparison for **every gap through $3u/2$**, including multiplicities. The mean potential energy of each state there is of order $uR^{1/8}$, so it dominates the gaps. The proof uses no assumed thermodynamic convergence rate.

For transfer $q$, let $d_q$ count pairs from the squared-radius shell $R^2$ to $R^2+1$ with that transfer. When $d_q>0$, the density mode shifts up from $u$ by $8\pi a d_q/L^3$, three spin modes shift down by the same amount, and $4(d_q-1)$ modes stay at $u$ to this precision. Here $a$ is the scattering length. The uniform error is $O(L^{-3}R^{-3/8})$. In the balanced sector only one downward mode and $2(d_q-1)$ unshifted modes occur alongside the density mode.

The quadratic in Section 2 retains the normal particle–hole scattering and anomalous pair creation terms of the renormalized contact vertex. Section 9 also treats actual fermionic pair operators with their exact free energy. The main step is the common-shift estimate in (8). The two squares in (7) and the trial map in (9) then give the two-sided counting inequality (22).

The claim is confined to the stated joint scaling and first band. It does not assert a fixed-density limit, a multipair spectral theorem, or control of finer splittings within the listed groups. The proof relies on standard analytic and arithmetic facts identified in Sections 2–3 and 6. Its many-body comparison is derived in the text.

## Reproduction

Use Python 3.10 or newer. Run in this directory.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The recorded stdout is [verification_output.txt](verification_output.txt). For a byte comparison run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) is deterministic and single-threaded. It uses integers and exact rational arithmetic from the standard library, reads no data files, and makes no network calls.

- It checks the exponents in the estimates, the completed-square identity, the high-transfer denominators, and a sequence of growing transfer multiplicities.
- At $R=1$ it constructs the contact matrix from occupation-bit operations, compares all 82,944 first-band entries, tests 288 eigenvectors, and verifies two-pair amplitudes for both spin conventions. It checks the free commutator on actual fermionic pairs.
- A finite momentum cutoff and a test threshold $M=2$ exercise the blocked sets, shared outputs and moving cutoff in Section 7. A rational bosonic matrix pencil checks frequency counts with higher modes present. These are finite test cases, distinct from the asymptotic cutoff choices.
- Eleven deliberate mutations must fail at their targeted checks. An unexpected failure or surviving mutation exits with an error.

These are reproducible checks on the derivation. The continuum estimates and asymptotic theorem require mathematical review of [proof.md](proof.md).

## Public record checked on 2026-12-30

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-001340/) showed open status. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for `PC-1340`, `PC-001340`, `PC-0001340` and the title phrase found no competing solution. [Issue 5704](https://github.com/OpenRSI-Foundation/physics-commons/issues/5704) mentions this card in a separate specific-heat problem. This search cannot establish priority. Public mathematical references appear in the proof. No submission was made.
