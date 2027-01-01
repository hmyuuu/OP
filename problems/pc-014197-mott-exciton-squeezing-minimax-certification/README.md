# PC-14197 · Partial Result

**Experimental test of harmonic quadrature squeezing at a Mott exciton**  
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

The [open card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014197/)
requires an experiment. This result determines when a two-band measurement
can certify the claimed enhancement and how the required trial count scales.
No material was measured. Whether a Mott sample shows the effect remains open.

## Main result

In vacuum units let $d=1-\min_\theta{\rm Var}(2X_\theta)$, using
[Eq. (8) of arXiv:2503.15932v1](https://arxiv.org/pdf/2503.15932v1).
Test whether the resonant deficit beats both zero and the detuned deficit
by at least $\delta$, against a null of no strict enhancement.

For independent trials, assume fixed vacuum-loss efficiencies independently
unknown in $[\ell,u]$, $0<\delta\le D\le1/16$ and resonant deficit at most
$D$. Define $\Delta=\delta-[1-(\ell/u)^2]D$.

* **Exact obstruction.** If $\Delta\le0$, a tie and a genuine enhancement
  can produce the same joint optical state at the receiver for every trial.
* **Sharp trial complexity.** For $\Delta>0$ assume each centered mode
  satisfies $\langle(N+1)^p\rangle\le M$, $1<p\le2$, $M\ge4$.
  With both errors at most $\alpha\le1/4$, the minimax number of signal
  pairs, up to constants depending only on $p$, is
  $$
   \log(1/\alpha)\max\{(u\Delta)^{-2},(M/\Delta^p)^{1/(p-1)}\}.
  $$
  A three-angle homodyne test with vacuum controls attains this order.
  Lower bounds allow arbitrary collective quantum measurements. A bound
  on mean photon number alone gives no uniform finite trial guarantee.

At the illustrative $4\times10^{-10}$ dB scale of the Fig. 2(b) axis,
even perfect collection requires more than $9.78\times10^{20}$ pairs
for the uniform 5%-error test in [Section 7](proof.md#7-scale-check-and-limitations).
This is a worst-case bound over allowed states. The eight-electron
calculation supplies no measured bulk signal. The model requires fixed
modes and phases, trusted loss intervals and source bounds. It excludes
drift and excess detector noise.

## Reproduction

Run in this directory with Python 3 and the standard library.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[proof.md](proof.md) gives the general proof. [verify_all.py](verify_all.py)
checks finite certificates with rational arithmetic and rigorous log bounds.
It tests 198 optical state pairs, the example thresholds and estimator
bounds, and rejects 15 deliberate mutations. Two consecutive runs matched
[verification_output.txt](verification_output.txt) byte for byte.

## Duplicate check

On 2027-01-01 UTC the live card showed open. The
[public status file](https://raw.githubusercontent.com/OpenRSI-Foundation/physics-commons/status/problem_status.json)
updated at 09:23:36 UTC gave
  `["PC-14197","free","open",0,0,0,"",[]]`.

Separate [issue](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-14197%22)
and [PR](https://github.com/OpenRSI-Foundation/physics-commons/pulls?q=is%3Apr+%22PC-14197%22)
searches in OpenRSI-Foundation/physics-commons across open and closed
states returned zero matches for each of the following quoted searches.

* “PC-14197”, “PC-014197”, “PC-0014197”, “PC-00014197”
* The full title above, “harmonic quadrature squeezing”, and the combination
  “Mott exciton” with “squeezing”
* “2503.15932” and the additional card DOI fragments “wyk5-k8tk”,
  “3n7b-m3vt”, “00018732.2025.2598130”

“Mott exciton” alone gave zero title hits. An unrestricted search of that
phrase also surfaced an [unrelated comment on PC-4537](https://github.com/OpenRSI-Foundation/physics-commons/issues/14960#issuecomment-8251499525)
about dephasing, Mott density and the exciton Keldysh parameter.
No matching submission was found. This check is a snapshot.
