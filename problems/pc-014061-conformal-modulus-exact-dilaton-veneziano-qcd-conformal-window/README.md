# PC-14061 · A spectral test for a chiral modulus at the Veneziano edge

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

[Physics Commons PC-014061](https://openrsi.foundation/openrsi-physics/commons/p/PC-014061/) asks whether massless Veneziano QCD has an exact conformal modulus at the lower edge of its conformal window. **The existence question remains open.** This work gives a quantitative test for a branch with a dilaton and the pions of chiral symmetry breaking to the diagonal.

Compare the lowest energies on a unit three-sphere in three sectors of fixed vector flavour charges. Keep the sum of squared charges the same, and form the third sector by taking half the flavour multiplicities of each of the first two. Subtract the average of the two original energies from the third and divide by $N_f^2$.

* With paired opposite charges, canonical determinant positivity gives a nonnegative difference under the regulator and limit conditions in [§2 of the proof](proof.md). The difference measures the exponential decay rate of the overlap of two positive gauge-field measures.
* Under the minimal flat-branch assumptions of §3, the subtraction cancels the leading energy and all unknown local contributions through four derivatives. A strictly positive convergent sum remains. For the profiles in Eq. (4), the limiting difference exceeds $5s/64$, where $s$ is the common large-charge slope. At the illustrative value $s=1/2$ the prediction lies between 0.039406535967 and 0.039406535968.
* In a separate quantum model retaining only spatially constant fields, the strict large-rank energy is obtained exactly by a one-variable minimization. The difference tends to a constant for a flat potential and grows as $L^{1/3}$ for a fixed positive quartic.

Here nonzero charges scale as $N_f L$ across a fixed fraction of flavours. The rank limit precedes the large-$L$ limit. Establishing the effective description, its control in these limits and the actual QCD spectrum would require further nonperturbative input. A modulus with different light fields could evade the test.

## Verification

[verify_all.py](verify_all.py) uses the Python standard library, exact rationals, integer square roots and a proved infinite-tail bound. It runs offline in one thread. The checks cover the rotating-frame quadratic form, charge and radial normalizations, mixture and logarithm identities, and three interval enclosures. Nine deliberately corrupted calculations are rejected at their expected checks. The verifier checks the mathematics of the model and examples. It makes no measurement of the QCD spectrum.

Run from this directory with

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

The expected exit code is zero and [verification_output.txt](verification_output.txt) contains the exact stdout. The derivation, assumptions, external results and remaining gap are in [proof.md](proof.md).

## Public status check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014061/) showed open. Searches of [the public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) over titles, bodies and comments found no matches for PC-14061, PC-014061, PC-0014061 or the phrase “conformal modulus”. These searches do not establish priority.

