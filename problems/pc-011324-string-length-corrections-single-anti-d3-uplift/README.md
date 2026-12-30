# PC-11324 · String-length corrections to the single anti-D3 uplift

**Status — Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Physics Commons problem PC-11324](https://openrsi.foundation/openrsi-physics/commons/p/PC-011324/) asks whether a single antibrane remains metastable and supplies the required four-dimensional energy. The results here constrain two pieces of that calculation. **The physical verdict remains open.**

## Results

* **Point probe.** Evaluating the covariant charged vertices of [arXiv:2612.27028v1](https://arxiv.org/pdf/2612.27028v1) on the ideal Klebanov–Strassler tip gives equal curvature and five-form derivative contributions for the antibrane. The quartic charged vertex vanishes. In the stated prescription the charged disk contribution divided by the leading uplift is $-2c/(g_sM)^2$, with $5.9241162002\le c\le5.9241162004$. The proof gives the modular dependence, a local flux-phase test and the remaining contribution required for alignment at fixed moduli.
* **Five-brane barrier.** For the [eight-coefficient potential in Eq. (3.5) of arXiv:2212.07437v3](https://arxiv.org/pdf/2212.07437v3), the first variation lowers the barrier throughout the leading metastable range. In $1/20\le p/M\le1/13$, $0<(g_sM)^2\le12$, this truncation has one interior minimum and no maximum. The proof bounds the correction to the angular force needed to restore a first-hemisphere stationary point and encloses the onset of a barrier for $p=1$, $M=13,16,18,20$.

The two descriptions have different domains. The five-brane truncation diverges at both poles. The point-probe calculation does not fix the neutral terms. Adding these results would not give a matched potential or a controlled estimate of omitted orders.

## Verification

[proof.md](proof.md) gives the derivations, external inputs, coefficient ranges and limitations. Run the following command in this directory.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses the Python standard library in one process and one thread, without network access or input files. It checks exact Gaussian-integer tensor contractions, encloses the warp integral and modular tail, and verifies the stationary points, barrier variations and finite-coupling inequalities with outward interval arithmetic. All nine mutated controls are rejected. [verification_output.txt](verification_output.txt) contains the reproducible stdout. These checks cover the finite calculations. They do not establish the physical completeness of either action.

