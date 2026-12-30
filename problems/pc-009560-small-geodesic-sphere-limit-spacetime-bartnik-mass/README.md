# PC-9560 · Small geodesic spheres and spacetime Bartnik mass

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For the [stated boundary data](https://openrsi.foundation/openrsi-physics/commons/p/PC-009560/), let $V_r$ be the geodesic ball volume and $\rho=\sqrt{\mu(p)^2-|J(p)|_g^2}$. The construction in [proof.md](proof.md) gives smooth dominant-energy exteriors satisfying both admissibility conditions, with ADM energy and momentum

$$
(E,P)=V_r(\mu(p),J(p))+O(r^5).
$$

* **No strictly enclosing generalized apparent horizon.** The mass divided by $V_r$ has limsup at most $\rho$. Its limit is zero when $\mu(p)=|J(p)|_g$. The mass is then $O(r^4)$, improving to $O(r^5)$ if $\mu(p)=0$.
* **Area outer minimization.** Using the [spacetime Penrose inequality preprint](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-spacetime-Penrose-inequality-and-enclosing-area-September-27-2026/build/sections/weak3.tex) as an external theorem, the limit is $\rho$ for all central data. The timelike mass estimate is $V_r\rho+O(r^4)$.
* **Open case.** For $\mu(p)>|J(p)|_g$, a fixed deficit below $\rho$ under the no-horizon rule would require enclosures of area $O(r^6)$. Equation (3) gives the quantitative threshold. Contact with the prescribed boundary obstructs the inner barrier argument. The general no-horizon limit in this case remains unresolved.

The upper construction and zero-limit cases are independent of the Penrose preprint. The lower bound assumes the standard complete asymptotically flat class detailed in Section 5.

## Verification

Run the standalone Python 3 verifier from this directory.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses only the standard library, one thread and exact rational polynomials. It checks 124 identities and rejects 13 deliberate mutations. Checks include general Taylor data, the two spherical constraint equations, flux normalization, the annular interpolation tensor, boosted charges and corner terms. The saved [verification_output.txt](verification_output.txt) contains stdout from a successful run. The analytic proof and the external theorem require expert review.

The public card uses the zero-padded URL linked above. Searches of the [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) under both PC-9560 and PC-009560 returned no matching submission in the initial search. Section 9 identifies related public work.
