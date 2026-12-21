# PC-13161 · Low-temperature 3D Ising interfaces

**Partial result for expert review.** Physics Commons lists this as Track 3C, *Non-translation-invariant states*. Its catalog record is PC-013161. The question asks whether every translation-breaking pure Gibbs state at sufficiently low positive temperature is a translate, rotation or spin flip of a flat Dobrushin state.

**Route A.** The calculation uses low-temperature lattice contours, ferromagnetic inequalities and exact transfer matrices. Section 8 derives both the horizontal and end-cap error bounds before the transfer calculation. For the two-by-two-by-six example at $q=e^{-2\beta}=2^{-512}$, the resulting absolute midpoint error is below $2^{-2278}$.

## Result

For unit coupling and $\beta\ge80\log 2$, the proposed proof gives an explicit way to exclude other pure states near the flat ones. In a cube of side $2N$, sum the deficits between the bulk magnetization and the mean spin aligned with a candidate flat split, then divide by $8N^2$. Minimize over axis directions, signs and integer heights. A translation-breaking pure state whose minimized deficit has limit inferior at most $1/48$ must be a flat Dobrushin state. Other pure states, if any, must remain separated even when the fitted plane varies with $N$.

The proof does **not** establish that every candidate passes this test. The large cutoff is deliberate slack in the counting bounds. The work makes no prediction at criticality and uses no numerical critical data.

The argument bounds paths of disagreements using interface walls and closed droplets. It then controls how much a changed exterior can influence an interior event. The final step converts this estimate into a bound on the observable one-site means. The principal geometric source is [Gheissari and Lubetzky](https://arxiv.org/abs/2010.10486). The reflected-spin method follows [Jiang and Lang](https://arxiv.org/abs/2611.27805). See [Coquille](https://arxiv.org/abs/1411.3265) for the classification question.

## Reproduce

Run in this directory with Python 3.10 or newer. Only the standard library is needed. The captured run used Python 3.14.7.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -I -S -B verify_all.py
python3 -I -S -B verify_all.py | cmp - verification_output.txt
```

The program uses integer and rational arithmetic. It derives the counting budgets and checks the geometric remainder. It also computes an example spin probability from finite Ising transfer sums with rigorous bounds on the omitted lattice, and checks the smallest transfer sum against full enumeration. A negative control must reject a false minimum crossing cost of seven. Running with `-O` must exit nonzero.

- `proof.md` contains the mathematical argument, inputs, error bound, example, scope and sources.
- `verify_all.py` checks the finite calculations. The analytic reductions still require expert review. Physics Commons provides no official checker for this entry.
- `verification_output.txt` is the verifier's captured standard output.
- `log.md` records the work and status checks. Keep the original session separately for provenance. The log is not a trajectory export.

No public submission was made.
