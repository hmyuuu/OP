# PC-8115 · A cold Vlasov–Born–Infeld limit from point charges

**Proposed Full Solution under the card’s microscopic well-posedness prerequisite, for a measure-valued kinetic limit.**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Claim

Choose unit mass, charge $N^{-1/2}$ and Born field strength $\sqrt N$. Divide each physical field by $\sqrt N$ and keep the original positions, mechanical momenta and time. Use local conservation of total particle-plus-field energy and momentum as the particle law.

[Theorem 1 in the proof](proof.md) constructs an expanding cloud from distinct point sources. Provided the microscopic solutions exist on a common interval $[0,T]$ with $0<T\le 1/16$, the empirical phase measures converge uniformly in time in Wasserstein distance $W_1$ at rate $O(N^{-1/4})$. The limit has one momentum at each occupied position and solves the Vlasov equation against all phase-space test functions. Its own density and current generate the fields. On an eighth of the mass the electric force stays below $1/\sqrt2$ of the Maxwell value at the same displacement. Section 8 also treats nonspherical data that generate a magnetic field.

The proof uses a relative energy that subtracts the reference velocity times total momentum. A geometric inequality controls arbitrarily large fields near the charges. Two flux corrections from Gauss’s laws cancel the first variations. This avoids evaluating a field on a point source. The integrated relative field energy has matching upper and lower bounds of order $N^{-1/2}$. The $W_1$ rate is an upper bound.

**Boundary of the claim.** The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008115/) asks for a scaling and a solution, and takes microscopic well-posedness as a prerequisite. The construction uses a cold solution, singular in momentum. It leaves warm distributions and multistreaming open. The required premise is existence of the chosen microscopic dynamics on a common positive time interval. Section 9 proves a short initial evolution for each fixed $N$ with a particular preparation. Its time can shrink with $N$. If the prerequisite grants only separate local lifetimes, uniform continuation remains an additional open step. The proof does not establish microscopic well-posedness.

## Reproduction

Use Python 3.10 or newer. Run in this directory.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) uses integer polynomials and exact rational arithmetic in one process and one thread. It reads no input files and makes no network calls. [verification_output.txt](verification_output.txt) contains the complete expected stdout. The comparison command is silent on success.

- Polynomial coefficient checks cover the constitutive and stress identities, entropy flux corrections, the comparison form, the Gram identity and the symmetrizing matrix calculation.
- An independent implementation uses exact first derivatives at three rational states. It checks a base point and the 28 free gradient directions at each state, including vacuum. All ten linearized columns are tested in each of the 87 cases.
- Exact inequalities check the shell constants and the time bound. Fifteen deliberately incorrect variants must each fail the specified test. Any surviving variant or unexpected failure terminates the program with an error.

These checks audit algebra and constants. The distributional argument, estimates and existence dependencies are in [proof.md](proof.md). The explicit shell uses elementary ODE analysis. The nonspherical extension and the fixed-$N$ construction also use the local symmetric hyperbolic existence theorem cited in §8.

## Public record checked on 2026-12-30 (Taipei)

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008115/) was open and agreed with the supplied statement. Searches of the public Physics Commons tracker for [PC-8115](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-8115%22), [PC-008115](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-008115%22) and [PC-0008115](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0008115%22) found no competing submission for this problem. The two hits for the short spelling were unrelated new problems [10316](https://github.com/OpenRSI-Foundation/physics-commons/issues/10316) and [10317](https://github.com/OpenRSI-Foundation/physics-commons/issues/10317). Related literature is discussed in §10. The search cannot establish priority. No submission was posted.
