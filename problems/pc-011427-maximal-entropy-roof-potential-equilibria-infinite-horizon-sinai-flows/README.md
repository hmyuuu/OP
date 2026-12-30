# PC-11427 · Maximal entropy and roof equilibria for infinite-horizon Sinai flows

**Status — Proposed Full Solution** to the conditional form of [Physics Commons PC-11427](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11427) (PC-011427). Expert review is needed.

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Proposed theorem

Let \(d=\tau_{\min}\), \(H=h_{\rm top}(\Phi^1)\) and \(P(t)=\sup_\mu(h_\mu(T)-t\int\tau\,d\mu)\) over invariant probabilities with finite mean flight. For the planar periodic, strictly dispersing tables in the question, [the proof](proof.md) gives the following ranges.

| Hypothesis | Conclusion |
| --- | --- |
| \(t>0\) | The supremum is attained and finite. Pressure has its unique zero at \(H\). |
| \(P(t)+td>0\) | The equilibrium is unique, fully supported and Bernoulli, with an exponential flight tail and a Bernoulli suspension. This includes \(t=H\), yielding the unique Bernoulli flow MME. |
| \(P(t)+td>\log 2\) | The equilibrium also integrates the absolute logarithm of distance to the one-step singular set. |

Thus **\(Hd>\log 2\)** suffices for the entire requested package on an open interval containing \(H\). For one disk of radius \(1/10\) on the unit square lattice, a three-successor construction gives \(H\ge\log 3\) and \(d=4/5\). The unrestricted adaptation claim for \(Hd\le\log 2\) and the optimal interval remain unresolved here.

The proof counts limiting flight records at a fixed ray, including records that skip tangencies. It uses weighted counts to compare past and future laws, then uses the signed area enclosed by local stable and unstable arcs to exclude a residual time factor. Sections 1 and 12 specify the inputs and limitations.

## Reproduction

Run in this directory with Python 3.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[verify_all.py](verify_all.py) uses only standard-library, single-threaded integer, rational and polynomial arithmetic. It checks differential identities, 729 slope-multiplier cases, all 12 allowed disk-chain turns, the integer entropy comparison, explicit corridor flights and selected summability estimates. All ten intentionally corrupted cases must be rejected. [verification_output.txt](verification_output.txt) contains the exact stdout of a successful run, reproduced byte for byte on a second run. These checks cover calculations only. The geometric, measure-theoretic and infinite-limit arguments in the proof require expert assessment.

## Public record check

The supplied direct page returned HTTP 404. The [official collection](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) listed PC-011427 as open with the supplied statement. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-11427, PC-011427 and PC-0011427 found no competing submission on 2026-12-30. Issue number 11427 concerns another problem. This search does not establish priority.
