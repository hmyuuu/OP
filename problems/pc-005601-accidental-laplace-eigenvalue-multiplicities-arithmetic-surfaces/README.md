# PC-005601 · Accidental Laplace multiplicities

**Partial Result** · [Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-005601/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

For the maximal-order surface of discriminant **210**, the complete interval $0<\lambda\le70$ contains **278 eigenvalues, all simple**. This is a genus-five surface in the question's torsion-free family. Each eigenspace in the window is therefore an irreducible complex representation of the full isometry group. The calculation applies to every maximal order and real splitting at this discriminant.

The closest two levels, numbered 22 and 23 from the first positive one, lie in different symmetry sectors. Their separation is between **0.000022021890** and **0.000022021894**. The first eigenvalue is between 0.382058175172 and 0.382058175174. All spectral endpoints are in units of Laplace energy $\lambda$.

The proof also gives a general reconstruction theorem. For each fixed compact orientable hyperbolic surface, a polynomial constructed from lengths through $O(\sqrt W)$ matches the spectral multiset through energy $W$ to accuracy $\exp(-c\sqrt W\log W)$ for large $W$. This allows nearly coincident roots or repeated roots. The finite calculation resolves multiplicities by separate rigorous root counts and sign tests.

**Open boundary.** This leaves the question open above 70 at discriminant 210 and gives no general simplicity theorem at other discriminants. The argument is a computer-assisted mathematical proof with external theorem inputs. The card lists a Lean checker. This package supplies no Lean proof of the full conjecture.

## Reproduction

Run from the directory containing these four files with a standard CPython 3.10 or newer.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

To compare every output byte with the saved transcript, use

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The Python program is single-threaded and uses only the standard library. It reads no data files, makes no network requests and needs no guessed spectral list. Its computations use exact integers and outward intervals, including explicit allowances for correctly rounded decimal logarithms and exponentials. The two commands above were run and the comparison succeeded.

| File | Purpose |
|---|---|
| [proof.md](proof.md) | Theorems, arithmetic and analytic inputs, derivation of orbital weights, numerical error proof, and general reconstruction argument |
| [verify_all.py](verify_all.py) | Generates the orbit data, constructs 32 projected determinants, checks root counts and disjoint brackets, then tests eight deliberately corrupted inputs |
| [verification_output.txt](verification_output.txt) | Full ordered list, gap and width bounds, and rejection reasons for the eight controls |
| [README.md](README.md) | Scope, reproduction and context |

The decimal mask encodes the character by bit weights 1, 2, 4, 8, 16 for the signed norm generators $2,3,5,7,-1$. A set bit indicates eigenvalue $-1$ for that involution. Each row gives an **open** interval. Bracket widths vary. The largest is 0.034359738368 at index 268. All are disjoint, including between different characters.

## Context and public check

The [squarefree computation](https://arxiv.org/abs/2201.08760) and [rigorous Maass database](https://arxiv.org/abs/2502.01442) describe completeness results through composite squarefree level 105. The certificate here treats 210 directly on the compact quotient. The [spectral correspondence](https://arxiv.org/abs/math/9805018) transfers the positive multiplicities to the weight-zero trivial-character newspace of that level. The present work does not depend on database entries.

On 2026-12-30 in Taipei the live card matched the supplied statement and showed open status. Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) under `PC-5601`, `PC-005601`, `PC-0005601` and the title phrase “Accidental Laplace” identified no competing solution. The short spelling returned an unrelated bibliographic match in [issue 12600](https://github.com/OpenRSI-Foundation/physics-commons/issues/12600). This search does not establish priority. Nothing was posted.

