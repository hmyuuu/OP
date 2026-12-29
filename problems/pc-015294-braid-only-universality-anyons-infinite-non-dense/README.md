# PC-015294 · Braid-only universality of anyons with infinite non-dense images

**Status: Full Solution (proposed proof; not peer reviewed).** The answer argued in `proof.md` is yes. For a fixed simple anyon, infinitude alone suffices for scalable encoded gate approximation. The construction uses a vacuum sector of linearly many copies, a fixed number of auxiliary registers, and braids only. It bounds the norm error including leakage. For a fixed finite algebraic gate library the length bound is `O_X(L (q + log²(2L/ε)))` for `L` gates on `q` qubits. This is not a claim about braid-only preparation of the encoding or readout.

The main arguments are a crossed-color determinant calculation excluding exclusively symmetric charge transfers (§§3–4), a finite spectator construction for exact vacuum compression of Lie elements (§5), and extraction of an entangling Lie algebra from two detectable transfers (§§6–7). Section 8 gives the physical lift and compiler. All cited background results are listed in the proof.

## Reproduce

Python 3, standard library only. From this directory:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify_all.py | diff -u verification_output.txt -
```

`verification_output.txt` is exact stdout. Each `REJECT` is an expected failure of a deliberately corrupted input or rule; accepting it or rejecting it for the wrong reason fails the run. The verifier uses integers, rational matrices, and formal words, independently of the text. It checks the finite identities and model calculations, **not** the full abstract theorem by machine. Expert review of the general proof is needed.

## Public check

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015294/) and the three linked papers were consulted. Searches of `OpenRSI-Foundation/physics-commons` for `PC-15294`, `PC-015294`, and the title phrase in issues, pull requests and comments, plus a public main-tree filename check, found no competing solution. This is a search result, not a guarantee of absence. No submission was posted.

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
