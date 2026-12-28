# Sources

All were opened on 2026-12-28. Hashes are SHA-256 of the files read.

## Primary papers

| Source | Version read | Locator | Supports |
|---|---|---|---|
| A. Roy, A. J. Scott, *Weighted complex projective 2-designs from bases: optimal state determination by orthogonal measurements*, J. Math. Phys. 48, 072110 (2007), doi:10.1063/1.2748617 | arXiv:quant-ph/0703025v2, 17 May 2007 | Abstract; Thm 3.3 p. 7; p. 8; Prop. 4.3 p. 11; p. 12 and table | d+2 bases if d+1 is a prime power; m ≥ d+1, equality only for MUBs; the open case is "neither d nor d + 1" |
| G. McConnell, D. Gross, *Efficient 2-designs from bases exist*, Quantum Inf. Comput. 8, 734 (2008), doi:10.26421/qic8.8-9-4 | arXiv:0710.1502v1, 8 Oct 2007 | Sec. IV p. 4, table (7) | First in-scope dimensions are 14, 20, 21; C(14) ≤ 20 gives 21 bases |
| D. McNulty, S. Weigert, *Mutually Unbiased Bases in Composite Dimensions – A Review*, Quantum 10, 2051 (2026), doi:10.22331/q-2026-04-01-2051 | Published PDF | Sec. 4.1 p. 25; Sec. 9.8 pp. 68-69 | 8 bases in d=6; the minimum is called unknown only for d ≠ p^n − 1 |
| M. Cárdenes Wuttig, J. Tindall, *Using topology to reveal all mutually unbiased bases in dimension six* | arXiv:2611.06917v1, 4 Nov 2026 (preprint) | Theorem 3 p. 6 | No four MUBs in d=6 |

    044e104f90abe341242f8b8cb55d24d50abcb05a361256eab268c5b1648cc518  quant-ph/0703025v2
    282409a187cc418e0b033b36e14ad9a6c33e5c6890cbe805bb188e7240b4a113  0710.1502v1
    1ca8bf2f323d46428544c983e9f259b69649c5a2cb5fded375f7e1e8655eb710  Quantum 10, 2051
    2937fd8fd16e4db5c9d93ad9e6889edb4a6b9dbdf3bb2a2e9f0ee7c3f4d5f69b  2611.06917v1

**Limits**

- The journal PDFs of the first two papers were not opened. The arXiv versions were read. Crossref confirms their journal, volume and DOI. Theorem numbers may differ in print.
- The review prints "d = p^n + 1" on p. 25 where it introduces the d+2 construction. This is a misprint for p^n − 1: the same page uses d=6, and Sec. 9.8 has "d = p^n − 1". The challenge does not quote it.
- The certificates of 2611.06917 were not re-run.

## Physics Commons

- Card file: `data/commons/p/590.json` in `OpenRSI-Foundation/openrsi-physics`, commit `d9bfe8fbc7c64bd848ea46b67165c0e1773e3bd3`, SHA-256 `0ba25e1fe1d80e258d591b2c962285816906acca1b96cbf61da21c133051eb38`. The copies on the website and on `main` have the same `entry_point`.
- #2999: listed result, issue text, and review reply https://github.com/OpenRSI-Foundation/physics-commons/issues/2999#issuecomment-7844289533 (the d=6 example).
- #3041 (21 bases, d=14) and #3243 (32, 32, 62 bases for d=20, 21, 33): accepted results. #3243 is by Huai-Ming Yu and Qingyun Qian.
- Earlier `entry_point` challenges: #7635, #7653, #11379, #7640. The labels and decision texts were read for all four.
- Form: `.github/ISSUE_TEMPLATE/challenge-problem.yml`, commit `05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc`.
