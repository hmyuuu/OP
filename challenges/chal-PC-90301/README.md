# CHAL-0005 · PC-90301

**Ready for review.** The [card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90301) attributes two different strict inclusions to the same 2010 argument. The paper only proves one of them. A 2013 paper supplies the missing three-input guarantee. The draft corrects the attribution and leaves the all-powers problem open. Nothing was posted.

Read [challenge.md](challenge.md) for the proposed correction, [sources.md](sources.md) for the source locations and [log.md](log.md) for the audit trail and duplicate check.

## Reproduce the calculations

Run from this directory with Python 3.9 or later. Only the standard library is needed.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -ISB verify_challenge.py | diff -u verification_output.txt -
~~~

An empty diff means that the output matches. The script tests a different channel for each strict inclusion. It applies the proposed mixture to a complete basis of three-qubit matrices and computes partial-transpose expectations directly. The proof that each term gives fully separable outputs is in the draft.

The default run is offline. To identify locally saved public source copies, the optional arguments are `--shard PATH` for the card's JSON shard and `--pdf-dir DIRECTORY` for the three PDFs named in [sources.md](sources.md). These checks compare snapshots by SHA-256. A changed copy calls for reading the source again. The attribution itself is established by comparing the papers and the card.
