# PC-6218 · Quantum torque sensing

**Ready for review.** The [Physics Commons catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) gives a classical comparison for the proposed quantum revival experiment. Its first `settled` entry puts the scale of a 100 s torque uncertainty in spectral units. Ahn et al. report **$`(4.2\pm1.2)\times10^{-27}\,\mathrm{N\,m}/\sqrt{\mathrm{Hz}}`$** in the [published paper, PDF p. 3](https://engineering.purdue.edu/dpmanage/uploads/files/1.16.20%20Tongcang%20Li%20-%20Ultrasensitive%20torque%20detection%20with%20an%20optically%20levitated%20nanorotor.pdf#page=3). The catalogue’s nominal value is 10.5 times smaller. The cited preprint also contradicts it.

The correction concerns the classical baseline and the comparison of unlike units. PC-6218 still calls for an experimental demonstration of quantum orientational revivals. The audit found no duplicate report or fix.

## Files

- [challenge.md](challenge.md) contains the issue draft and proposed replacement text.
- [sources.md](sources.md) identifies the public record, PDF passages, dates and duplicate searches.
- [log.md](log.md) records the audit and source replay.
- [verify_challenge.py](verify_challenge.py) reproduces the conversions using decimal arithmetic.
- [verification_output.txt](verification_output.txt) is the captured offline run.

## Reproduce

Run from this directory with Python 3. The default mode uses transcribed values and requires no downloads or third-party packages.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B verify_challenge.py | diff -u verification_output.txt -
```

An empty diff means the run matched. The optional `--catalog FILE` mode checks the exact disputed line. The `--sources DIR` mode also checks the three PDFs and date metadata as described in [sources.md](sources.md). All three modes were tested.

Nothing was posted. The draft leaves publication and credit consent for the contributor. The AI trajectory field points to a condensed audit log. No full session export or private test material is included.
