# PC-10666 · Classical chaotic histories in the Husimi Q-based interpretation

**Partial Result** · [Live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-010666/)

A driven Bose–Hubbard dimer has bounded classical chaos and a localized 4,096-boson packet that spreads in one cycle. At least 10% of its Husimi probability reaches each of the imbalance ranges \(Z\le-1/2\) and \(Z\ge1/2\). This holds both in isolation and with bosonic probes monitoring site occupations.

There is an obstruction to constructing the proposed histories.

* For the independent Gaussian noises in Drummond's logarithmic coordinates, the endpoint total-intensity laws require asymptotic pulse strength at most 4 in the two-site normalization of the proof. At strength 64, even with arbitrary boundary feedback, one endpoint misses its required law by more than 1/20 in total variation. This applies to the next pulse after spreading.
* The positive product action with fixed mixed inputs fails a radial stationarity test at every positive strength. The proof separates its local normalization factors from the global noise Jacobian. A separate interior-density argument covers longer product-action paths for the pure preparation.

The result leaves open the trajectory comparison for a chaotic model with **compatible** histories. It establishes no necessity or sufficiency of monitoring for classical motion. The monitored example uses occupation measurements. The total-intensity test resolves fluctuations on the intrinsic Husimi scale.

[Proof and source checks](proof.md) · [Standalone verifier](verify_all.py) · [Recorded stdout](verification_output.txt)

## Reproduce

Run offline with Python 3.10 or later and its standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify_all.py
```

The verifier uses integers, rational numbers and symbolic polynomial identities. It checks the finite certificates and requires nine altered versions to fail. For an individual failing run, execute `python3 verify_all.py --negative local-product` and expect exit status 1. The continuum proofs are in the text.

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
