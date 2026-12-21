# PC-2258 — Local energy splittings, basin weights and a test of independence

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2258) · Statistical physics · Partial result

## What the catalog shows

In the published three-dimensional KA2 double-well catalog at $N=1200$, the coldest preparation ($T_f=0.488$) has 131 screened pairs in the $10^{-3}$ window across 81 of 1,024 glasses. The $10^{-4}$ window has 15 pairs across 11 glasses. [Part I of the proof](proof.md) reports primary and strict counts, densities and binomial sensitivity calculations at all four preparation temperatures.

**The physical splitting counts and loop bounds assume correct identification of distinct minima and connecting saddles and an absolute error of at most $10^{-5}$ in each signed total energy difference.** Agreement between CSV fields cannot establish that accuracy or certify the paths.

The odds and relative-entropy bounds test **energy-only probabilities** $`P_i\propto\exp(-U_i/T)`$ on the recorded minima against independent-coordinate fits in which each tested transition changes exactly one coordinate. The fitted states identify the recorded minima injectively. The catalog-wide calculation additionally assumes **at most $10^{-5}$ error per vertex relative to a common additive shift within each glass**. No independent numerical error certificate or basin-free-energy control is available for this catalog. These results give no unconditional physical splitting counts or bounds on actual basin populations.

* At $W=T=0.1$ and log-odds tolerance $\delta=0.02$, glass 1005 at $T_f=0.488$ forces at least 16 states in one coordinate. Glass 477 at $T_f=0.509$ yields the same bound at $W=T=0.4$, $\delta=0.05$. Before both graph tests we remove both IDs in every within-glass pair whose reported energies differ by less than $10^{-4}$, checking all IDs from either file.
* At $T=0.1$, the strict square in glass 119 at $T_f=0.488$ forces worst-edge log-odds error above 1.55 and forward relative entropy above 0.2 nat for binary product fits **conditional on those four minima**.
* The catalog-wide bounds use vertex-disjoint squares from the $W=0.4$ graph, with probabilities normalized over **all** recorded IDs per glass, including excluded vertices. They apply to fits that factor on each selected square, including independent models with at most three states per coordinate and one-coordinate transitions. At $T_f=0.488$ the mean lower bounds are 0.00016545 nat at $T=0.1$ and 0.00003606 nat at $T=0.4$. The averages include glasses with zero contribution.

## Separate result for a pinned model

Part II proves a no-gap theorem for a randomly pinned, core-regularized polydisperse model. For $`0<x\le4\times10^{-5}`$ with $Vx\to\infty$, at least $cVx$ distinct elementary neighbors have splittings in $(0,x]$ and barriers above 0.325 with probability tending to one. For the selected single-particle chambers, explicit basin integral estimates give the leading low-temperature Shannon entropy. A binary model using the actual splittings reproduces that term. The thermodynamic splitting law and entropy bend of the unpinned liquid remain open.

## Reproduce from the eight original CSVs

Download F. C. Mocanu’s [dataset2.zip](https://zenodo.org/records/7117711/files/dataset2.zip) from [Zenodo record 7117711](https://zenodo.org/records/7117711). The 29,656,635-byte archive is distributed separately through Zenodo. Its SHA-256 is `6ffe2b2c8086cbe83daac4d40316976f4e1115eccff0366a55427bfeb284c18d`.

From the directory containing [verify_all.py](verify_all.py), use Python 3.9 or newer with the standard library. The verifier reads the ZIP directly.

```sh
mkdir -p raw
curl --fail --location --continue-at - --output raw/dataset2.zip https://zenodo.org/records/7117711/files/dataset2.zip
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py --raw-zip raw/dataset2.zip > replay.txt
cmp verification_output.txt replay.txt
```

The same command without `--raw-zip raw/dataset2.zip` finds `dataset2.zip` beside the script or in its `raw/` subdirectory. The older `--archive PATH` spelling still works. Missing data, a digest mismatch or an optimized Python run stops verification. The expected tables in the code serve only as cross-checks. The verifier calculates the screened counts, graph witnesses and catalog scores from CSV rows. [Mocanu et al., Table I](https://doi.org/10.1063/5.0128820) supplies the numbers of prepared glasses, including those with no surviving row.

[verification_output.txt](verification_output.txt) records the digest, all eight filenames and row counts, the two screens at three windows, all-ID exclusions, graph statistics, witness energies and cycles, and both catalog probes. It also records the additive-rectangle negative control and the pinned-model interval checks. See [proof.md](proof.md) for the assumptions, numerical bounds, analytic arguments and primary references.
