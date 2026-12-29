# Proposal #13754 · Full Solution

**Yes. The minimum is $f_{\mathrm{GBS}}(13)=6$.** An indistinguishable six-set is

$$
\{(0,0),(1,0),(0,1),(1,3),(4,11),(8,2)\}.
$$

This is representative 6 in the proposal's zero-based list. The proof turns the required zero overlaps into a vanishing quadratic form on fourth-degree monomials. An integer certificate proves that the form is positive definite, forcing the probe to be zero. The missing-direction argument covers every set of at most five labels.

## Verify

Run from this directory with Python 3.8 or newer. The verifier uses only the standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify_all.py
```

Success ends with `VERIFIED f_GBS(13) = 6`. The five `REJECT` lines are expected negative controls.

- [proof.md](proof.md) gives the proof and the table conventions.
- [verify_all.py](verify_all.py) includes all nine integer tables, checks the matrix in two ways and verifies 140 strictly positive leading minors after the error deduction.
- [verification_output.txt](verification_output.txt) records the exact stdout.

The proposal's `--check` mode for six accepts a specific rational polynomial identity. This solution uses a different exact certificate, verified by the standalone program above. To repeat the optional comparison of all 60 representatives with the proposal's original list, run the following with its checker alongside these files.

```sh
python3 verify_proposal.py --list | python3 verify_all.py --compare-list
```

## Contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
