# PC-8716 · Exponential privacy amplification beyond the chained Bell test

**Partial Result** for [PC-008716](https://openrsi.foundation/openrsi-physics/commons/p/PC-008716/).

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

For a three-outcome CGLMP order test with loss threshold \(1/5\), a maximally entangled qutrit pair with 5% white noise passes in \(n\) independent honest rounds with probability at least \(1-e^{-n/5000}\).

With arbitrary time-ordered no-signaling device memory, the **exact maximum accepted collision mass** for a fixed Eve measurement is \(\Pr[\mathrm{Bin}(n,1/4)\le n/5]\). This includes conditioning on the entire setting string and Eve's outcome before forming the subnormalized collision sum, then averaging. The sharp smooth raw entropy rate in this formulation is \(2/5\) bits per round.

With all settings and the hash seed public, a one-bit linear hash has total variation error at most \(\sqrt M\,2^{-n/200}/2\) for Eve choosing among \(M\) measurements after seeing the transcript. In particular \(M\le 2^{n/200}\) gives exponential secrecy. There are extensions to fractional mixtures, low-dimensional responses and larger seed-dependent families.

**What remains open.** The card allows unrestricted post-transcript measurements. No bound on their number, dimension or joint measurability follows here from time ordering alone. [The proof](proof.md) gives an exact criterion for that case in Section 9. Secrecy is measured on the accepted branch with its actual probability weight.

## Reproduction

Use Python 3.10 or later. The verifier uses only the standard library, no files or network, and exact integer and rational arithmetic including the basis \(1,\sqrt3,i,i\sqrt3\).

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify_all.py
```

Compare with [verification_output.txt](verification_output.txt). [verify_all.py](verify_all.py) independently reconstructs the quantum probabilities, enumerates 1,161 normalized simple cycles, and checks all budgets through 48 rounds against a direct binomial calculation. Further checks cover a prefix dual certificate, an explicit memory example, adaptive choice, dimension, linear and polynomial hashes, and a small rectangle test. Ten deliberately invalid controls must be rejected. The general theorems and asymptotic existence statement are proved analytically in [proof.md](proof.md).

## Public record

On 2026-12-29 the live card listed the question as open. Searches of the public [Physics Commons repository](https://github.com/OpenRSI-Foundation/physics-commons) found no competing solution under [PC-8716](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-8716%22), [PC-08716](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-08716%22), [PC-008716](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-008716%22) or the title. Broader matches for [privacy amplification](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22privacy%20amplification%22) concerned other questions. This is a search of public records, with no claim about unpublished work.

