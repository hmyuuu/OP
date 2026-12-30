# PC-8716 · Exponential privacy amplification beyond the chained Bell test

**Partial Result** for [PC-008716](https://openrsi.foundation/openrsi-physics/commons/p/PC-008716/).

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

For a three-outcome CGLMP order test with loss threshold \(1/5\), a maximally entangled qutrit pair with 5% white noise passes in \(n\) independent honest rounds with probability at least \(1-e^{-n/5000}\).

With arbitrary time-ordered no-signaling device memory, the **exact maximum accepted collision mass** for a fixed Eve measurement is \(\Pr[\mathrm{Bin}(n,1/4)\le n/5]\). This includes conditioning on the entire setting string and Eve's outcome before forming the subnormalized collision sum, then averaging. The sharp smooth raw entropy rate in this formulation is \(2/5\) bits per round.

With all settings and the hash seed public, a one-bit linear hash has total variation error at most \(\sqrt M\,2^{-n/200}/2\) for Eve choosing among \(M\) measurements after seeing the transcript. In particular \(M\le 2^{n/200}\) gives exponential secrecy. There are extensions to fractional mixtures, low-dimensional responses and larger seed-dependent families.

**Unrestricted Eve — protocol is NOT exponentially secure (revision addressing issue #13904 review).** Against an unrestricted post-transcript no-signaling Eve (with no bound on measurement cardinality, dimension, or joint measurability), this specific protocol is **not** exponentially secure: as pointed out in review (cf. `arXiv:1211.1125` and `arXiv:1601.07833`), a valid one-round TONS memory attack on the honest 5%-noise product box (shifting probability \(\pm 1/180\) between two Alice letters at Bob letter \(0\) in round \(i\) across all four settings, chosen from earlier Alice outputs to bias the hash bit) achieves total variation secrecy error \(\Omega(1/n)\) while preserving all prefix constraints and the honest marginal (see [proof.md, §9](proof.md)). Accordingly, the positive theorems here establish exact fixed-measurement accepted collision mass / smooth raw entropy (`2/5` bits/round), exponential privacy amplification **strictly within bounded post-transcript measurement families** (bounded routing weight \(M\), linear response dimension \(R_0\), or seed-routing parameters \((B, G)\)), and the exponential rank barrier \(\operatorname{rank} H \ge 4\Delta^2 / D(n,l)\) that any unrestricted attack must cross. Whether *some other* non-chained Bell protocol achieves exponential security against unrestricted TONS Eve remains open. Secrecy is measured on the accepted branch with its actual probability weight.

## Reproduction

Use Python 3.10 or later. The verifier uses only the standard library, no files or network, and exact integer and rational arithmetic including the basis \(1,\sqrt3,i,i\sqrt3\).

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify_all.py
```

Compare with [verification_output.txt](verification_output.txt). [verify_all.py](verify_all.py) independently reconstructs the quantum probabilities, enumerates 1,161 normalized simple cycles, and checks all budgets through 48 rounds against a direct binomial calculation. Further checks cover a prefix dual certificate, an explicit memory example, adaptive choice, dimension, linear and polynomial hashes, and a small rectangle test. Ten deliberately invalid controls must be rejected. The general theorems and asymptotic existence statement are proved analytically in [proof.md](proof.md).

## Public record

On 2026-12-29 the live card listed the question as open. Searches of the public [Physics Commons repository](https://github.com/OpenRSI-Foundation/physics-commons) found no competing solution under [PC-8716](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-8716%22), [PC-08716](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-08716%22), [PC-008716](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-008716%22) or the title. Broader matches for [privacy amplification](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22privacy%20amplification%22) concerned other questions. This is a search of public records, with no claim about unpublished work.

