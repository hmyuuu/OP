# PC-9991: Adversarial fault tolerance for deliberately postselected quantum circuits

- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-9991
- **Status:** Complete solution (`full solution` — deterministic polynomial-time constant-depth compiler for PostBQP circuits with a constant total coherent-fault fraction $`\epsilon > 0`$, using only $|0\rangle$ preparations, $H, Z, CZ, CCZ$, and final computational-basis measurements with polynomial-time readout predicates)
- **Verification:** `python3 -B -IS -W error verify_all.py` reproduces `verification_output.txt` byte-for-byte; `python3 -O verify_all.py` exits non-zero as designed.

## Summary of Results

1. **Affirmative constant-depth compiler (Main Theorem):** For every PostBQP circuit over any fixed finite algebraic gate library (with no lower bound on $`\Pr[E] > 0`$; or polynomial-time approximable two-qubit gates with a polynomial precision bound $b$ for $\Pr[E] \ge 2^{-b}$), a deterministic polynomial-time compiler outputs a constant-depth circuit $C'$ of size $S' = \mathrm{poly}(n)$ using only $|0\rangle$ preparations, $H, Z, CZ, CCZ$, and final computational-basis measurements, together with polynomial-time Boolean predicates $E'$ and $\mathrm{Acc}'$. For an absolute constant $`\epsilon > 0`$, every coherent adversarial fault operator (including trace-decreasing local postselection) supported on at most $\epsilon S'$ spacetime wire locations preserves the **exact fault-free compiled conditional acceptance distribution** ($\ge 3/5$ on YES, $\le 2/5$ on NO) whenever $E'$ retains nonzero probability.
2. **Three-axis path-sum coding & polynomial-time uniformity (Sections 1–5):** Expresses the circuit amplitude as a cubic-phase path sum, encodes each variable group along one axis of a 3D array using the qLTC codes of Gay & Granha Jeronimo (`arXiv:2612.29299`, `arXiv:2609.20780`), proves universal vector-valued syndrome filling via face-block inequalities, and gives a polynomial-time uniform code selection over $`\mathrm{SL}_2(\mathbb{F}_{2^j})`$ principal covers.
3. **Unrestricted positive-probability convention (Section 6):** Also proves a separate affirmative result under positivity alone when uniformly polynomial-time approximable gate descriptions are allowed on both sides.

## Files

- `proof.md` — Full compiler specification, coding/uniformity proof, coherent fault-cancellation analysis on doubled path sums, and gate-convention scope.
- `verify_all.py` — Standalone Python 3 standard-library exact-arithmetic verifier (65,536 $\mathbb{F}_4$ tensor products, 16,384 vector-position words, 65,536 depth-two output masks, 32,768 CCZ triples on a 15-bit CSS code, coherent Gaussian-integer superpositions, rare-branch bound, and an expected-rejection negative control).
- `verification_output.txt` — Verbatim stdout from `python3 -B -IS -W error verify_all.py`.
- `sources.md` — Primary literature links.
- `log.md` — Research and verification log.
- `trace/` — Sanitized run summary.
- `SHA256SUMS` — File integrity checksums.
