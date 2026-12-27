# PC-91061: Universality of the Scaled Energy Distribution for Dimension-Optimal Quantum Thermometers

Full solution to [Physics Commons PC-91061](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91061).

## Files
- `proof.md`: Complete analytic proof of uniqueness of the hot continuum minimizer $\mu_*$ and weak convergence of every asymptotically dimension-optimal sequence $\frac{1}{d}\sum_{i=1}^d \delta_{E_i/B} \Rightarrow \mu_*/\|\mu_*\|$.
- `verify_all.py`: Self-contained exact rational and symbolic verifier (single-threaded, zero external dependencies).
- `verification_output.txt`: Recorded stdout of `python3 verify_all.py`.
- `trace.jsonl`: Redacted Codex CLI session trace (`gpt-6.3-astra`).

## Reproducibility
```bash
python3 verify_all.py
```
