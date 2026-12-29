# Staged Solution for OP-0060 (Issue #12053): Second-order detuning-robust NOT gates — single-axis optimum, near-planar optimality, and $T > 3\pi$

**Status:** Pre-staged **Partial Result** awaiting Physics Commons `PC-` number assignment on [#12053](https://github.com/OpenRSI-Foundation/physics-commons/issues/12053).

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Summary
- **Theorem 1 (single-axis optimum, no symmetry assumption):** Proves $T \ge T_* = 13.4514573048\ldots$ for all measurable single-axis drives $|\Omega_x| \le 1$ (closing Zeng–Barnes's mirror-symmetry assumption).
- **Theorem 2 (near-planar phase control):** Proves strict local optimality of the known pulse (modulo constant phase) under arbitrary small $L^1$ two-component phase-controlled drive perturbations.
- **Theorem 3 (global lower bound):** Raises the global lower bound for arbitrary phase-controlled pulses from $2\pi$ to $T > 3\pi$ ($9.4247\ldots < T_{\min} \le 13.4514\ldots$).
- Replayed independently with Python 3 standard library only (`28 checks, 0 failed, ALL CHECKS PASSED`).

## Trace
Redacted Claude Code (`claude-opus-5-5`, high reasoning) trace: `trace.jsonl` (~36 min active AI working time).
