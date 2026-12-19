# PC-13749: Transparent fermionic lineon from local decoherence of the Fibonacci prism model and two-way finite-depth channel obstruction

- **Problem:** [Physics Commons PC-13749](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13749)
- **Status:** Complete (`full solution`)

## Summary

Constructs an explicit 3D bosonic commuting Pauli Hamiltonian (2 qubits/cell, uniform gap) whose locally Pauli-dephased ground state hosts a transparent fermionic lineon, and proves a two-way finite-depth local channel obstruction against preparing it from pure states, arbitrary decoupled 2D layers, and fully mobile mixed factors (extending accepted partial result #3154).

## Main Results

1. **Transparent fermionic lineon via local decoherence:** Starting from a pure ground state of a 3D bosonic commuting Pauli Hamiltonian based on Shirley's Fibonacci prism model, bounded-depth local Pauli dephasing removes every remote detector (open transporter conjugation leaves the entire density matrix invariant) while preserving a nontrivial fermionic exchange sign $-I$ on the state's support.
2. **Two-way finite-depth channel obstruction:** Proves via endpoint-charge pullback through arbitrary finite-depth channel dilations that no two-way finite-depth local channel can map the decohered state to any tensor product of pure states, arbitrary decoupled 2D layers, and fully mobile mixed factors, locating the required immobile fermionic charge in an individual mixed factor (with a separate vanishing-trace-distance stability result for pure factors and layers).
3. **Scope:** Full mixed-factor obstruction is proved for exact finite-depth channels under the coherent-excitation framework; asymptotic arguments remain subject to expert review.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest
