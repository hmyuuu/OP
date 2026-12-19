# PC-846 — Surface and Interior Obstructions to MHD Energy Stability of Magnetized Polytropic Stars

**Partial result** for [PC-846](https://github.com/OpenRSI-Foundation/physics-commons/issues/8) (Physics Commons).

## Headline result

For admissible $P = K\rho^{5/3}$ magnetized polytropic stars and smooth interior Cowling trials as in `#8`, we prove five rigorous instability results:

1. **Confined axisymmetric Grad–Shafranov equilibria:** Every nonzero completely confined axisymmetric Grad–Shafranov equilibrium with regular free functions (toroidal function locally Lipschitz, force function Lipschitz at zero) has **infinite Morse index** (infinitely many linearly independent energy-lowering smooth interior displacements), with no smallness, sign, flux topology, toroidal fraction, or stellar shape restriction.
2. **Surface collar obstruction without symmetry:** For any confined 3D equilibrium, stability forces $D^2(h + \Phi) = 0$ on the entire boundary and $`\int_{0 < d < t} |B|^2\,dx = O(t^\beta)`$ for every $`\beta < 5 + \sqrt{6}`$ whenever normal collar energy is asymptotically negligible. Where the magnetic direction approaches a continuous tangent line, collar energy must vanish faster than every power; in particular, **any nonzero continuous leading magnetic profile of finite power order on any open surface patch forces infinite index**.
3. **Interior elliptic magnetic zeros (3D, no symmetry):** A single interior magnetic zero where $DB$ has a nonreal eigenvalue forces infinite index for either exterior boundary condition.
4. **Exact unstable vacuum-extending mixed equilibria:** Constructs two exact families of vacuum-extending mixed equilibria of the $P = K\rho^{5/3}$ polytrope — one with infinite index, and one with nonzero toroidal field everywhere above the maximum surface flux (including on the neutral circle of poloidal zeros) having index $\ge c / |\tau|$ for small nonzero relative toroidal amplitude $\tau$.
5. **Open 3D instability neighborhood:** Extends the vacuum mixed-field instability via disjoint angular-sector trials to an open neighborhood in local $L^2(B) \times C^2(\rho)$ without assuming axial symmetry.

General confined 3D equilibria (without regular single-valued GS functions) and strong mixed vacuum equilibria without an elliptic null remain open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies exact algebra and compact profile bounds (material expansion, weighted divergence, planar trace identity, $\beta = 9/2$ and $\beta = 6$ twice-trace upper bounds `-841/640` and `-721/640`, traceless $3\times 3$ null identities, GS force/lifted flux/harmonic/sector trials, Wronskian & scaling), and rejects **5 negative controls**.

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`188` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
