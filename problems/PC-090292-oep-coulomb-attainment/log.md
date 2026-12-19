# Work Log — PC-90292

- **2026-12-19 11:48 UTC:** Read Physics Commons issue `#2865` (PC-90292), `doi:10.1103/RevModPhys.80.3`, `doi:10.57262/die/1356060436`, `doi:10.5802/msia.2`, and catalogue entry 074.
- **2026-12-19 11:55 UTC:** Certified strictly positive 2s–2p linear OEP splitting for $N = 3$ ($`> 0.063458`$) and $N = 4$ ($`> 0.071196`$) after catching and fixing a factor-of-2 in the core–valence direct derivative term.
- **2026-12-19 12:03 UTC:** Extended the construction to asymmetric Coulomb molecules with one large nuclear charge and fixed satellite nuclei via three temporary dipole multipliers, controlling the multiplier equation at infinity and every Coulomb singularity.
- **2026-12-19 12:08 UTC:** Proved global minimality, uniqueness modulo symmetries, and quantitative $H^1$ orbital stability (compactness of minimizing sequences); ran standalone stdlib verifier `verify_all.py` (both $N = 3, 4$ certificates passed, both $w + 1/r$ negative controls rejected).
- **2026-12-19 12:12 UTC:** Isolated `/tmp` replay passed byte-identical (`python3 -B -IS -W error verify_all.py`), GFM math rendering verified (`610/610` blocks, 0 errors), trace exported (`256` sanitized records), checksums sealed.
