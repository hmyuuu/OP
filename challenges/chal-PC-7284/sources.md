# Sources for PC-7284

All checks used public material. The date of the audit was 28 December 2026 in Taipei. The corresponding UTC date was 27 December.

## What the card states

- [PC-7284 on Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7284) is a Founding problem evaluated by expert review. [The public index](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/problems/index.csv) identifies it as `PC-007284`. The [catalogue guide](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/join.txt) identifies `statement` as authoritative.
- I read the complete entry in [the site data at commit 23003b5](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/23003b5ee38d6f6cb9e6cb8c3677b1cef9a75f23/data/commons_founding.json) dated 27 December 2026. Its statement permits several $L_j$. Its penultimate sentence attributes an unconditional Schrödinger-picture guarantee to Ticozzi and Viola. The separate `settled` section refers to a single operator $M$. The challenge asks for that restriction in the statement itself. The recorded literature check was 5 December 2026. No result published after that date is needed for the counterexample.
- To reproduce the source check, read raw bytes `33322918–33331168` inclusive, counted from zero, of that commit's uncompressed JSON. The 8,251 bytes form the full card object. Its SHA-256 is `bbab578cc8c308a55a17559a79fc7d9c5ff331fc3e6edbc6b507756891c9bf22`. The SHA-256 of the parsed `statement` in UTF-8 without a trailing newline is `6007ebaab552f765ef3cd7dcbcfb08b13fba4feb8c6c703ec656be09beddf075`. The earlier live read gave the same statement digest.

## Primary papers opened

1. Francesco Ticozzi and Lorenza Viola, *Quantum Markovian Subsystems: Invariance, Attractivity, and Control*. [arXiv history](https://arxiv.org/abs/0705.1372v2) gives 9 May 2007 for v1 and 11 March 2008 for v2. IEEE Transactions on Automatic Control 53(9), 2048–2063, [October 2008, Crossref](https://api.crossref.org/works/10.1109/TAC.2008.929399). In the [v2 PDF, p. 11](https://arxiv.org/pdf/0705.1372v2#page=11), Eq. (37) has one effective jump $M-iF$. Definition 11 grants both $F$ and an arbitrary constant Hamiltonian correction. [Section III.F, p. 14](https://arxiv.org/pdf/0705.1372v2#page=14) specifies one observable before Theorem 5. The proof adjusts the skew-Hermitian part of one operator. The discussion on the same page explicitly conditions the comparison with independent errors on combining noise into a single operator. Equation numbers here follow v2.
2. A. Chia and H. M. Wiseman, *The Quantum Theory of MIMO Markovian Feedback with Diffusive Measurements*. [arXiv history](https://arxiv.org/abs/1102.3098v3) gives 15 February 2011 for v1 and 24 February 2011 for v3. [Physical Review A 84, 012120](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.84.012120), published 26 July 2011. [PDF pp. 3–4](https://arxiv.org/pdf/1102.3098v3#page=3) define the diffusive matrix $M$, its contraction constraint and Hermitian feedback operators. [Eq. (43), p. 5](https://arxiv.org/pdf/1102.3098v3#page=5) supplies both dissipators used here. Set $\hbar=1$. The symbol $M$ in this second paper is a readout matrix, distinct from the first paper's system operator.

The five-level plant and its obstruction are derived in `challenge.md`. Neither paper is cited as the source of the counterexample.

## Prior coverage

[Physics Commons issue #7461](https://github.com/OpenRSI-Foundation/physics-commons/issues/7461) was submitted 25 December and accepted 27 December 2026. I read the issue, its review thread and the [pinned solution, sections 2 and 4](https://github.com/Schuture/physics-commons-solutions/blob/e1882285cdc51837cf6c96e8ce1046d1579c26ba/swarm/PC-007284/solution.md). Its direct feedback theorem uses one port and a stricter input-output definition. Its review addresses information in auxiliary records for a different feedback law. Neither corrects the assertion about several independent couplings. See `log.md` for the search results.

The issue structure follows the [challenge form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/challenge-problem.yml). No issue was submitted.
