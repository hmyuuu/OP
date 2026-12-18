> **Superseded historical draft.** Kept for the work log only; see [../README.md](../README.md) and [../proof.md](../proof.md) for the verified final results.

# PC-11808: fewer orthonormal bases for exact weighted projective 2-designs in d = 20, 21, 33

Problem: [Physics Commons PC-11808](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11808),
"Minimum number of orthonormal bases in an exact weighted projective 2-design".
For d with neither d nor d+1 a prime power, find the least number m(d) of orthonormal bases of C^d,
with basis probabilities p_a > 0 and sum_a p_a = 1, such that

    sum_{a,j} (p_a/d) P_aj (x) P_aj = 2 Pi_sym / (d(d+1)).

## Result: new upper bounds on m(d)

| d | known lower bound | best earlier upper bound | source of that bound | new upper bound | map f: Z_d -> B |
|---|---|---|---|---|---|
| 20 | 21 | 33 | A. Scott, computer search, reported in McConnell-Gross (2008), table (7) | **32** | Z20 -> F31, f(x+2) = 15 f(x) |
| 21 | 22 | 38 | same | **32** | Z21 -> Z31, f(-x) = f(x) |
| 33 | 34 | 68 | Roy-Scott (2007), Prop. 4.4 and the table after it | **62** | Z33 -> F61, f(x+11) = 47 f(x) |

For these three d the other known constructions give more bases: the 2p+1 construction of Physics Commons
issue #2999 (Q. Qian, proof.md Sec. 3) gives 47, 47 and 75; McConnell-Gross Theorem 6 gives 58, 47 and 75.

The lower bound m(d) >= d+1 is Roy-Scott Theorem 3.3 (equality only for a complete set of mutually unbiased
bases). This work does not improve any lower bound and does not determine any exact minimum.

Additional explicit designs that are NOT improvements: the same method gives 80 bases for d = 34
(Z34 -> F79, f(x+17) = -f(x)) and 98 bases for d = 38 (Z38 -> F97, f(x+19) = -f(x)). Issue #2999 already gives
75 (d = 34) and 83 (d = 38). The independent review of this work noted that the #2999 construction also works with
p = d-1 when d-1 is an odd prime, which gives 75 at d = 38 (checked here with `check_qian.py`; credit to that review).

Explicit maps. Values f(0), f(1), ... are residues mod q (mod 31 for d = 21).

- d = 20, q = 31: f(2k) = 15^k, f(2k+1) = 11 * 15^k (mod 31), k = 0..9. (15 has order 10 mod 31.)
  `1, 11, 15, 10, 8, 26, 27, 18, 2, 22, 30, 20, 16, 21, 23, 5, 4, 13, 29, 9`
- d = 21, B = Z_31, f(-x) = f(x):
  `0, 22, 12, 8, 25, 7, 30, 18, 23, 16, 19, 19, 16, 23, 18, 30, 7, 25, 8, 12, 22`
- d = 33, q = 61: f(eps + 11 j) = c_eps * 47^j (47 has order 3 mod 61), with c_0..c_10 =
  `1, 2, 24, 54, 50, 6, 34, 48, 21, 4, 45`
- (d = 34, q = 79: f(eps + 17 j) = c_eps (-1)^j, c_0..c_16 = `1, 3, 9, 27, 2, 6, 18, 38, 8, 68, 33, 28, 31, 17, 45, 44, 10`)
- (d = 38, q = 97: f(eps + 19 j) = c_eps (-1)^j, c_0..c_18 = `1, 5, 25, 28, 43, 21, 8, 40, 7, 34, 70, 36, 65, 49, 51, 88, 71, 2, 44`)

Each map f: Z_d -> B is differentially 1-uniform (d1u): for every a != 0 the map x -> f(x+a) - f(x) is
injective. By Roy-Scott Theorem 4.2 this gives a weighted 2-design of n + 1 orthonormal bases, n = |B|:

- basis 0: the standard basis, probability 1/(d+1);
- basis beta (one for each character beta of B): vectors v_{beta,alpha}(x) = alpha(x) beta(f(x)) / sqrt(d),
  alpha running over the characters of Z_d; probability d/((d+1) n) for each basis
  (so each vector has weight 1/((d+1) n)).

The n + 1 bases are pairwise distinct for these maps (the independent review checked this), so m(d) <= n + 1.

## Why the construction works

Fourier-family lemma. Let A be a finite abelian group of order d and F_A its normalized Fourier matrix.
Take the standard basis with probability p_0 and the bases D_i F_A (i = 1..s, D_i = diag(phi_i), |phi_i(x)| = 1)
with probabilities p_i > 0. Let M be d times the second-moment operator sum_{a,j} (p_a/d) P_aj (x) P_aj.
In the standard basis,

    M[xy, x'y'] = p_0 [x=y=x'=y'] + (1/d) [x+y = x'+y'] sum_i p_i phi_i(x) phi_i(y) conj(phi_i(x') phi_i(y')).

d times the target 2 Pi_sym/(d(d+1)) has entries ([x=x'][y=y'] + [x=y'][y=x'])/(d+1).
The entry (xy, xy) with x != y gives sum_i p_i = d/(d+1). The entry (xx, xx) then gives p_0 = 1/(d+1).
The remaining entries with x+y = x'+y' and {x,y} != {x',y'} are x' = x+a, y = u+a, y' = u with a != 0, x != u.
They vanish if and only if

    sum_i p_i psi_i(x) conj(psi_i(u)) = 0,   psi_i(x) = phi_i(x+a) conj(phi_i(x))

(up to complex conjugation of the entry). So the design condition holds if and only if
p_0 = 1/(d+1), sum_i p_i = d/(d+1), and for each a != 0 the d vectors (sqrt(p_i) psi_i(x))_i are pairwise
orthogonal. The two weight conditions are needed: orthogonality alone is not enough.

Roy-Scott case. Take phi_beta = beta o f for all n characters beta of B, each with p_beta = d/((d+1) n).
Then sum_beta beta(t) = n [t = 0], so the condition becomes D_a f(u) != D_a f(x) for x != u, i.e. f is d1u.

Cyclotomic maps (structure of the d = 20, 33 maps). Let h >= 2, K = <e> <= Z_d of order h, h | q-1,
zeta in F_q^* of order h, and f(eps + j e) = c_eps zeta^j (0 <= eps < e = d/h, c_eps in F_q^*). Then
f(x+a) - f(x) = lambda_{eps,a} zeta^j with lambda_{eps,a} = c_{eps'} zeta^{j'} - c_eps, where
eps + a = eps' + j' e (mod d). Because h >= 2, a value lambda = 0 would repeat 0 h times. So f is d1u if and only if,
for each a != 0, the e numbers lambda_{eps,a} are nonzero and lie in distinct cosets of <zeta> in F_q^*.
The form f(x+e) = zeta f(x) alone does not make f d1u; the coset condition must be checked.
The case h = d is Roy-Scott Prop. 4.4 (f(j) = y^j, y of order d); h = d = q - 1 is their Prop. 4.3.
I did not find the cases 2 <= h < d in the sources below.

## Checks

    python3 -m venv .venv && .venv/bin/pip install numpy scipy python-sat jax
    .venv/bin/python verify.py submission/d20_F31_cyclotomic.json   # and the other files in submission/
    .venv/bin/python sidon_check.py submission/*.json
    .venv/bin/python check_qian.py 38 37                             # the #2999 construction, (d, p)

- `verify.py`: (1) exact integer check that f is d1u; (2) numerical construction of all n+1 bases and of the full
  d^2 x d^2 moment matrix. Max entry residual about 1e-17, unitarity error below 4e-15, `"valid": true` for every file.
- `sidon_check.py`: second exact check. The graph of f is a Sidon set in Z_d x B (all ordered differences distinct).
- Output of both is in `check_output.txt`. The checkers also accept a 21-basis design for d = 14
  (`d14_Z20.json`, found here by local search; it matches Scott's bound C(14) <= 20, not his explicit map).
  Negative control: `controls/d14_Z20_one_value_changed.json` (f(0) changed) is rejected by both
  (d1u false, residual 4.8e-3; Sidon false).

## Searches and negative results (restricted families only)

- Cyclotomic family (all characters of F_q, cyclic domain Z_d, h >= 2). Complete searches with no solution
  (`runs/cyclo_complete.txt`; prime q with `cyclo.c`, prime-power q with `cyclo.py`):
  d = 20: (q, h) = (23,2), (25,2), (25,4), (27,2), (29,2), (29,4). d = 21: (25,3), (29,7), (31,3).
  For d = 21 and q = 23, 27, 32, gcd(21, q-1) = 1, so no h >= 2 exists.
  So the least q + 1 in this family (h >= 2) is 32 for d = 20 and 38 for d = 21 (q = 37, h = 3).
  The case h = 1 is not part of this family and was not searched. The 32-basis d = 21 map is outside the family.
- Maps with one of three symmetry types, cyclic B = Z_n, n <= 30 (`sym_sweep.py`, SAT solver outcomes):
  f(ux) = m f(x) (u != 1, one u per cyclic subgroup <u>); f(x+v) = m f(x) (m != 1); f(x+v) = f(x) + w.
  The general form f(ux+v) = m f(x) + w with u != 1 or m != 1 and nonzero shifts was not searched.
  d = 20: 391 UNSAT and 5 unknown at 120 s (`runs/sym_d20.jsonl`; the unknowns are f(x+10) = -f(x) into
  Z21, Z23, Z25, Z27, Z29). A rerun with a 1200 s limit (`runs/long_sat/`) gave Z21 UNSAT (240 s);
  Z25 and Z27 are still unknown; Z23 and Z29 were not rerun.
  d = 21: 351 UNSAT, 11 unknown (`runs/sym_d21.jsonl`).
- Exact search (`d1u_exact.c`, complete depth-first search for d1u maps):
  no d1u map from Z2 x Z10 into Z21 (UNSAT, 7.3e8 nodes). RESULTS FOR Z20 -> Z21, Z20 -> Z22, Z2 x Z10 -> Z22: PENDING.
  The program reproduces Scott's result that no d1u map from Z14 into an abelian group of order < 20 exists
  (all 11 groups of orders 14-19, all UNSAT, `runs/exact14/`; the second review got the same node counts).
- These are statements about d1u maps (Roy-Scott construction) only. They give no lower bound on m(d).
  There was no general exclusion of non-cyclic targets.

## What is not claimed

- No new lower bound. m(d) >= d+1 is known and not improved. m(20) >= 22 would be equivalent to the
  nonexistence of a complete set of 21 MUBs in C^20 (Roy-Scott Theorem 3.3).
- No improvement for d = 34, 38 (see above) or d = 14 (21 bases, Scott; #3041 shows 21 is the minimum for d = 14
  inside two six-parameter Fourier families).

## Earlier Physics Commons submissions on PC-11808

- [#2999](https://github.com/OpenRSI-Foundation/physics-commons/issues/2999), Q. Qian: rigidity at d+2 bases;
  Sec. 3 of its proof gives the 2p+1 construction used in the comparisons above.
- [#3041](https://github.com/OpenRSI-Foundation/physics-commons/issues/3041): commuting-orbit obstruction; minimum 21 for d = 14
  in two Fourier families.
The maps here were found independently, before I knew of these issues. They were opened during this work.

## Sources (all opened)

- A. Roy, A. J. Scott, "Weighted complex projective 2-designs from bases: optimal state determination by
  orthogonal measurements", J. Math. Phys. 48, 072110 (2007), https://arxiv.org/abs/quant-ph/0703025
  (arXiv numbering: Theorem 3.3, Theorem 4.2, Props. 4.3-4.5, table of bounds for d <= 50).
- G. McConnell, D. Gross, "Efficient 2-designs from bases exist", Quantum Inf. Comput. 8 (2008),
  https://arxiv.org/abs/0710.1502 (arXiv numbering: Theorems 4-6, table (7); Theorems 2 and 4 in the journal version).
- D. McNulty, S. Weigert, "Mutually unbiased bases in composite dimensions - a review", Quantum (2026),
  https://arxiv.org/abs/2410.23997 (Sec. 4.1 and 9.8).
- A. Roy, "Optimal complex projective designs" (slides, 2009),
  https://webspace.maths.qmul.ac.uk/p.j.cameron/csgnotes/OptimalComplexDesigns.pdf
- T. Etzion, "Sidon sequences and doubly periodic two-dimensional synchronization patterns",
  https://arxiv.org/abs/1102.2986 (no tables of these maps).
- J. Jasper, D. G. Mixon, "Nearly tight weighted 2-designs in complex projective spaces of every dimension",
  https://arxiv.org/abs/2501.14938 (bounds the number of points of weighted 2-designs; its tabulated constructions
  give no partition into orthonormal bases here).
- Physics Commons issues #2999 and #3041 (links above).

## Files

- `submission/`: the maps (JSON). `check_output.txt`: checker output. `controls/`: negative control.
- `design.py`, `verify.py`, `sidon_check.py`: checkers. `check_qian.py`: check of the #2999 construction.
  `test_rs.py`: Roy-Scott d+2 designs for d = 4, 6, 10, 12.
- `cyclo.py`, `cyclo.c`, `table.py`: cyclotomic search (h >= 2) and the comparison table.
- `d1u_exact.c`: exact search. `d1u_sat.py`, `run_sat.py`, `d1u_sym.py`, `sym_sweep.py`: SAT searches.
  `d1u_ls.c`, `sweep_ls.py`: local search. `search_fourier.py`: numerical search (failed for d = 14).
- `sparse_weights.py`, `sparse_scan.py`, `structured_T.py`, `structured_milp.py`: unequal-weight experiments
  (numerical MILP; see log.md step 16 for an exact correction).
- `runs/`: raw outputs (`exact/`, `exact14/`: exact searches; `cyclo_complete.txt`: cyclotomic searches;
  `long_sat/`: 1200 s SAT reruns). `log.md`: work log, including the corrections from the two
  independent reviews (steps 16 and 18).
