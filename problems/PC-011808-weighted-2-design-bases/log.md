# Work log: PC-11808 (minimum number of orthonormal bases in an exact weighted projective 2-design)

Date started: 2026-12-18.

## Problem

Let d >= 2 with neither d nor d+1 a prime power. Choose m orthonormal bases of C^d and
probabilities p_a. Require sum_{a,j} (p_a/d) P_aj (x) P_aj = 2 Pi_sym / (d(d+1)).
Find the least m as a function of d. First such d: 14, 20, 21, 33, 34, 35, 38, 39, 44, 45, ...

## Sources read

- Roy, Scott, J. Math. Phys. 48, 072110 (2007), arXiv:quant-ph/0703025 (abstract page).
  Theorem: a differentially 1-uniform (d1u) map f: A -> B of finite abelian groups gives
  a weighted 2-design of |B|+1 bases in dimension |A|. Gives d+2 bases when d+1 is a prime power.
- McConnell, Gross, arXiv:0710.1502 (full text read). C(d) = least |B| with a d1u map Z/dZ -> B.
  Systematic bounds C(14) <= 39, C(20) <= 57, C(21) <= 46. Computer search by A. Scott
  (private communication, reported there): C(14) <= 20, C(20) <= 32, C(21) <= 37.
  Scott: no d1u map from Z/14Z into any abelian group of order < 20.
  So the best known bases counts are m(14) <= 21, m(20) <= 33, m(21) <= 38.
- McNulty, Weigert, "Mutually unbiased bases in composite dimensions - a review",
  arXiv:2410.23997v2 (Quantum 2026). Sec. 4.1, p. 25: for d != p^n - 1 the minimum is
  "not known explicitly"; cites the O(d) bounds of [279] = McConnell-Gross.
- P. J. Cameron, slides "Optimal complex designs" (QMUL). States the conjecture
  m(d) >= d+2 if d is not a prime power. (Its corollary slide says "d-1 is a prime power";
  its own example f(j) = y^j into F_{d+1} shows the intended condition is d+1.)

## Lower bound

m >= d+1 (Delsarte et al.), with equality iff a complete set of MUBs exists.

## Log

### 2026-12-18, step 1: checker
- design.py: builds sum_a (p_a/d) sum_j P_aj (x) P_aj and compares with 2 Pi_sym/(d(d+1)).
- test_rs.py: Roy-Scott f(j) = y^j into F_{d+1} for d = 4, 6, 10, 12 gives d+2 bases;
  max residual about 1e-16 in all four. Checker confirmed.

### Step 2: reduction for the "Fourier family"
Bases: standard basis (prob p_0) plus D_i F_A (i = 1..s), F_A the Fourier matrix of an abelian
group A of order d, D_i = diag(phi_i). In the standard basis,
  M[xy, x'y'] = p_0 [x=y=x'=y'] + (1/d) [x+y = x'+y'] sum_i p_i phi_i(x) phi_i(y) conj(phi_i(x') phi_i(y')).
Target: ([x=x'][y=y'] + [x=y'][y=x'])/(d+1). So p_0 = 1/(d+1), sum p_i = d/(d+1), and for
every a != 0 and x != u: sum_i p_i psi_i(x) conj(psi_i(u)) = 0, psi_i(x) = phi_i(x+a) conj(phi_i(x)).
So, for each a != 0, the d vectors psi(x) in C^s are orthogonal: s >= d inside this family.
If phi_i = beta_i o f with beta_i the characters of B, the condition is exactly: f is d1u.

### Step 3: numerical search in the Fourier family (search_fourier.py, JAX + L-BFGS)
- d=6: s=6 -> loss 4.12 in all 20 restarts (no complete MUB set; expected). s=7 -> loss 1e-29
  in all restarts; full design residual 7.6e-17; weights equal (Roy-Scott type).
- d=14, s=15..20, 30 restarts each: best losses 40.0, 32.4, 27.2, 22.5, 8.8, 15.8.
  It fails even at s=20, where a solution is known. Gradient norm about 5e-7 at loss 16:
  true local minima. Conclusion: random-start numerics cannot find these isolated algebraic
  solutions. Not evidence of non-existence.

### Step 4: SAT search for d1u maps (d1u_sat.py, CaDiCaL via python-sat)
Encoding: X[x,b] (f(x)=b), Y[a,x,c] <- X[x,b] & X[x+a,b+c]; at most one x per (a,c);
f(0)=0; one a per pair {a,-a}. Equivalent: graph of f is a Sidon set in A x B.
Necessary condition used to skip groups: if A has an involution a, then
x -> f(x+a)-f(x) is injective into B minus its 2-torsion, so |B| - |B[2]| >= |A|.
- Checks: Z6->Z7 SAT, Z6->Z6 UNSAT, Z10->Z11 SAT, Z14->Z20 SAT in 8 s.
- CaDiCaL ignores the interrupt timer (a Z14->Z2xZ10 run ran past 600 s; stopped).
  run_sat.py now runs each instance in its own process with a hard timeout.
- SAT sweeps (300 s per instance) gave UNKNOWN for |B| = 21, 22, 23 with A = Z20, Z2xZ10, Z21.
  Stopped them to free CPUs for local search.

### Step 5: local search (d1u_ls.c, min-conflicts + tabu, cost = colliding pairs)
- Finds Z6->Z7 and Z10->Z11 at once, and Z14->Z20 in 0.5-1.7 s.
- verify.py (exact d1u check + full design residual): Z14->Z20 map gives 21 bases,
  residual 1.4e-17. A map with one entry changed: d1u false, residual 4.8e-3.
- Sweep d=20 (A = Z20 and Z2xZ10) and d=21 (A = Z21), 2 seeds x 20 s per group B:
  |B| = 21, 22, 23 stay at 38-70 collisions. (Continuing to larger |B|.)

### Step 6: sparse weights on a larger group B
Lemma: with phases phi_beta = beta o f (beta in dual of B) and weights p_beta >= 0, the
Fourier-family condition is: g(t) = sum_beta p_beta beta(t) = 0 for all t in
T = {D_a f(u) - D_a f(x) : a != 0, u != x}, and g(0) = d/(d+1). This forces 0 not in T, so
f must still be d1u into B. But the weights need not be uniform: any vertex of the polytope
{p >= 0, sum p = 1, g = 0 on T} gives (support + 1) bases, and support <= |T| + 1.
Kneser-type remark (my own argument, d = 14; INCOMPLETE, see step 18): if |S - S| <= 19 for |S| = 14 then S lies in a
coset of a subgroup H with 14 <= |H| <= 19 and S - S = H. So |T u {0}| <= 19 would force
f to be (affinely equivalent to) a d1u map into a group of order <= 19, which Scott excludes.
So the vertex-count bound cannot beat 20 here. But the true minimum support can be below the
vertex bound, so I test it with a MILP (sparse_weights.py, HiGHS).
- Z14->Z20 map: |T| = 19, minimum support 20 (uniform weights). As expected.
- Random d1u maps Z14 -> B, |B| = 21..40 (3 seeds each, sparse_scan.py): T = B \ {0} in every
  case, so the weights are forced uniform (support = |B|). No gain.
- Structured maps (order-14 subgroup H of F_q^* included in F_q): T misses some cosets for
  q = 239, 281, 337, 379 (|T| = 182/238, 252/280, ...). MILP (240 s) too weak: best support 175
  (q=239), dual bound 6. Not pursued further.

### Step 7: local search calibration
- d=20 into Z32 and Z4xZ8, 240 s CPU per seed: best 5-8 collisions, never 0.
  So plain local search cannot reproduce Scott's |B| = 32; it is too weak to beat it.

### Step 8: symmetric SAT (d1u_sym.py, sym_sweep.py)
Impose f(u x + v) = m f(x) + w on f: Z_d -> Z_n (u unit mod d, m unit mod n).
Then D_{ua} f(ux+v) = m D_a f(x), so only one shift per orbit of a -> ua, a -> -a is needed.
Tests: x^2 on Z7 (u=2, m=4) SAT; Welch Z6->Z7 (f(x+1)=3f(x)) SAT; Z10->Z11 SAT.
d=14, n = 15..20: all 84 symmetric instances UNSAT in seconds (consistent with Scott).
Results (120 s hard limit per instance):
- d=20, cyclic B, n = 21..32: 486 instances. SAT only at n = 31 (9 instances), e.g.
  f(x+2) = 15 f(x) mod 31, and f(x+10) = -f(x) mod 31. Five instances (n = 21, 23, 25, 27, 29
  with f(x+10) = -f(x)) timed out.
- d=21, n = 21..37: 617 instances. SAT at n = 31 (f(-x) = f(x)), 32, 35, 36, 37.
- NEW: Z20 -> Z31 and Z21 -> Z31 d1u maps. verify.py: valid, 32 bases each, residual ~1e-17.
  Previous best (Scott, via McConnell-Gross 2007): 33 bases (d=20), 38 bases (d=21).
  Files: submission/d20_Z31_antiperiodic.json, submission/d20_Z31_v2.json, submission/d21_Z31_even.json.

### Step 9: cyclotomic structure (cyclo.py)
Observation from the d=20 solution: f(x+2) = m f(x), m of order 10 in F_31^*, i.e. f is a
geometric progression on each coset of <2>. General form: K = <e> <= Z_d of order h, h | q-1,
zeta in F_q^* of order h; f(eps + j e) = c_eps zeta^j. Then
  f(x+a) - f(x) = lambda_{eps,a} zeta^j,  lambda_{eps,a} = c_{eps'} zeta^{j'} - c_eps
  (eps + a = eps' + j' e mod d). So f is d1u iff for each a != 0 the e numbers lambda_{eps,a}
  are nonzero and lie in distinct cosets of <zeta>. h = d is the subgroup-inclusion map;
  h = d = q-1 is Roy-Scott's y^j. Backtracking with c_0 = 1 (scaling by F_q^* is an
  automorphism of (F_q,+)) is a complete search inside this structure.
Tests: Welch d=6, q=7 found; d=20, q=31, h=10 and h=5 found; d=14, q=17 and 19, h=2: none
(complete; consistent with Scott).
Complete searches, all with no solution:
  d=20: (q,h) = (23,2), (25,2), (25,4), (27,2), (29,2), (29,4).
  d=21: (q,h) = (25,3), (29,7).
So inside this structure 32 bases is optimal for d=20 and d=21.
- Closed form of the d=20 map (scaled by 2^{-1}): f(2k) = 15^k, f(2k+1) = 11*15^k mod 31
  (15 has order 10 mod 31). submission/d20_F31_cyclotomic.json; verify.py valid, residual 1.1e-17.
- d=21, q=31, h=3: complete search, no cyclotomic map. The d=21 map is the SAT "even" map
  (f(-x) = f(x)), not cyclotomic.
- check_output.txt written (verify.py on all solution files).

### Step 10: table for larger d
table.py: for each d (neither d nor d+1 a prime power), compare
  MG = McConnell-Gross Theorem 6 bound with C(q) from their Theorem 4 (q >= d-1), bases = MG + 1;
  inclusion = smallest prime power q with d | q-1 (subgroup of F_q^* included in F_q), bases = q + 1;
  cyclotomic = smallest q found by the complete cyclotomic search (h >= 2).
- First run (Python, 60 s per instance): d=14 -> 24 (not better than Scott's 21), d=20 -> 32,
  d=21 -> 38 (the SAT even map gives 32). d=33: q=37 none (complete); q=43,49,61,64 timed out.
  Stopped this run (too slow).
- cyclo.c: C port of the same backtracking (prime q). Matches Python exactly
  (e.g. d=20, q=29, h=2: 92,120,533 nodes, none, in both; 3.6 s in C vs 64.6 s in Python).
- Second run: table.py 33 60 with C for prime q, Python for prime powers, 120 s per instance.
- d=21, even maps f(-x) = f(x) into Z_27, Z_28, Z_29, Z_30: SAT UNKNOWN after 1200 s each.
- Table (C): d=33 -> cyclotomic q=61, h=3: 62 bases (MG 75, inclusion 68).
- d=20, f(x+10) = -f(x): into Z21 UNSAT (240 s); into Z25, Z27 UNKNOWN after 1200 s.
- Table run switched to one process per d (d = 34..57), 60 s per (q, h) instance, 6 in parallel.
- (Note on step 2: the displayed M there is d times the second-moment operator; the target is then
  ([x=x'][y=y'] + [x=y'][y=x'])/(d+1). README states this explicitly.)

### Step 11: table results for d = 34..57 (one process per d, 60 s per (q, h) case)
- d=34: cyclotomic q=79, h=2 (f(x+17) = -f(x)): 80 bases. Cases q=37..73, h=2 all timed out (incomplete).
- d=38: cyclotomic q=97, h=2 (f(x+19) = -f(x)): 98 bases. Cases q=41..89, h=2 all timed out.
- d=35, 39, 44, 45, 50, 51, 54, 55, 56, 57: nothing found below min(MG, Roy-Scott table); many cases incomplete.

### Step 12: Roy-Scott full text (arXiv:quant-ph/0703025) read
- Theorem 3.3: m >= d+1, equality iff complete MUBs. Theorem 4.2: d1u f: G -> H gives |H|+1 bases.
- Prop. 4.4: f(j) = y^j, y of order d in F_{kd+1}, is d1u. This is my "inclusion" construction (cyclotomic, h = d).
- Their table (d <= 50): M(2,d) <= 30, 42, 44, 68, 104, 72, 192, 80, 90, 182, 102 for
  d = 14, 20, 21, 33, 34, 35, 38, 39, 44, 45, 50. Matches my "inclusion" column exactly.
- So best published bounds: d=33: 68 (RS); d=34: 104 (RS); d=38: 112 (MG Thm 6 with C(37)=37, vs RS 192).
  New: 62, 80, 98. Checked: submission/d33_F61_cyclotomic.json, d34_F79_cyclotomic.json,
  d38_F97_cyclotomic.json; verify.py valid, residual 1.3e-17, 1.5e-17, 1.6e-17.
- Closed forms (script): d=33: f(x+11) = 47 f(x) mod 61 (47 of order 3); d=34: f(x+17) = -f(x) mod 79;
  d=38: f(x+19) = -f(x) mod 97.

### Step 13: literature check for later improvements
- Web searches for later work on weighted 2-designs from bases / d1u maps with small codomain.
- Jasper, Mixon, arXiv:2501.14938 (2025): small weighted 2-designs from Sidon sets (Bodmann-Haas); these
  are not unions of orthonormal bases, so they do not bound m(d).
- arXiv:2511.01073: additive Steiner designs; unrelated.
- The 2026 review (McNulty-Weigert) cites only Roy-Scott and McConnell-Gross for this question.
  I found no later improvement for d = 20, 21, 33, 34, 38.

### Step 14: longer cyclotomic runs (300 s per case) for d=34 (q=37..73) and d=38 (q=41..89), h=2.
- Result: all 22 cases timed out at 300 s CPU each (about 9e9 nodes per case), none found.
  So for d=34 (q = 37..73) and d=38 (q = 41..89) the h=2 cyclotomic family is neither found
  nor excluded. The bounds 80 and 98 stand.

### Step 15 (2026-12-19): lower bound for d = 20
- Roy-Scott Theorem 3.3: m = d+1 only if the bases are MUBs. So m(20) >= 22 is equivalent to
  "no complete set of 21 MUBs in C^20" (Roy-Scott, p. 8: knowing M(2,d) "would solve the MUBs problem").
  This is open even for d = 6 (McNulty-Weigert review 2026). Not attempted further.
- Restricted question instead: least |B| with a d1u map from a group of order 20 (Roy-Scott family).
- d1u_exact.c: complete DFS for Sidon graphs in A x B, forward checking (rules (a)-(c) in the file),
  MRV ordering. Symmetry breaking: f(0) = 0; for B = Z_n with dA > n - phi(n): f(e1) = 1
  (D_{e1} f hits a unit w at some t; take w^{-1}(f(x+t) - f(t))); otherwise f(e1) in gcd representatives.
- Validation: Z6->Z7, Z10->Z11, Z12->Z13, Z14->Z20 SAT; Z6->Z6, Z10->Z10, Z12->Z12, Z9->Z9, Z9->Z3xZ3 UNSAT.
  Z14 into Z15, Z16, Z2xZ8, Z17, Z18, Z3xZ6, Z19: all UNSAT. This reproduces Scott's exhaustive result
  (no d1u map from Z14 into any abelian group of order < 20, reported in McConnell-Gross). The SAT encoding
  (d1u_sat.py) agrees on Z9->Z9, Z9->Z3xZ3, Z10->Z10, Z12->Z12 (all UNSAT).
- Progress estimate (Knuth-style, top 10 levels): Z14->Z18 at 10 s says 0.202, true 10/53 = 0.19.
- 120 s trials, new normalization: Z20->Z21 3.5 %, Z2xZ10->Z21 16 %, Z20->Z22 2.0 %, Z2xZ10->Z22 7.0 %.
- Started all four complete runs (limit 7000 s each), output in runs/exact/.

### Step 16 (2026-12-19): independent review (Codex, gpt-6.3-astra, effort ultra) and corrections
Review report: own checkers, own exhaustive search, literature check. Findings and my actions:
- All 8 maps valid (exact integer comparison of the full moment matrix, 5,320,290 entries). Confirmed.
- PRIOR SUBMISSIONS MISSED. Physics Commons #2999 (Q. Qian, opened 2026-12-18 12:30 UTC) and #3041
  (opened 13:13 UTC) appeared after my issue search (about 11:50 UTC) but before this submission.
  #2999 proof.md Sec. 3: 2p+1 bases, p the first odd prime >= d: U_t(j,l) = exp(2 pi i (jl/d + t j^2/p + t j/(2d)))/sqrt(d),
  t = 0..2p-1, plus the standard basis. My own check (check_qian.py): valid at (d,p) = (34,37) -> 75 bases,
  (38,41) -> 83, (20,23) -> 47, (33,37) -> 75; residual about 3e-16. So my d=34 (80) and d=38 (98) are NOT
  improvements. Reviewer's extension: p = d-1 an odd prime also works; my check: (38,37) -> 75 bases valid,
  (20,19) -> 39 valid; control (33,31) fails (residual 8.9e-4). The extension is the reviewer's, not mine.
  #3041: for d=14, inside two six-parameter Fourier families, the minimum is 21 bases.
  Corrected record claims: d=20: 33 -> 32; d=21: 38 -> 32; d=33: 68 -> 62. Nothing else.
- Fourier-family lemma: the equivalence must keep p_0 = 1/(d+1) and sum p_i = d/(d+1); orthogonality alone is
  not enough (reviewer's example: d=20, p_0 = 1/2, twists 1/62). Fixed in README.
- Cyclotomic test needs h >= 2 (for h = 1 a zero derivative value is allowed once). h = 2 antiperiodicity is
  the form of f, not a guarantee of d1u. Fixed in README. cyclo.py with h = 1 is NOT a general search.
- CORRECTION to step 9: inside the cyclotomic family the minimum for d=21 is 38 (q = 37), not 32.
  The 32-basis d=21 map is the even SAT map, outside the family.
- CORRECTION to step 6: "support 175 at q = 239" is a floating-point MILP artifact (tolerance 1e-9).
  Exact minimum is 183 (|T| = 182; Tao's uncertainty principle for prime cyclic groups; vertex bound).
  Reviewer's exact minima for q = 281, 337, 379: 253, 253, 267.
- CORRECTION to step 10: table.py used C(q) = q for all odd prime powers q, but with cyclic domain Z_q this
  fails at q = 9 (x^2 lives on F_9 = Z3 x Z3). The MG column must use odd primes only. At d = 50 it is 160, not 148.
  This does not change the comparisons for d = 20, 21, 33, 34, 38 (all use primes 19, 23, 37).
- CORRECTION to step 15: "open even for d = 6" is out of date. Yang et al. (arXiv:2611.19809) and Cardenes
  Wuttig, Tindall (arXiv:2611.06917) report exclusions for d = 6 (not audited by me). Also d = 6 is outside
  PC-11808 since 7 is prime.
- The slides cited as "P. J. Cameron" are by Aidan Roy, "Optimal complex projective designs" (2009),
  hosted on Cameron's site.
- Step 4 / README: the second integer check (Sidon form) now has a script and output: sidon_check.py.
- The 1200 s SAT reruns now have saved outputs: runs/long_sat/.
- d1u_exact.c: added input checks and a corrected header (no change to the search; same node counts on
  Z14->Z15 (1,375,420) and Z14->Z20).
- Reviewer's own search also resolved the remaining affine-symmetry unknowns for n <= 30 as UNSAT
  (a reviewer result; not claimed here).

### Step 17: exact searches for d = 20 (d1u_exact.c, complete DFS)
- Z2xZ10 -> Z21: UNSAT, 728,620,217 nodes, 780 s. (No d1u map.)
- Z2xZ10 -> Z22: UNSAT, 2,046,222,355 nodes, 1926 s. (No d1u map.)
- Z20 -> Z21: UNSAT, 3,701,104,683 nodes, 3439 s. (No d1u map.)
- Z20 -> Z22: UNSAT, 6,508,374,462 nodes, 5937 s. (No d1u map.)
- Conclusion (with Lemma 6.1 of proof.md, step 19): for d = 20 a d1u map from an abelian group of order 20
  needs |B| >= 23, so the Roy-Scott construction gives at least 24 bases. Orders 23-30 are not searched.
  This is not a lower bound on m(20).

### Step 18 (2026-12-19): second independent review (Antigravity, Gemini) and corrections
The review ran on the older public copy (before step 16). Its own checkers (exact integer d1u and Sidon check,
full 2-design check in C, orthonormality, basis distinctness) confirm all 8 maps. Its own backtracking solver
agrees with d1u_exact.c on 17 small cases. Findings that step 16 had not already fixed, and my actions:
- sym_sweep.py does not search the general form f(ux+v) = m f(x) + w. It searches f(ux) = m f(x) (u != 1),
  f(x+v) = m f(x) (m != 1) and f(x+v) = f(x) + w. README now states these three forms only.
- The cyclotomic C program cyclo.c works for prime q only. My earlier logs used it only for prime q
  (table.py sends prime powers to cyclo.py). Now cyclo.c rejects non-prime q and h < 2, and cyclo.py rejects h < 2.
  New log runs/cyclo_complete.txt: all d = 20, 21 cases in the README, complete, no solution;
  d = 20, q = 31 and d = 21, q = 37 (h = 3) found. For d = 21 and q = 23, 27, 32 no h >= 2 exists.
- The d = 14 exact runs (11 groups of order 14-19) had no saved output. Rerun with d1u_exact_v2:
  runs/exact14/, all UNSAT. The node counts equal the reviewer's counts for all 11 groups.
- d14_Z20.json came from my local search (step 5), not from Scott. README wording fixed.
  The one-value-changed control is now a file (controls/d14_Z20_one_value_changed.json) and its output is in
  check_output.txt (verify.py: d1u false, residual 4.8e-3; sidon_check.py: false).
- The 1200 s SAT rerun covered Z21 (UNSAT, 240 s), Z25 and Z27 (unknown). Z23 and Z29 were not rerun.
  README fixed.
- McConnell-Gross year: 2008 (journal) used throughout.
- CORRECTION to step 6, "Kneser-type remark": Kneser's theorem does show that each D_a f lies in one coset of a
  subgroup H_a with 14 <= |H_a| <= 19. But it does not follow that f is affinely equivalent to a d1u map into a
  group of order <= 19: f mod H_1 is x -> f(0) + x c_1, and a lift c' of c_1 with 14 c' = 0 may not exist.
  So the remark is incomplete. It was only a heuristic and is not used in README or the issue.

### Step 19 (2026-12-19): packaged as an entry of the OP repository
- New checker verify_all.py, standard library only (python3 -IS). It does not use numpy or the Roy-Scott theorem.
  Exact stages: d1u test; additive energy E of the graph; frame potential Phi = (3d + E)/(d^2 (d+1)^2) as a
  Fraction, compared with 2/(d(d+1)) (Roy-Scott Theorem 2.3). Float stages: character sums, and the frame
  potential and orthonormality from all vectors. Also the #2999 counts with a failing control (d = 33, p = 31).
  All 8 maps pass; the control fails with Phi - 2/(d(d+1)) = 8/11025. Run time about 20 s.
- proof.md: self-contained proof that the design holds iff E = 2d^2 - d iff f is d1u (Lemmas 2.1-2.3), and an
  exact proof that the n+1 bases are pairwise different (n prime, or n < 2d).
- Elementary Lemma 6.1: for even d, a d1u map needs |B| >= d + 1 + t_2(B). So for d = 20 the open cases of
  order <= 22 are exactly Z21 and Z22 as targets.
- Step 17 results so far: Z20 -> Z21: UNSAT, 3,701,104,683 nodes, 3439 s (no d1u map).
- Checked Physics Commons again (2026-12-18 17:36 UTC): no PC-11808 issue after #3041. #2999 and #3041 are
  both accepted (status AI-checked).

### Step 20 (2026-12-19): pre-submission audit corrections
- Separated #2999 (`2p+1`, first odd prime p >= d: 47, 47, 75, 75, 83) from the numerical-only p = d-1
  variant from the Step 16 review (39 for d = 20, 75 for d = 38) in README.md and proof.md.
- Corrected submission/d14_Z20.json provenance in proof.md (Step 18 misattributed it to local search;
  Step 4 SAT records in trace/trace.jsonl show it came from the Step 4 SAT search d1u_sat.py).
- Added the d1u_exact.c `normalization=2` symmetry-breaking justification to proof.md §6, clarified
  "at least 24 indexed bases" and the composite q = 20 note in proof.md, added a superseded banner to
  extras/README_previous.md, filled contributor attribution, updated SHA256SUMS, and re-verified with
  verify_all.py (`PASS`) and tools/check_entry.py (`OK`).
