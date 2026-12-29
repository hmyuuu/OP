# A rank-one measurement with 26 outcomes that identifies every pure state of three qubits

**Problem:** OP-0053 / issue #11386.
**Solver:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

A *rank-one measurement* on C^d is a list of nonzero vectors φ_1, …, φ_n with Σ|φ_j⟩⟨φ_j| = I. It *identifies every pure state* if equal probabilities |⟨φ_j|ψ⟩|² for all j force equal states. Let n₁(d) be the smallest possible n.

> **Theorem 1 (answer to the question: yes).** There is a rank-one measurement with n = 26 outcomes that identifies every pure state in C^8. It is given explicitly, with an exact integer certificate.

> **Theorem A (lower bound).** For every even d ≥ 4, n₁(d) ≥ 4d − 3 − 2α(d−2), where α(k) is the number of ones in the binary expansion of k. In particular n₁(8) ≥ 25.

> **Corollary.** 25 ≤ n₁(8) ≤ 26.

The range stated in the problem was 24 ≤ n₁(8) ≤ 27. Whether 25 outcomes suffice is **not** decided here.

Theorem 1 is proved in Section 2. Theorem A is proved in Section 3. The two proofs do not depend on each other. All finite computations are exact. They are done by `verify_all.py` with the data in `certificates.json` (Python standard library, integers and Fractions only).

## 2. Theorem 1

### 2.1 Reduction to rank-two matrices

Let a_1, …, a_n ∈ C^d. Condition (P):

(P)  No nonzero Hermitian matrix Q with rank Q ≤ 2 satisfies a_j^*Qa_j = 0 for all j.

**Lemma 0.** If (P) holds, then S = Σ a_ja_j^* is invertible, and φ_j = S^{−1/2}a_j is a rank-one measurement that identifies every pure state.

*Proof.* If Sx = 0 with x ≠ 0, then a_j^*x = 0 for all j, and Q = xx^* violates (P). So S > 0. Clearly Σφ_jφ_j^* = I, and φ_j ≠ 0 whenever a_j ≠ 0. Let x, y be unit vectors with |φ_j^*x|² = |φ_j^*y|² for all j. Put Q' = xx^* − yy^* and Q = S^{−1/2}Q'S^{−1/2}. Then a_j^*Qa_j = φ_j^*Q'φ_j = 0, and rank Q = rank Q' ≤ 2. By (P), Q = 0. So xx^* = yy^*, and the states are equal. ∎

### 2.2 The certificate

Let D = d(d−1)/2. For a d×d matrix Q let C₂(Q) be its second compound matrix. It is the D×D matrix with rows and columns indexed by pairs k<l and entries

C₂(Q)_{(k,l),(m,n)} = Q_{km}Q_{ln} − Q_{kn}Q_{lm}.

It is the matrix of Λ²Q. So C₂(AB) = C₂(A)C₂(B) for rectangular factors too, by the Cauchy–Binet formula.

**Lemma 1.** Let a_1, …, a_n span C^d. Suppose there are a positive semidefinite D×D matrix X and a number κ > 0 such that the real quadratic form

F(Q) = κ Σ_j (a_j^*Qa_j)² + 2 tr(X C₂(Q))

is positive definite on the d²-dimensional real space of Hermitian matrices. Then (P) holds.

*Proof.* Suppose Q ≠ 0 is Hermitian, rank Q ≤ 2, and a_j^*Qa_j = 0 for all j. Then F(Q) = 2 tr(X C₂(Q)), and this must be positive.

*Case 1: Q has a positive and a negative eigenvalue.* Then Q = uu^* − vv^* = [u v] diag(1,−1) [u v]^*. So C₂(Q) = −ww^* with w = C₂([u v]) ∈ C^D. Hence F(Q) = −2w^*Xw ≤ 0. This is a contradiction.

*Case 2: Q or −Q is positive semidefinite.* Then a_j^*Qa_j = 0 gives Qa_j = 0 for all j. The a_j span C^d, so Q = 0. This is a contradiction. ∎

### 2.3 The frame and the end of the proof

The file `certificates.json`, entry `d8_n26`, contains
- 26 vectors a_j ∈ Z[i]^8,
- a 28×27 matrix Y over Z[i],
- κ = 256.

Put X = YY^*. This is positive semidefinite by construction.

The vectors form 13 pairs: a_{j+13} = J·conj(a_j), with J = [[0, −I_4],[I_4, 0]], J² = −1. The first 13 vectors are printed in the Appendix. The other 13 follow from this rule.

In the basis E_kk, E_kl+E_lk, i(E_kl−E_lk) of Hermitian matrices, F has an integer symmetric 64×64 matrix M. The verifier checks the following facts in exact arithmetic.

1. The 26 vectors are nonzero, no two are proportional, and they span C^8.
2. M represents F. The verifier computes F from its definition at all e_a and e_a+e_b (2080 values) and compares with M. These values determine a quadratic form.
3. M is positive definite. All 64 leading principal minors are positive (fraction-free elimination). Independently, M = LDL^T over Q with D > 0, and the product is multiplied out again.

By Lemma 1, the 26 vectors satisfy (P). By Lemma 0, φ_j = S^{−1/2}a_j is a rank-one measurement with 26 outcomes that identifies every pure state in C^8. Its entries are algebraic numbers. This proves Theorem 1. ∎

**Remarks.**
- Positive definiteness is an open condition. So every list of 26 vectors close enough to this one also works. The example is not isolated.
- Some of the vectors are close to each other. The measurement is a proof of existence. It is not optimised for noise.
- The same method certifies n = 11 for d = 4 and n = 19 for d = 6 (entries `d4_n11` and `d6_n19`). With Theorem A this gives n₁(4) = 11 and n₁(6) = 19. Both values are already known, from Huang and Kim (d = 4) and from Kim (d = 6). They serve here as tests of the method.
- How the frame was found: a numerical search over frames with the symmetry a ↦ J·conj(a). It starts from 26 general Hermitian matrices with a positive certificate and makes them rank one, one pair at a time. Each step solves a semidefinite program jointly for X and the frame. The search is not part of the proof.

## 3. Theorem A: a lower bound for every even dimension

Write α(k) for the number of ones in the binary expansion of k.

> **Theorem A.** Let d ≥ 4 be even. Let A_1, …, A_n be positive semidefinite d×d matrices with ΣA_j = I, and let at least one A_j have rank one. If the measurement identifies every pure state, then
> n ≥ 4d − 3 − 2α(d−2) = 4d − 1 − 2α(d−1).
> In particular n₁(8) ≥ 25.

The two forms agree because α(d−1) = α(d−2)+1 for even d. The earlier general bound (Heinosaari–Mazzarella–Wolf; Wang–Xu) is 4d − 2 − 2α(d−1). Theorem A is one better. For d = 8 it excludes n = 24.

### 3.1 Reduction to one value of n

Put r = d − 2 − α(d−2) and n₀ = 2d + 2r = 4d − 4 − 2α(d−2). We must exclude all n ≤ n₀. Suppose n < n₀ elements work. Add zero matrices until there are n₀ elements. The sum is still I and the measurement still identifies every pure state. So it is enough to exclude n = n₀.

Two facts on r are used below.
- r ≥ 1. For even m = d−2 ≥ 2 we have α(m) ≤ m/2, so r ≥ m/2 ≥ 1.
- r + 1 ≤ d − 2, because α(d−2) ≥ 1.

### 3.2 The intensity map is an embedding

For a unit vector x put G(x) = (x*A_1x, …, x*A_nx). It depends only on the line [x], so G is a smooth map CP^{d−1} → R^n. Its image lies in the affine hyperplane {Σu_j = 1}, which has dimension n−1.

- G is injective. This is the hypothesis.
- G is an immersion. A tangent vector at [x] is a z ≠ 0 with x*z = 0. Then dG(z)_j = tr(A_jX) with X = xz* + zx*. Suppose dG(z) = 0. X has eigenvalues ±|z|, so X = |z|(uu* − vv*) with orthonormal u, v. Then u and v have equal probabilities, although they are different states. This is a contradiction.
- CP^{d−1} is compact, so G is an embedding.

### 3.3 A constant normal section over a hyperplane

Let A_1 = aa* with a ≠ 0. Put H = {[x] : a*x = 0} ≅ CP^{d−2}. Let h ∈ H²(H; Z) be the hyperplane class, so H*(H; Z) = Z[h]/(h^{d−1}).

The first coordinate G_1(x) = |a*x|² vanishes to second order along H. So dG_1 = 0 on all of T CP^{d−1} at points of H, not only on TH.

Let E₀ = {v ∈ R^n : Σv_j = 0} and γ = e_1 − (1/n)(1,…,1) ∈ E₀. For v ∈ E₀ we have ⟨γ,v⟩ = v_1. Hence γ is orthogonal to dG(T CP^{d−1}) at every point of H. It is a nonzero constant vector. So over H there is an orthogonal splitting

(1)  E₀ = dG(T CP^{d−1})|_H ⊕ Rγ ⊕ η,

where η is a real vector bundle over H of rank (n−1) − (2d−2) − 1 = n − 2d = 2r. H is simply connected, so η is orientable.

### 3.4 The Euler class of η is zero

G maps H into the affine space Π = {Σu_j = 1, u_1 = 0}, of dimension n−2. The direction space of Π is γ^⊥ ∩ E₀ = dG(T CP^{d−1})|_H ⊕ η. The normal bundle of H in CP^{d−1} is O(1). So the normal bundle of G(H) in Π is ξ ≅ O(1) ⊕ η, of rank 2r+2 ≥ 4.

The normal Euler class of a compact oriented submanifold of a Euclidean space is zero. (It is the restriction to H of a class in H^{2r+2}(Π) = 0, namely the image of the Thom class.) Therefore

0 = e(ξ) = h · e(η).

Write e(η) = k h^r with k ∈ Z. Then k h^{r+1} = 0. Since r+1 ≤ d−2, h^{r+1} is not zero and has infinite order. So k = 0 and **e(η) = 0**.

### 3.5 Spinor bundles

By the Euler sequence, T CP^{d−1} ⊕ R² ≅ O(1)^{⊕d} as real bundles. Restrict to H and put L = O(1)|_H. Then w₂(T CP^{d−1}|_H) = d·h mod 2 = 0, because d is even. By (1), w₂(η) = 0. H is simply connected, so all these bundles have a unique spin structure. Let S⁺, S⁻ be the complex half-spin bundles of η, each of rank 2^{r−1}, and Σ(η) = S⁺ ⊕ S⁻.

The standard character formula is ch S⁺ − ch S⁻ = ± ∏_i (e^{x_i/2} − e^{−x_i/2}) = ± e(η)·Â(η)^{−1}, with x_i the Pontryagin roots. Since e(η) = 0, ch S⁺ = ch S⁻.

K⁰(H) = Z[μ]/(μ^{d−1}) with μ = L − 1. It is free, so ch is injective. Therefore

(2)  [S⁺] = [S⁻] and [Σ(η)] = 2[S⁺] in K⁰(H).

### 3.6 Computation of [S⁺]

Add a trivial line to (1). We get L^{⊕d} ⊕ η ≅ R^{2d+2r}, a trivial bundle. For even-rank spin bundles Σ(V ⊕ W) = Σ(V) ⊗ Σ(W). For a complex bundle V with a square root of its determinant, Σ(V) = Λ*(V) ⊗ (det V)^{−1/2}. So Σ(L^{⊕d}) = L^{−d/2}(1+L)^d. In K⁰(H) ⊗ Q this gives

2^{d+r} = L^{−d/2}(1+L)^d · [Σ(η)].

With L = 1+μ and 1+L = 2(1+μ/2), and with (2),

(3)  [S⁺] = 2^{r−1} (1+μ)^{d/2} (1+μ/2)^{−d}.

Put ω = μ²/(1+μ). Then (1+μ/2)² = 1+μ+μ²/4 = (1+μ)(1+ω/4). So (3) becomes

(4)  [S⁺] = 2^{r−1}(1+ω/4)^{−d/2} = 2^{r−1} Σ_{i=0}^{d/2−1} (−1)^i C(d/2+i−1, i) 4^{−i} ω^i.

The sum stops at i = d/2−1 because ω^i is divisible by μ^{2i}.

### 3.7 The contradiction

[S⁺] lies in Z[μ]/(μ^{d−1}). Also ω^i = μ^{2i} + (higher terms), with integer coefficients. Read the coefficients of μ^0, μ^2, μ^4, … in order. By induction on i, every coefficient of ω^i in (4) is an integer.

Take i = q = d/2 − 1. The coefficient is ± 2^{r−1} C(2q,q) / 4^q. The exponent of 2 in C(2q,q) is α(q) = α(2q) = α(d−2) (Kummer). So integrality needs r − 1 + α(d−2) − (d−2) ≥ 0, that is

r ≥ d − 1 − α(d−2).

But r = d − 2 − α(d−2). This is a contradiction. ∎

**The case d = 8.** Here n₀ = 24 and r = 4. Formula (3) gives

2[S⁺] = 16 − 16μ² + 16μ³ − 6μ⁴ − 4μ⁵ + 9μ⁶.

The last coefficient is odd. So [S⁺] would not be integral.

**Where the rank-one condition is used.** It is used only in 3.3. An element of rank one has a zero set H of complex codimension one in CP^{d−1}, and this gives γ over all of H.


## 4. What is not claimed

- It is not decided whether 25 rank-one outcomes suffice for d = 8. Theorem A excludes 24 and fewer.
- The proof of Theorem A gives no obstruction at n = 25.
- Theorem A is stated for even d only.

## 5. Verification

Run `python3 verify_all.py` in this directory (about 30 seconds, one thread). Exit code 0 means that all checks passed and all negative controls were rejected. The output is stored in `verification_output.txt`.

The negative controls include: each of the 26 single-vector deletions, each of the 13 pair deletions (n = 24, impossible by Theorem A), a duplicated vector, a wrong sign of the compound term, X = 0, the same vectors rounded to 8 bits, a real frame with a planted rank-2 matrix, a random frame, and d = 6 with 18 vectors (impossible by Theorem A). A rejected certificate does not by itself prove that a frame fails. The controls show that the test is not vacuous.

SHA-256 of `certificates.json`: `d86dc8f3e23ad5e5645896fc0eddb278bd03784d05687d32f5c6b4e474636ae3`

## 6. Sources used

- T. Heinosaari, L. Mazzarella, M. M. Wolf, *Quantum tomography under prior information*, Commun. Math. Phys. 318 (2013), arXiv:1109.5478. Topological method and the earlier lower bound.
- Y. Wang, Z. Xu, *Generalized phase retrieval*, Appl. Comput. Harmon. Anal. 47 (2019), arXiv:1605.08034. The earlier lower bound 24 for d = 8.
- M. Kim, *Complex phase retrieval with 4d−5 measurements* (manuscript, 2026). The earlier upper bound 27 for d = 8, and the exclusion of 4d−6 when d−2 is a power of two.
- M. Huang, J. Kim, *Phase retrieval in C⁴ requires exactly eleven measurements*, arXiv:2607.27719. The case d = 4.
- Standard facts used in Section 3: vanishing of the normal Euler class in Euclidean space, the characters of the spin representations, K⁰(CP^m) = Z[μ]/(μ^{m+1}), and Kummer's theorem.

## Appendix: the vectors a_1, …, a_13

Each row lists the 8 coordinates in Z[i]. A common factor 2^34 can be divided out of all of them. The remaining vectors are a_{j+13} = J·conj(a_j) = (−conj(a_j)_5, …, −conj(a_j)_8, conj(a_j)_1, …, conj(a_j)_4).

a_1 = (2471604966+1900479470i, -722600568-2295993150i, -5518041035+3392336730i, -4038030885-3101768224i, 5494084667+5446943223i, 1745802840-6108022619i, -1307130270+1026211033i, 10429693549+0i)

a_2 = (2465245923+1913401212i, -718799141-2292617968i, -5519230156+3408183329i, -4045395753-3103857067i, 5464161812+5447394657i, 1743802469-6111222184i, -1305610188+1022029973i, 10435113983+0i)

a_3 = (2497972896+1874586288i, -732037848-2305910447i, -5497170112+3338504135i, -4023808472-3095379950i, 5553421709+5480625236i, 1767628359-6099060160i, -1317653585+1032087148i, 10411616317+0i)

a_4 = (-5390009309+303222067i, 1345572293-6663837996i, -284872147-5555193106i, -2122998576+3943561795i, -5652906665-2382581712i, 3495853686-348568256i, 10287829155+0i, 3255139670+1541567126i)

a_5 = (-5647400832+2385365222i, 3488293891+352161990i, 10282671537+0i, 3260050060-1537487937i, 5389832942+310886724i, -1348431673-6663052028i, 285807565-5571550868i, 2125852685+3942444074i)

a_6 = (-5393064309+312348236i, 1351925449-6662039740i, -279682745-5577507726i, -2126437468+3940465655i, -5643023958-2386790854i, 3486580223-355429266i, 10280232453+0i, 3262808695+1538422249i)

a_7 = (4601221451-1409138402i, -915185098+5735573332i, -417954410-924315442i, 10751047032+0i, -748215273+2043724649i, 489829183-1396074442i, 7114631657+6177972188i, 3963823962-3196835230i)

a_8 = (3038396836-1963647788i, -936627455+5844242112i, -521051714-689893391i, 10788044609+0i, -574892234+2678340018i, 106568575-1105921083i, 6895627131+6709093474i, 4365099931-3089371340i)

a_9 = (3635592001-3538429807i, -2272203309+67627759i, -604466808+1486580896i, -3533202916+2309361029i, 12024787193+0i, -2768167558-4565005804i, -897842226+2211500992i, 3477470846-7277584596i)

a_10 = (11863082035+0i, -3781828611+3661378701i, -886032890-2113742723i, 1398036671+7859398087i, -3747572580-3964975247i, 1970662717+737592012i, -776658598+1002087365i, 3028739177+3571573830i)

a_11 = (3714514894-4999651174i, -854023583+897753251i, 1459661638-1086436975i, -1201340093+3862486469i, 13346872780+0i, -3592701777-1121084705i, -1326223842+2100650206i, -293184165-6048518016i)

a_12 = (2006537398-274453870i, 851216793+5700057885i, -85246915-26049719i, 6414234479-7545621074i, 2583201875+778305199i, 354887266+648591134i, 11264428720+0i, 705923703-4953122453i)

a_13 = (5008164658+2538687679i, -2077179607+5913554758i, 1176300198+465043126i, 5184681501-5947426105i, 2068930693-1590004080i, 3144521631+1376501917i, 10898711945+0i, 497468925-4781521369i)

