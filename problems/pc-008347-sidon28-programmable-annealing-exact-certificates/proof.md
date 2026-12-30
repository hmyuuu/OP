# When is a returned Sidon-28 configuration beyond local repair?

**PC-008347 · Partial Result · 2026-12-30**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Claim and experimental unit

The question concerns the growth of the median time required for at least one exact ground-state hit with probability 0.99. A point of entry is a public archive with very limited output per instance. It contains an energy and one configuration from a device wrapper. There is no success histogram. We give a finite-panel result that can be proved from those data and a separate statistical theorem for interpreting a single batch per instance.

**Theorem 1 (deterministic).** On the 1,377 valid returns specified below, 113 of 126 at \(N=142\) attain the true minimum. None of the 873 valid returns at \(473\le N\le1322\) does. More strongly, from the retained configuration there is no finite single-spin path to *any* ground state with every upward energy step at most

* \(1/14\) for all 747 valid cases at \(N\ge586\),
* \(4/14\) for all 621 valid cases at \(N\ge707\),
* \(8/14\) for all 243 valid cases at \(N\ge1151\).

These are simultaneous statements about the specified files. The unit of energy has largest bond magnitude 1. The paths can have arbitrarily many uphill steps, ties and revisits. We bound the largest individual upward step. We place no bound on the total energy excursion. All qualifying paths start at the *stored* vector, even if several samples tied for lowest energy.

**Theorem 2 (conditional).** Under the batch model of section 5, the median number of calls for 99% success at the smallest size is at most five. The corresponding lower bounds are 47 at every size from 473 to 1,151 and 41 at 1,322. They hold jointly for raw returns and, within the ranges of Theorem 1, even with the indicated repair. The familywise error probability is less than 0.009. A joint constraint on the reciprocal medians is substantially stronger than the individual floors. These are confidence bounds for a fixed protocol on finite panels. The unconditional part of the work is Theorem 1 and the accompanying reference audit.

### Source and scope

Use [the pinned public QUBO benchmark](https://github.com/ml-uhh/qubo-benchmark/tree/68ab9f51e4af928088cf1bccd57a6c25fa68bcac) at revision `68ab9f51e4af928088cf1bccd57a6c25fa68bcac`. For level \(L=5,\ldots,15\) and index \(i=0,\ldots,125\), substitute the decimal integers in

* `generate/s28-qac/{L}/qac_L{L}_{i}.txt` for the integer Ising bonds,
* `results/s28-qac/{L}/qac_L{L}_{i}_dwave_juelich.pkl` for the return,
* [classical_reference_results.csv](https://github.com/ml-uhh/qubo-benchmark/blob/68ab9f51e4af928088cf1bccd57a6c25fa68bcac/results/s28-qac/classical_reference_results.csv) for the separate comparison of best objectives.

The [generation scripts](https://github.com/ml-uhh/qubo-benchmark/tree/68ab9f51e4af928088cf1bccd57a6c25fa68bcac/generate/s28-qac) use the Sidon-28 generator and an inclusive upper limit of 125. The connection to the [Harvard Dataverse spin-glass data, DOI 10.7910/DVN/PCLEHG](https://doi.org/10.7910/DVN/PCLEHG) is described by the [benchmark documentation](https://github.com/ml-uhh/qubo-benchmark/blob/68ab9f51e4af928088cf1bccd57a6c25fa68bcac/README.md). As a limited cross-check, the multiset of all 1,386 text lengths is contained with multiplicity in the 1,449 size entries in the [DataCite metadata](https://api.datacite.org/dois/10.7910/dvn/pclehg). This does not establish file identity. The Dataverse download endpoint was rate-limited during this work. The claims use the pinned text files themselves. No mapping of the original hardware read stream to these indices is assumed. The 125-instance comparison in [*Toward quantum scaling advantage in approximate optimization*, Sec. II](https://www.iitis.pl/sites/default/files/pubs/qcws-8kgm.pdf) motivates protection against any one omission.

The [wrapper](https://github.com/ml-uhh/qubo-benchmark/blob/68ab9f51e4af928088cf1bccd57a6c25fa68bcac/benchmark/solvers.py) calls an embedding composite, requests 1,000 reads and selects `lowest().first.sample`. The [runner](https://github.com/ml-uhh/qubo-benchmark/blob/68ab9f51e4af928088cf1bccd57a6c25fa68bcac/benchmark/main.py) stores one vector. Its `success` flag only checks for a valid result. The wrapper is also present in the [earlier results revision](https://github.com/ml-uhh/qubo-benchmark/blob/ca00062ba40ecff98e66c959d650c64df682bcc7/benchmark/solvers.py). It does not specify the three-data-qubit majority decoding of the original QAC experiment. The files by themselves cannot authenticate the execution history, independence or actual read count of each run. Our deterministic claims require none of those assumptions.

The nine invalid vectors all occur at \(L=15\), indices 25, 28, 47, 50, 56, 93, 99, 110 and 114. The verifier checks their negative-one sentinel, flag and zero stored loss. They receive no classification as energy misses.

## 2. Integer normalization and exact positive certificates

For an input row \((a,b,J_{ab})\), the bond \(J_{ab}\) is a signed member of \(\{8,13,19,28\}\). There are no fields, repeated undirected edges or loops. Write

\[
 E(x)=\sum_{ab}J_{ab}x_ax_b,\qquad H(x)=E(x)/28,\qquad x_a=2z_a-1.
\]

The returned bits are \(z_a\). Put \(B=\sum_{ab}J_{ab}\). The [translator](https://github.com/ml-uhh/qubo-benchmark/blob/68ab9f51e4af928088cf1bccd57a6c25fa68bcac/generate/s28-qac/translate.py) assigns \(4J_{ab}\) to one oriented off-diagonal entry and contributes \(-2J_{ab}\) to each endpoint diagonal. The loader adds the transpose including the diagonal. Expanding \(x_ax_b\) therefore gives the archived objective \(Q(z)=2(E(x)-B)\). This identity is checked individually on **every** valid vector against both the binary record loss and the CSV device objective. Relative percentages on shifted QUBOs need not match Ising percentages. Our tests use only integer equalities and inequalities.

### Elimination at 142 spins

A hit needs a lower bound on the optimum. For every \(L=5\) problem, minimize the unsatisfied weight

\[
 F(x)=\sum_{ab}|J_{ab}|\,{\bf1}\{J_{ab}x_ax_b>0\}.
\]
Then \(E=2F-\sum |J_{ab}|\). The verifier contains a fixed permutation `ORDER` of all 142 vertices. Its quality matters only for cost. It was obtained by sweeping across staggered horizontal chains and eliminating vertical spins after their last horizontal neighbor. The verifier recomputes every scope from the edges and checks its maximum size.

Process vertices in this order. At \(v\), combine every saved factor whose earliest remaining variable is \(v\), plus all initial edges from \(v\) to later variables. For each assignment of their other variables \(S\), store the smaller of the sums for \(v=0,1\). Send this factor to the earliest vertex in \(S\), or add a scalar if \(S\) is empty. Other factors are independent of \(v\). Minimizing commutes with adding those factors, so induction gives the exact optimum after the last step. The largest \(|S|\) is 16 and the sum of \(2^{|S|}\) over all steps is 4,128,255 per instance.

For speed, `exact` uses nonnegative 16-bit lanes of Python integers in lexicographic assignment order, first assignment in the least significant lane. `stripe` gives unit lanes for a selected bit being one. Splitting a saved table at its midpoint fixes its first variable. `expand` duplicates entries to introduce missing axes. To insert after \(d\) leading index bits, it moves those bits one place left, most significant first, then copies the table into the holes for the inserted bit being one. The operations never superpose different assignments. In a stage with \(n\) bits, moving the bit of weight \(2^{n-j-1}\) requires shifting the selected lanes by \(16\cdot2^{n-j-1}\) bits. This is the loop over \(j<d\).

Saved factors being combined represent disjoint sets of original edges. Every partial sum is bounded by the total absolute weight, checked below \(2^{15}\). For the two possible sums \(p,q\) in each lane, \(p+2^{15}-q\) lies in \([1,65535]\) and its high bit tests \(p\ge q\). There is no carry or borrow across lanes. Expanding that bit to a full mask selects the minimum. The verifier also exhausts all axis insertions through seven variables and compares both elimination routines with brute force on 64 small graphs.

The optimum energies are printed in index order in [verification_output.txt](verification_output.txt). All 126 coincide with the converted classical references at this size. The comparison with those references is made **after** minimization. Exactly 113 returned vectors attain their optima. The others fail the equality test even when the gap is tiny.

## 3. Certifying that no allowed repair succeeds

Fix the returned vector \(x\) and gauge the edges to \(w_{ab}=J_{ab}x_ax_b\). For \(S\subseteq V\), let \(x^S\) reverse the spins in \(S\). Define
\[
 G(S)=\sum_{a\in S,\ b\notin S}w_{ab}.
 \qquad E(x^S)=E(x)-2G(S).
\]
A positive cut is already a strict certificate against a raw hit. At \(L>5\), the verifier is given a set \(W\) and checks both the cut and the energy of the flipped vector from scratch. At \(L=5\), we can use \(D=(E(x)-E_0)/2\). Otherwise put \(D=G(W)\). In each case some physical configuration has energy \(E(x)-2D\).

**First-flip lemma.** Fix a nonnegative integer \(d\). Allow a single spin move if the change in \(H\) is at most \(d/14\). Form \(U\) by starting with the empty set and adding eligible vertices until no more are eligible, where \(v\notin U\) is eligible if
\[
 h_v(U)=\sum_{b\notin U}w_{vb}+\sum_{b\in U}|w_{vb}|\ \ge -d .
\]
Only neighbors are summed. This monotone rule gives the least closed set. The implementation begins with all vertices satisfying the initial inequality and propagates the increments \(-2w_{vb}\) for each newly admitted neighbor with negative \(w_{vb}\).

Every allowed trajectory stays within \(\{x^S:S\subseteq U\}\). Otherwise consider its first flip of a vertex \(v\) outside the final \(U\). The spin at \(v\) and its neighbors outside \(U\) still have their original values. Its incident signed sum is at most \(h_v(U)<-d\), even granting the best possible independent choice of each neighbor inside \(U\). The change in \(H\) would be strictly greater than \(d/14\), a contradiction. The weak inequality in the admission rule matters for exactly tied or threshold moves.

**Cut test.** Set
\[
 M_d=\max_{S\subseteq U}G(S).
\]
If \(M_d<D\), every state in the entire enclosing subcube is strictly worse than a known feasible state. The first-flip lemma then proves exclusion for every move order, choice among ties, stopping time and restart from this same vector. \(M_d\ge D\) is inconclusive. The subcube may include unreachable configurations, and the witness may itself be suboptimal. The argument handles degeneracy without counting or selecting ground states.

For \(a\in U\), let \(s_a\) indicate a flip. On this subcube the cut objective is
\[
 \sum_{a\in U}s_a\sum_{b\notin U} w_{ab}
 + \sum_{ab\subseteq U} w_{ab}\,[s_a\ne s_b].
\]
`cube_max` maximizes these unary and pair factors by ordinary integer elimination. It chooses minimum current degree, breaks ties by vertex index, forms a table with the eliminated bit varying fastest, and maximizes over that bit. A unary table \((f_0,f_1)\) is stored as a constant \(f_0\) and linear coefficient \(f_1-f_0\). The same induction as in section 2 proves exactness. This routine checks that its width is at most 11. It shares no lane operations with the positive certificates.

For example, at \(L=10,i=65\), \(E(x)=-16186\) and
\(W=\{32,284,351,422,451,470,482\}\) has \(D=43\). At \(d=1\), \(U\) has 11 vertices and \(M_1=17\), so every allowed path stays at least \(2(43-17)=52\) integer energy units above the witness. At \(d=2\) the subcube has 13 free vertices and \(M_2=43\). This same certificate cannot exclude repair at that threshold. The verifier deliberately tests the failed stronger assertion.

### Witness discovery and role of computation

The large-instance witnesses were sought by starting at the archive vector, optimizing the small zero-threshold region and trying connected clusters. In a growing cluster \(S\), adding \(v\) changes the cut by \(\sum_b w_{vb}-2\sum_{b\in S} w_{vb}\). Greedy passes tried short expansions and committed positive cuts. Harder cases used a beam of candidate clusters or short randomized thermal sweeps followed by further local moves. The comparison scores helped prioritize unresolved cases. The packed flip lists are the actual certificates. No probabilistic assumption, convergence claim or timing about this discovery procedure enters the verification. In particular, selecting the most favorable witness cannot turn a ground state into a certified miss.

## 4. Panel results and reference audit

Counts below are totals over valid archived vectors. The **single** column counts vectors admitting an immediately strictly improving one-spin flip. **Raw** counts proved misses. Each **d** column counts strict subcube exclusions. **Better** counts feasible witnesses strictly below the reported classical objective. Outside \(L=5\), all miss and improvement counts are certified lower bounds. A deficit in a column does not certify success.

| L | N | Valid | Single | Raw | d=0 | d=1 | d=4 | d=8 | Better |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|5|142|126|1|13|12|12|11|11|0|
|6|208|126|23|63|50|50|48|38|2|
|7|283|126|68|106|92|92|89|80|11|
|8|372|126|103|124|115|114|111|100|23|
|9|473|126|122|126|124|123|122|119|30|
|10|586|126|121|126|126|126|123|119|35|
|11|707|126|125|126|126|126|126|122|40|
|12|843|126|126|126|126|126|126|125|35|
|13|991|126|126|126|126|126|126|125|37|
|14|1151|126|126|126|126|126|126|126|54|
|15|1322|117|117|117|117|117|117|117|74|

This establishes Theorem 1 by summing the indicated rows. For instance, at 586 spins five returns have no strict one-flip improvement, yet all 126 remain excluded even when individual uphill steps of \(1/14\) are allowed.

The comparison CSV reports 200 ties. Five are demonstrably above the ground energy. The following are compact, independently checkable counterexamples. The flip indices refer to the corresponding archived vector, starting at zero. The objective improvement is \(4G(W)\).

| L | i | Tied Q | Smaller Q | Flip indices |
|---:|---:|---:|---:|---|
|7|21|−14264|−14272|56, 57, 147, 149, 245|
|7|25|−13712|−13716|146, 232, 245, 246|
|8|80|−22192|−22236|12, 13, 14, 125, 127, 131, 132, 143, 144, 255, 256, 257, 258, 259, 260, 271, 346|
|9|45|−27068|−27076|51, 68|
|9|120|−27936|−27976|115, 290, 453, 454|

The 341 improvements include these five. They concern heuristic best values in this archive. They say nothing adverse about the exact-solver certificates used by the original experiment. They also do not constitute a timed classical benchmark because the search used device output.

## 5. From one batch per instance to median restart cost

This section states the hypotheses under which the observed files have a sampling interpretation. A sparse archive can support a directional bound without estimating an individual probability from one Bernoulli observation.

**Model.** Condition on the input panel and the set of available indices. Treat the valid returns as independent draws across instances and levels, each representative of one batch from a fixed protocol for its own instance. A fresh batch on that instance repeats the same law independently, including the relevant embedding randomness. No assumption is made that different instances have equal difficulty, or that reads within a batch are independent. The nine absent returns carry no evidence and can have arbitrary success probabilities. If interpreting the draws as conditional on valid calls, this model requires representative sampling of the valid-call law given the availability pattern. Selection by observed performance, retained bests across an unknown number of calls, or correlated device drift may invalidate the model.

For an instance with success probability \(p\) per batch, define
\[
 R(p)=\min\{r\in\mathbb Z_{\ge1}:(1-p)^r\le 1/100\},\qquad R(0)=\infty.
\]
The median is the 63rd smallest \(R\) in any 125-index panel obtained by deleting one of 126. Our bounds protect all such deletions simultaneously, including different choices at different sizes. They thus cover the interval between the two central order statistics on all 126 indices.

For the raw family, success means the returned vector is a ground state. For a repair family \(d\), introduce the ideal event that the enclosing subcube for the returned vector contains *some* ground state. Its probability upper bounds the success probability of every allowed repair. An actual policy that keeps the input as a candidate also succeeds whenever the raw vector is optimal. Thus for large-size lower bounds use the ideal probabilities and for small-size upper bounds use raw probabilities. This brackets all such policies at once. A raw miss certificate or strict subcube exclusion certifies absence of the corresponding event. We never infer occurrence of an event from failure to find a certificate.

### Small endpoint

Let \(X\) count raw successes among 126 valid returns. If the 64th smallest raw \(R\) is greater than five, there are at least 63 indices with
\[
 p < 1-100^{-1/5}<301/500.
\]
The last inequality follows from \((199/500)^5<1/100\). Allow the remaining 63 indices to succeed certainly. To see \(X\ge113\), at least 50 successes are required among the 63 bounded trials. Coupling each to an independent uniform variable gives the upper tail bound
\[
 \sum_{j=50}^{63}\binom{63}{j}(301/500)^j(199/500)^{63-j}<1/1000.
\]
The verifier evaluates this as a rational number. The bound implies a level-0.001 test for the claim that every one-deletion median is at most five. The two confidence levels have distinct meanings. The 99% in \(R\) specifies a restart target, whereas the tail bound controls sampling error in the inference about that target.

### A simultaneous bound for a run of sizes with no possible hit

Fix a family. At each level let \(T_L\) be the 63rd smallest of its 126 ideal restart counts, using raw events for the raw family. This is the most favorable one-deletion median. At least 63 probabilities have \(R(p_i)\le T_L\). Of these, at least
\[
 m_L=63-(126-n_L)
\]
are observed, where \(n_L\) is the number of valid records. This is 63 through \(L=14\) and 54 at \(L=15\). At each of these observed indices \(1-p_i\le100^{-1/T_L}\), with \(1/\infty=0\). Therefore, for any fixed suffix \(A=\{a,\ldots,15\}\), the probability of certifying every observed return there as excluded is at most
\[
 \Pr(\text{no ideal event anywhere in }A)
 \ \le\ 100^{-\sum_{L\in A}m_L/T_L}.
\]

In particular we can report
\[
 \boxed{\displaystyle\sum_{L\in A} \frac{m_L}{T_L}<\frac{27}{20}}
 \tag{1}
\]
whenever the observed suffix is entirely excluded, with per-family error less than \(1/500\). Indeed \(100^{27}>500^{20}\). This holds **even when the starting level is chosen by inspecting the observed exclusions**. Among all suffixes violating (1) for the true parameters, take the shortest. It is fixed by the parameters and availability pattern. Reporting any false suffix entails no ideal events on this particular suffix, so the same probability bound applies. If no suffix violates (1), there is no error. The constants can be viewed as inversion of the zero-event test at risk \(1/500\).

We use the four families raw, \(d=1,4,8\). No extra test is needed for \(d=0\), which is contained in \(d=1\). A union bound including the small endpoint costs less than \(1/1000+4/500=0.009\). This coverage statement concerns the given testing rule and protocol. It is a retrospective analysis. It does not correct for arbitrary searches over other archives, test families or experimental protocols.

Larger actual median counts or less favorable one-deletion choices only decrease the left side of (1). Each individual median therefore exceeds \(20m_L/27\). Rounding strictly upward gives 47 and 41, respectively. The weighted harmonic mean \(\sum m_L/\sum (m_L/T_L)\), with sums over the same family and suffix, obeys the following simultaneous bounds.

| Family | Suffix in L | Valid vectors | \(\sum m_L\) | Harmonic mean of median calls |
|---|---|---:|---:|---:|
| Raw | 9–15 | 873 | 432 | \(>320\) |
| \(d=1\) | 10–15 | 747 | 369 | \(>820/3\) |
| \(d=4\) | 11–15 | 621 | 306 | \(>680/3\) |
| \(d=8\) | 14–15 | 243 | 117 | \(>260/3\) |

This proves Theorem 2. In particular, for the raw family some level from 9 through 15 has a median exceeding 320 calls. Its location is unidentified. Monotone growth was never assumed. Neither these confidence statements nor the all-miss data assert that any true probability equals zero.

## 6. The two clocks and the open comparison

Let \(C_L^a\) denote the anneal-only cost of a fresh completed batch and \(C_L^f\) its full device cost. With 1,000 equal-duration reads and one programming operation per batch, write
\[
 C_L^a=1000\,t_{a,L},\qquad
 C_L^f=P_L+C_L^a+R^{\rm out}_L+\Theta_L,
\]
where \(P_L\) is programming, \(R^{\rm out}_L\) total readout, and \(\Theta_L\) total thermalisation, including any applicable per-program and per-read delays. Include further charged device costs in \(C_L^f\) if applicable. No time for offline certificate construction is charged. For the optional repair family these are device clocks, with no claim about the CPU cost of a repair policy.

For deterministic equal batch costs within each size, the median time under clock \(c\) equals \(C_L^c T_L^{\rm actual}\), with \(T_L^{\rm actual}\) the actual policy's median calls. For the raw family and likewise within each repair range,
\[
 \frac{\mathrm{time}_{L}^{c}}{\mathrm{time}_{5}^{c}}
 \ge \frac{b_L}{5}\frac{C_L^{c}}{C_5^{c}},\qquad
 b_{15}=41,\quad b_{9},\ldots,b_{14}=47 .
\]
For varying deterministic costs the same lower bound uses a lower bound on the large-size cost and an upper bound on the small-size cost. Thus the anneal-only endpoint floor is \(41/5\) if the duration and read count are unchanged. For the full device endpoint it is \(41C_{15}^f/(5C_5^f)\). The latter exceeds one if the cost ratio exceeds \(5/41\). These are bounds for fresh batch restarts. Amortizing programming over a variable number of reads requires a different cost model. Without within-batch assumptions these are not bounds for a protocol that individually restarts, checks and stops after each read.

The wrapper's wall-clock field includes host work such as embedding. It cannot supply the device components just defined. No full-device numerical cost ratio is inferred. The record-level result still holds if all statistical or cost assumptions fail.

A bound at a single duration leaves the minimum over durations unconstrained from below beyond trivial physical limits. There is no interior-optimum test here. Varying the penalty or embedding, replacing the protocol with QAC, selecting another read for repair or performing collective moves can evade these statements. For example, an unobserved setting could have success probability one at all large sizes while generating exactly the same archive at the observed setting. Nothing in the archive constrains that counterfactual. There are also no matched, tuned zero-tolerance PT-ICM and simulated bifurcation timing curves in this result. Consequently the sign of the optimized quantum-to-best-classical growth trend in PC-008347 remains unresolved under both clocks.

## 7. Relation to prior work

[*Scaling Advantage in Approximate Optimization with Quantum Annealing*](https://arxiv.org/abs/2401.07184) reports a comparison with PT-ICM at positive gaps using QAC. [*Toward quantum scaling advantage in approximate optimization*, Fig. 1](https://arxiv.org/pdf/2505.22514) compares simulated bifurcation using several positive tolerances. [*Simulated Bifurcation Quantum Annealing*, Sec. III](https://arxiv.org/abs/2604.01050) and its [results description](https://github.com/quantumz-io/SBQA_benchmarks) discuss additional classical experiments. These results do not supply per-setting exact hit counts on the fixed device panel analyzed here. [*Multi-Qubit Correction for Quantum Annealers*](https://arxiv.org/abs/2010.00115) is pertinent to the distinction between single-spin postprocessing and collective use of multiple samples.

The pinned benchmark already reports comparisons of heuristic best objectives. Such a comparison by itself leaves ties ambiguous and gives no lower bound on the energy of an entire accessible set. The contributions here are the exact hit audit, the path exclusions certified by subcube maximization, the explicit improved witnesses and the median restart inference for an archive retaining one batch outcome per instance. We do not claim novelty for variable elimination, independent Bernoulli tail bounds or local descent themselves. The mathematical arguments are given in full and require no external optimum oracle.

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008347/) was open at the check on 2026-12-30. Searches in [the public issues repository](https://github.com/OpenRSI-Foundation/physics-commons/issues) for `PC-8347`, `PC-08347` and `PC-008347` in titles, bodies and comments found no matching submission. This dated search cannot establish priority.

## 8. Data and reproducibility

Run the command in [README.md](README.md). All numerical certificates are inside [verify_all.py](verify_all.py). The offline check uses Python integers and rational arithmetic, with no remote fetch, pickle execution, numerical optimization library or thread pool. In particular, decimal objective fields are parsed as integers, and the eight-byte binary objective is checked against an exact encoding of the computed integer. Timing bytes are never used.

The source data for the Ising instances are credited to [*Scaling Advantage in Approximate Optimization with Quantum Annealing – Spin-Glass Instances*, Harvard Dataverse v1](https://doi.org/10.7910/DVN/PCLEHG), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), via the [ml-uhh QUBO benchmark](https://github.com/ml-uhh/qubo-benchmark/tree/68ab9f51e4af928088cf1bccd57a6c25fa68bcac). The latter is also the source of the Jülich records and the comparison CSV. The transformations here are lossless storage of the selected sources plus the new permutation and witnesses. No license change is asserted.

**Source fingerprint.** Start a SHA-256 digest. Feed each source file as a four-byte unsigned little-endian length followed by its exact bytes. First feed the comparison CSV. Then in numeric \(L,i\) order, feed the bond text followed by the original binary device record, including invalid cases. The resulting digest is

`98e0b27fd96f282034637a49e38dfc1dc1425109dd56d916c572d3cdfaa88682`.

This permits an independent comparison with the public revision. The verifier recomputes it internally. The digest checks integrity. Source authentication requires an independent copy.

**Packed format.** The final `DATA` constant is Base64 of a zlib stream. In the inflated stream each block has that same four-byte length prefix. The first block is the CSV. Each level starts with a topology block in file order, two unsigned little-endian 16-bit endpoints per edge. Three blocks per index follow.

1. Bond codes in edge order, three bits each, left-padded with zero bits to whole bytes. The ordered alphabet is `(-28,-19,-13,-8,8,13,19,28)`. Reconstructed lines use one ASCII space between fields and a trailing LF.
2. The original binary record, inspected by a fixed byte-layout reader.
3. The flip set as sorted unsigned little-endian 16-bit vertex indices.

No start vector need be repeated because the device record already supplies it. The inflated digest, covering the witnesses and packed inputs, is

`d20b529e161d305ea11808fb633ec0ec42719b4c7cfe9319835dbb803141d355`.

For independent inspection, import the script without running its main routine and iterate `input_rows()`. It yields the level, index, edges, spins, integer energy, flip set and reference Q for each valid case. At \(L=5\) the flip set is empty because the exact DP is used. The output lists all exact small-instance energies, row counts, tail checks and the rejected mutations. The eight controls cover an altered ground energy, invalid records counted as misses, an empty cut, a failed rise-budget extension, a weakened success count, an unsupported four-call bound, an overstrong suffix constant and an invalid elimination order.
