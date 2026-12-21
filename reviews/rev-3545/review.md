# Review of Physics Commons #3545 · PC-90398

**Verdict — Minor issues only.** Both theorem statements hold, including equality at the two endpoints, all nine nonzero types, and the relative boundary of the closed ball. I found no missing mathematical case. The last paragraph could be read as claiming a common local constant on an entire class. That stronger claim fails even away from zero. The definition in line 44 correctly allows dependence on the reference. Three links in the PDF also need rebasing.

**Scope.** I audited Zhang and Cui's [issue #3545](https://github.com/OpenRSI-Foundation/physics-commons/issues/3545) against the [pinned Markdown][proof] and [seven-page PDF][pdf] at `8ded2e23eabeefb48565122b41b801cf137d1891`. Line numbers below are one-based in the Markdown. I read the supplied TARGET.md first. It was the only local target file. I retrieved the public pins into a temporary replay directory, checked all ten submission blobs against the [Git tree][tree], and kept the source files unchanged. I deleted the replay directory after verification and made no online posts. The [Commons problem][pc] and its [underlying record][catalog] use number 90398, stored as PC-090398. I checked the statement against [proposal #3438][proposal]. The site lists three solution issues. Its automated report on #3545 specifically leaves the parity estimates and imported obstruction for scrutiny. Both are checked below.

## What the result establishes

For the larger signal norm $`s>0`$, the sharp uniform range for $s^\beta d^\alpha\le C E$ is $\alpha\ge4$ and $\alpha+\beta\ge9$. The constant may depend on the exponents. The local powers below give the least power of distance on the left. Each entry lists **two moving tensors / one fixed reference**.

| Zero components of $q$ | Simple signatures | One double | Triple |
|---|---:|---:|---:|
| 0 | 1 / 1 | 2 / 2 | 3 / 2 |
| 1 | 1 / 1 | 2 / 2 | impossible |
| 2 | 2 / 2 | 3 / 2 | impossible |
| 3 | 3 / 2 | 4 / 2 | 9 / 2 at zero only |

This improves the scale dependence and gives the local classification. [Qian and Yu #3528][qyissue] already proved the unweighted global ninth power. The proof gives existence of constants and no numerical conditioning guarantee.

## Line-by-line audit

### Pages 1–2 · statement and coordinates

- **1–19.** The tensor, trace, norm, equal populations, 24 proper signed permutations, half-width, detuning window and both axes agree with the primary problem. Dividing by $a^Ta$ gives factors 3 and 46. Real centers have magnitude at most one by the Frobenius bound on a unit rank-one projector. The maximum over the two continua retains every multiplicity.
- **21–29.** The uniform statement excludes just $s=0$, so negative $\beta$ and a zero argument cause no ambiguity. The claimed annular inverse exponent is the reciprocal of power four. See the scaling and necessity checks below. The earlier eighth- and sixth-power estimates are attributed correctly.
- **33–44.** For spatial signs $e_i$, conjugation induces $`e_2e_3,e_3e_1,e_1e_2`$. Their product is one and the kernel consists of the two constant triples. Negating the spatial matrix restores determinant $+1$ in odd dimension. This leaves all four sign choices for each permutation. Each off-diagonal pair contributes $2(q_i/2)^2$ to the squared norm, giving $`\|p\|^2+\|q\|^2/2`$. Separate conjugations preserve both errors. Locality is relative to the ball.
- **46–57.** A triple signature forces $p=0$ by trace and equality of all magnitudes. Thus $r=0$ or the tensor is zero. Equal signatures cannot pair a zero with a nonzero component. These facts exhaust the excluded entries. Examples in the submitted and independent tests realize every other cell.

### Page 3 · data and complex roots

- **61–74.** All eight definitions match [#3528 §§1–2][qyproof]. The external lemma applies to pairs with **maximum** norm one. The two norms need not coincide. In order $A,c,C,U,V,L,D,W$ the weights are $2,2,4,3,3,4,5,3$. A degree- $j$ center sum scales by $s^j$. On undoing normalization a weight- $w$ difference is bounded by $C s^{w-9}E$, sufficient at $s\ge\eta$. The proof of the imported bound is checked separately below.
- **77–82.** With $\sum z_i=0$, the second elementary symmetric function of $z$ is $-3C$. Expanding $\prod(c+z_i)=W^2$ gives $K=W^2-c^3+3cC$. The complex roots sum to zero. Expanding their squares and one third of their cubes gives the monic polynomial

```math
  X^3-3(A-C+iV)X-\big[U-3D+i(3L-K)\big].
```

  The signs and factors 3 and 6 are correct. All coefficient operations have bounded derivatives on the relevant compact ranges.
- **84.** Choose fixed separated disks and slightly smaller concentric disks around the distinct reference roots. On each smaller boundary the reference polynomial has a positive minimum modulus. Small coefficient perturbations, including every convex interpolation, preserve its root count by Rouché. At an interpolated root the initial polynomial is $O(E)$ because the roots stay bounded. Outside factors have a common positive lower bound. Of the $j$ remaining factors one is at most $C E^{1/j}$. The union of the $j$ closed disks with that radius about initial roots has separated components, each of diameter at most $2j C E^{1/j}$. Root counts in each are constant along the segment, including at collisions. Thus a bijection exists even for two moving triples. Exact equality handles $E=0$. Adding back the common-coordinate difference in $c$ costs $O(E)$ and preserves this same permutation.

### Pages 4–5 · lifting, including parity

Write $\delta=E$. For matched magnitudes with maximum discrepancy $b$, a zero on either side lets one choose the unused sign. The error there is at most $b$. For opposite nonzero product signs, each absolute product is bounded by the product discrepancy. Among $n$ free coordinates with product at most $D$ in magnitude, some $|x_i|\le D^{1/n}$. Matching all other signs forces at worst $`|x_i|+|y_i|\le 2D^{1/n}+b`$ there. The residual sign assignment has even parity. This bound requires a small coordinate on only one side, so the smallest indices need not coincide.

- **88–92.** Work close enough that each nonzero reference component stays bounded away from zero. When $r=0$, the product sign is fixed and the aligned square roots are Lipschitz. For $r=1$, the zero slot is a singleton. Match the two large signs and use $`q_{\rm small}=W/(q_iq_j)`$ with the forced third sign. The denominator is bounded away from zero, with discrepancy $O(\delta^{1/m})$. Both cases give power $m$.
- **94.** With two zeros and simple signatures the large third entry matches to $O(\delta)$ after alignment. The two small magnitudes match to $O(\sqrt\delta)$ since $\big||u|-|v|\big|^2\le |u^2-v^2|$. In the opposite-sign case division by the large magnitude bounds each small two-factor product by $O(\delta)$. The preceding rule with $n=2$ gives power two.
- **96–109.** The double consists of the two small slots. Trace gives $`p_1+p_2=-p_3`$. The third slot is simple, so $`p_3,q_3`$ align to $O(\delta)$ with $|q_3|$ bounded below. Swapping the first two indices and flipping both small signs generate exactly the even sign changes on $`(a,b,f)=(p_1-p_2,q_1+q_2,q_1-q_2)`$. Direct expansion gives

```math
  a^2=12A-3p_3^2,\qquad (q_1\pm q_2)^2=3c-q_3^2\pm2W/q_3,
  \qquad abf=6V-3p_3z_3.
```

  The last identity uses both centered sums. All four discrepancies are $O(\delta)$. Apply the rule with $n=3$ and $b=O(\sqrt\delta)$, then invert the linear change using the two half-sums and half-differences. This yields power three even if the chosen swap differs from the preliminary cubic matching.
- **113.** For three zeros the parity product is $W$. Simple slots have magnitude error $O(\delta^{1/2})$, double slots $O(\delta^{1/4})$. In both cases place an odd mismatch on a coordinate of size $O(\delta^{1/3})$ on one side. Taking the larger error gives powers three and four respectively. If a product vanishes the free-sign case applies.
- **115–121.** With the reference fixed, simple slots follow from the cubic. At a double zero slot the sum of both nonnegative squares equals $3c-q_3^2=O(\delta)$, giving the required stronger bound on each square. Nonzero square roots are locally Lipschitz. At a triple nonzero signature, $A=C=0$ at the reference, so the norms of $p,z$ are $O(\sqrt\delta)$. The shift $c$ costs $O(\delta)$. At zero, $N_2/24=3c$ and $M_2/24=2018A+369c$ for the unnormalized lists. They control $6A+3c/2$ globally by the window estimate below.
- **123.** A transposition restoring the signs reverses a diagonal splitting of equal signatures. A paired zero flip reverses a perturbation in either zero component. Each kills the linear term for every detuning and is orthogonal to the reference. On the sphere the exact normalization $`(1+h^2\|T\|_F^2)^{-1/2}`$ changes profiles by $O(h^2)$ and preserves first-order distance. Only stabilizers can minimize for sufficiently small $h$ by finiteness. In the two regular cells an inward radial path has distance $`h\|P_0\|_F`$ and error $O(h)$. These tests exclude every smaller positive real power.

### Pages 6–7 · sharpness and uniformity

- **127–131.** The minimum of $`\|T_1-gT_2g^T\|_F`$ over the reference stabilizer is strictly positive for inequivalent directions. Other elements have positive limiting distance. Thus the distance is exactly proportional to $h$ for small positive $h$ before common scaling. On the boundary, division by $1+Bh$ works by the triangle inequality, multiplies distance by that same reciprocal and preserves the stabilizer. Taylor expansion at the moving common base is legitimate. The directions acquire the same scalar multiplier, preserving equality of homogeneous terms, and all needed derivatives are bounded uniformly in the measured window.
- **133.** For the triple signature all permutations lift by restoring signs. On the diagonal trace plane every invariant linear form vanishes. Opposite directions agree quadratically and $(1,1,-2)$ is inequivalent to its negative.
- **135.** The nonzero third component fixes its slot and its sign. The stabilizer on the remaining three coordinates is exactly the order-four even-sign group. Invariance requires equal parities of all three monomial exponents. Through degree two this leaves constants and pure squares. The directions have opposite products and equal squares.
- **137.** A diagonal with distinct entries fixes the permutation. The same parity test on $q$ gives the third cubic obstruction.
- **140–144.** The compensating sign on the zero third slot makes signs on the first two independent. Their swap is allowed. On this plane the only invariant through degree three besides a constant is a multiple of $`q_1^2+q_2^2`$. Both directions have squared length 25 and their magnitude multisets differ. Hence $d\asymp h$, $E=O(h^4)$ at every such reference. This argument needs cancellation through order three only. The upper estimate forces the reverse order bound.
- **148–150.** The cited result gives $d^9\lesssim E$ from $d\le2s$ and $s^3d^6\lesssim E$. Independently, lines 152–163 imply it by multiplying the new estimate by $(d/s)^5\le32$. Necessity comes from the certified origin pair below. There is no circular dependence on Theorem 2 at zero.
- **152–157.** On $s=1$ every nonzero-reference upper estimate for pairs works directly with the center discrepancy $e$ since the invariant bound is in $e$. If $d^4\le Ce$ fails, take $`d^4>n e`$. Boundedness of $d$ gives $e\to0$. Compactness preserves $s=1$. Equality of the eight limiting invariants implies equality of the complex cubic and $c$, then of the orbit by $W$ or a free sign. Both limits therefore have norm one. A fixed rotation aligns the limits. Near that reference power $k\le4$ suffices, and $d^4\le2^{4-k}d^k$ contradicts the sequence. This also treats exact zero data discrepancies.
- **159–163.** Normalization gives $(d/s)^4\lesssim s^{-9}e$, hence $s^5d^4\lesssim E$. For $`d>0`$ the extra factor is $(d/s)^{\alpha-4}s^{\alpha+\beta-9}\le2^{\alpha-4}$ in the claimed range. At $d=0$ the inequality is immediate. For any $`0<\eta<1`$ choose a double diagonal with norm strictly between $\eta$ and one. Its quartic pair forces $\alpha\ge4$ for any real $\beta$. The origin pair has both $s,d$ proportional to $h$ and forces $\alpha+\beta\ge9$. Equality on either boundary works.
- **166.** The physical scope is accurate. See the wording and PDF corrections below.

## Audit of the two imported arguments

### Normalized invariant estimate

I opened [#3528][qyissue], its [proof][qyproof], [certificate][qycode] and [recorded output][qyout], as well as [#3538][review3538]. I used the review for comparison and checked the derivation independently.

1. **Window to moments, proof lines 9–33.** The full two-list denominator is a product of 48 monic quadratics, each at most 10 on the window. It has degree 96 and bounded coefficients. The numerator has degree at most 94, norm at most $10^{48}E$, and coefficients controlled by interpolation at 95 fixed distinct points. Formal division at infinity is triangular with bounded multipliers. The coefficient of $z^{-k-2}$ for one translated Lorentzian of center $u$ is $\mathrm{Im}(u+i)^{k+1}$ with leading term $(k+1)u^k$. Invert successively, restoring $24$ and the axis factors $3^k,46^k$. This works with repeated centers. The [proposal note][oldproof] lines 45–104 gives the same argument and the reverse comparison for its longer list by Newton identities and $|\prod(z\pm i-u_j)|\ge1$. Its first scan has sixfold repetition. Direct expansion gives $`(N_2,N_3,N_4)/24=(3c,6W,21c^2-12C)`$.
2. **Pivots and limiting secants, lines 35–49.** The first scan bounds discrepancies of $c,W,C$. In $`M_2,\ldots,M_5`$ the successive constant pivots for $A,U,L,D$ are $48432,607848,-7054128,-36634680$. For midpoint variables and $t$ the half-difference of $V$, the remaining half-differences are $kt,O(e),\lambda t$ for $U,L,D$ up to $O(e)$, with

```math
   k=21087/25327,\qquad \lambda=(-788029A+335820c)/11307.
```

   Here $\lambda$ is the source's auxiliary $d$. The half-difference of $AU$ is exactly $A\Delta U+U\Delta A$. Boundedness makes every discarded term $O(e)$. Failure implies $t\ne0$ along a sequence with $e/|t|\to0$, including exact coincidence with different invariants. The midpoint satisfies $6A+3c/2\ge1/2$. Replacing endpoints by the model shifts in $(U,V,D)$ changes divided differences by $O(e/|t|)$. Expand before taking the limit. Both zero and nonzero limiting secants are retained.
3. **Relations, lines 51–59.** I verified all four polynomial identities (1) by coefficient expansion. Their divided differences are

```math
   L-kC-A\lambda,\quad D+\lambda V,\quad
   2AV-kD-\lambda U,\quad 2\lambda D+2CV.
```

   Thus $L=A\lambda+kC$, $D=-\lambda V$, $\lambda U=(2A+k\lambda)V$ and $(C-\lambda^2)V=0$. The seventh quotient after the $L$ substitution has constant $C$ coefficient $2355533759264965759872/641456929$, giving a homogeneous quadratic $C_0$. Set $`L_0=A\lambda+kC_0`$. The sixth and eighth quotients and the linear relation on $U,V$ are linear in $U,V,W$. If $V\ne0$, the matrix determinant and $C_0-\lambda^2$ both vanish, excluded by test one. Hence $V=D=0$. For $\lambda\ne0$ obtain $U=0$, then $W=0$ since the sixth quotient has $W$ coefficient $13117800960$. For $\lambda=0$ test two makes the minor in $U,W$ invertible.
4. **Final elimination, lines 60–68.** With these midpoint entries zero, let $T=t^2$. The averages of relations two and three are

```math
   b_1=\lambda T-C_0L_0-A(-c^3+3cC_0),\qquad
   b_2=L_0^2-k\lambda T-A(4AC_0-T).
```

   The ninth quotient $b_3$ retains its $T$ term. All three are affine in $T$. The minors formed with the first vanish at any common finite solution, even if slopes vanish. I used three times each constant-slope minor, agreeing with [#3538][review3538] at $T=1,4$. Test three excludes their simultaneous vanishing. No division by $T$ or by a possibly zero leading coefficient occurs.

For each binary pair I formed the full homogeneous Sylvester determinant over the rationals, using ascending powers of $c$. At a common nonzero projective root the row matrix annihilates the vector of degree $m+n-1$ monomials. This includes $A=0$. All three determinants were nonzero.

| Forms tested | Degrees | mod 1009 | mod 1013 | mod 10007 |
|---|---|---:|---:|---:|
| $C_0-\lambda^2$ and determinant | 2, 2 | 313 | 106 | 9411 |
| $\lambda$ and minor | 1, 1 | 0 | 777 | 9125 |
| Two final scaled minors | 5, 4 | 295 | 113 | 1291 |

The exact middle value is $-337581488887029856458341860147200/3079273$. The zero residue at 1009 is harmless. I also solved for the power sums using a second basis of invariant monomials. Its final determinant has residues $(128,862,9353)$. This change is expected because a polynomial representative may differ by identities on the tensor locus. Both bases give identical raw moments and valid exclusions.

**Earlier lift, lines 70–85.** The excluded fraction for nine cross differences is at most $`18\arcsin(1/20)/\pi<0.287`$. Projected power sums control the projected cubic uniformly. The disk matching argument and projection bound give one permutation with errors $O(e^{1/3})$ in both coordinates. Square roots cost a factor two in the exponent and an opposite product sign can be moved to a matched small slot. Thus $d^6\lesssim e$ at $s=1$, and scaling yields the cited $s^3d^6$ bound and global factor 8.

### Ninth-order obstruction at zero

I opened [#3438][proposal], its [proof §§3–5 and 9–12][oldproof], [rational verifier][oldcode] and [output][oldout]. The earlier matching enumeration is unnecessary for #3545. As a check on the historical eighth-power statement I independently counted the [136] multiplicity flats using integer elimination on differences from one row. Of $\binom{23}{4}=8855$ choices, 6590, 1670 and 595 independent choices give sizes 5, 6 and 8. Together with injectivity now implied by the normalized lemma, the sorted-center inverse in §8 and the cluster bound give the old exponent. For any fixed matching the linear kernel lies in a finite union of graphs of group actions, hence in a single graph by the measure-zero property of proper subspaces. Norm equivalence on the orthogonal complement and the finite number of matchings give a uniform constant.

- **Lines 193–215.** For $p=(1,t,-1-t)$ and $q=(\sqrt u,\sqrt v,0)$ the other tensor has diagonal $-p$ and identical $q$. The first scan agrees, the second reflects because both surviving signs are free. Its first moment is zero. Extracting even powers of each surviving off-diagonal in the full 24-term polynomial gives the displayed odd moments with divisor $24\cdot46^j$ before sign averaging. The cubic cancels at $u=-(25327/7029)t(t+1)-tv$.
- **Lines 219–247.** I used the exact 18-decimal center and radius $10^{-11}$ from lines 221–229. The Jacobian determinant is about $9.12823520164\times10^{-5}$ and exactly nonzero. Cramer's rule gives the Newton map. Summing absolute coefficients with radius weights gives the following rational checks, with rounded figures for readability.

| Quantity | Computed | Required |
|---|---:|---:|
| Maximum map bound divided by radius | $2.4369978867210816\times10^{-8}$ | $`<0.01`$ |
| Maximum derivative row sum bound | $1.3631547306652199\times10^{-10}$ | $`<0.01`$ |
| Bound on $m_9+0.00122$ in absolute value | $4.907160252510309\times10^{-7}$ | $`<10^{-6}`$ |

The first two also satisfy the tighter rounded ceilings in the [log][log]. The box is closed, the map contracts it into itself, and its fixed point solves the three moment equations exactly. Both radicands are positive and $`-0.38<t<-0.37`$. The two diagonal sign counts differ, so the orbit distance is positive. The ninth moment lies strictly between $-0.001221$ and $-0.001219$. A separate 110-digit diagnostic gives $m_9\approx-0.0012204907087133522$ and the absolute ninth-order profile quotient $0.0021390252726506735$ at detuning $1/8$ and scale $10^{-6}$.

- **Lines 251–266.** The reflected lists cancel all even terms. The first possible odd difference is $2m_9 h^9$. The profile difference has leading term $-2m_9h^9\ell^{(9)}(z)/9!$ and uniform remainder $O(h^{11})$ by smoothness on a compact interval. The derivative cannot vanish throughout the interval since the Lorentzian is analytic and nonpolynomial. This proves the two-sided order and homogeneity gives $d(hA,hB)=h d(A,B)$. Small positive $h$ enforces admissibility.

## Reproduction and controls

Lines 9–30 of the [guide][guide] specify three commands with assertions enabled. I used Python 3.14.7 in a disposable virtual environment instead of the authors' 3.12.3. SymPy 1.14.0, python-flint 0.9.0 and mpmath 1.3.0 matched their relevant versions. I inspected the [log][log], the [39 selected events][events] and the [build header][style]. The trace records the failed early modular test and its correction. It is a partial record. I read the seven PDF pages against the source and inspected their link targets.

| Check | Evidence |
|---|---|
| [Orbit verifier][witness], lines 13–58, 61–90, 92–117 | Correct determinant selection, simultaneous action and doubled coordinates. For each distinct baseline center, the first unequal slope sum multiplies a translated Lorentzian derivative. Those derivatives are linearly independent by their disjoint complex pole pairs. All nine cases, the fixed origin, direction controls and $5^5=3125$ coordinate tests passed. The common division by 16 preserves all equalities and places the examples inside the ball for small perturbations. |
| [Profiles][profiles], lines 10–41, 44–61 | The 48 signed frames duplicate the proper group via negation. The reciprocal recurrence correctly uses $2yv$ and $-v^2$. At $z=2/7$ the discrepancy jets through degree five are supported only at four. Coefficients are approximately $-1.0422792215240084$ and $0.20250303228192126$. At $h=10^{-3},10^{-5},10^{-7}$ all six exact relative errors decrease per scan and satisfy $`<100h^2`$. My partial-fraction expansion and combined-denominator evaluations reproduce every printed digit. |
| [Algebra cross-check][cross], lines 12–95 | SHA-256 matches. The parser reads the moment dictionary. The grid enumerates nonnegative five-indices of total size at most nine times 3, so all floor divisions are exact. The products of binomial polynomials on the rescaled grid give a unit triangular evaluation matrix. Weighted degree bounds imply total degree at most nine. Thus all $8\binom{14}5=16016$ integer comparisons establish polynomial identities. |
| [Algebra cross-check][cross], lines 98–171 | Row evaluation uses $D=(s-V)\lambda$ at offset $s$. The sample $t=1$ suffices for orders 6–8 because their quotients have no $t$ dependence. The final two samples use $T=1,4$. The reported degrees follow by expansion. The code checks the endpoint $(A,c)=(0,1)$ separately. Full determinant results appear above. |

**Transcript.** [verification_output.txt](verification_output.txt) lines 1–66 contain the blob checks, commands and actual outputs. With the original heading and command labels the replay is byte-identical to [the recorded transcript][output]. Both imported certificates also match, ignoring the timestamp line in #3528. Lines 68–108 record deliberate edits to separate disposable siblings. A changed power, unequal lengths and a changed axis each exited 1. Changing the sign of $k\lambda T$ in $b_2$ still exited 0 in the optional cross-check. The last residues changed to $(695,242,9026)$. Nonvanishing alone cannot authenticate the formula. The unmodified formula agrees with the independent endpoint average.

**Independent reproduction.** [verify_review.py](verify_review.py) uses only Python's standard library. No source downloads or third-party tables are embedded. Run from this directory with Python 3.10 or later.

```sh
python3 -I -B verify_review.py
python3 -I -B verify_review.py --pinned-dir /path/to/extracted-repository
python3 -I -B verify_review.py --mutate average
```

The second command checks all ten digests and, if the pinned #3528 `check.py` is beside the README, compares the regenerated coefficients with its parsed table without executing it. The third command is expected to exit 1. No pins are required for the mathematical tests. The verifier builds right-handed frames with cross products, conjugates actual matrices, averages all tangent monomials through the predicted degree under each stabilizer, and checks a nonzero profile coefficient on a scan. It uses different representative tensors, including a 5–12–13 quartic pair. Its grid comparison of 625 two-coordinate and 15,625 three-coordinate sign pairs supplements the analytic sign bound.

For the invariant test, the verifier expands the unnormalized moments in five variables. Exact reduction of every weighted invariant monomial gives ranks $2,3,5,7,14,16,27,36$. To match the published basis it excludes the redundant columns $AD$ at degree 7, $A^2 C,Ac^3$ at degree 8 and $A^2D,AcD,ACV$ at degree 9. All 110 coefficients agree. The second calculation chooses columns by pivot order alone. Both expansions are checked in the original five variables before elimination.

Transcript lines 110–211 show both successful runs. Lines 212–405 show all eight independent controls failing at the intended check. They replace the pair by swapped equivalents, lower its predicted power, break equal lengths, reverse the cubic sign, change [136] to [135], reverse the second average sign, force a common projective root, or move the rational box center by two radii. The tests use explicit failures even under Python optimization. Finite examples are diagnostics. The neighborhood, compactness and sharpness arguments above supply the uniform conclusions.

## Source audit and prior art

I searched the Commons issue tracker and public GitHub issues for both number formats, “cubic-site” and “cubic strain spectra”, checked the problem record and relevant comments, and searched the literature for broadened strain scans, finite-group orbit stability, root multiplicity and sharp inverse powers. I found no earlier solution of this classification or the sharp weighted range in the sources checked. That finding is limited to the material accessible on 21 December 2026.

| Primary source opened | Scope and relationship |
|---|---|
| [#3438][proposal], 19 Dec 07:27 UTC, [note][oldproof] §§3–5, 8–12 | Same physical idealization and finite-moment reduction. Includes local root clustering, the older eighth power away from zero, and the exact ninth-order obstruction. The new contribution uses different signature data for the sharp stratification. |
| [#3528][qyissue], 09:56, [proof][qyproof] §§1–4 and [#3538][review3538], 10:04 | The former supplies the essential normalized lemma and global ninth power. The latter reviews it and discloses follow-up work. Both are credited. |
| [#3545][issue], 10:12, [#3555][later], 10:25 and [#3558][laterreview], 10:32 | The later [sampling proof, line 25][laterproof] explicitly invokes #3545 to transfer the exponents to eleven evaluations. Its contribution is the sampling comparison. #3558 reviews that result. No earlier duplicate appears in this sequence. |
| [Radkevich et al., v2][rad], equations 32–35 | The two electric-field equations are 32–33. Equation 34 contracts the orientation-dependent tensor with strain, and 35 estimates stress needed for discernible splitting. The sign convention can be absorbed in the response tensor. This motivates the model without deriving its two specific axes, equal Lorentzians or stability powers. |
| [Balan and Tsoukanis, v4][balan], Theorem 1.4, p. 5 | Conditional bi-Lipschitz stability for injective selected sorted coorbit measurements of a finite unitary action. The trace-free parts of the two axis projectors supply the windows for sorted centers. The theorem does not address the profile discrepancy. |
| [Beauzamy, 1999][roots] and [Bandeira et al.][bandeira] | Respectively local polynomial-root sensitivity with multiplicity and statistical recovery under group actions. They provide context for established methods. Neither gives these two deterministic line-profile bounds. |
| [McGuigan et al.][stress], publisher abstract, [Liu and Ammari][liu], and [Wang and Zhao][wang] | Additional background from #3438. The first studies [136] **stress** in silicon. The others address band-limited positive point sources and microscopic defect identification, respectively. None supplies a step in #3545. |

## Precise editorial changes

1. **[Proof line 166][lastline], PDF p. 7.** Replace “uniform over each stated class” with “The powers apply at every reference of the indicated type. Local constants and neighborhoods may depend on the reference.” To see why, let

```math
   P(u)=(p,q)=\tfrac18(1+u,1-u,-2,1,1,2),\qquad 0<u<1/4.
```

   This lies strictly inside the ball in the simple $r=0$ class, bounded away from zero. Swapping slots 1 and 2 identifies $P(-u)$ and $P(u)$. Each profile is even in $u$. Along this line $`\|P'\|_F^2=1/32`$ and $|\ell''|\le2$, hence every second derivative in $u$ is bounded by $1/16$. Thus $E(P(u),P(u+h))\le h(u+h/2)/16$ for small positive $h$. At each fixed $u$ the stabilizer is trivial and $d=h/\sqrt{32}$ for all sufficiently small $h$. Even allowing arbitrarily small neighborhoods, a local Lipschitz constant must be at least $\sqrt8/u$ as $h\to0$. Theorem 2 is explicitly local, and the weaker uniform fourth power from Theorem 1 is unaffected.
2. **PDF p. 7, final three file annotations.** The targets `witness.py`, `../README.md`, `../check_output.txt` resolve from the Markdown subdirectory. The PDF lives at repository root. Use the pinned [orbit script][witness], [guide][guide] and [output][output] URLs in the PDF build. The Markdown links already resolve.
3. **Optional reproducibility improvement.** Add an assertion for the two endpoint averages or the published residue triples to the optional cross-check. The sign control above shows why such an assertion adds coverage. The original certificate and the independent verifier already check the averages.

[issue]: https://github.com/OpenRSI-Foundation/physics-commons/issues/3545
[pc]: https://openrsi.foundation/openrsi-physics/#commons/p/PC-90398
[catalog]: https://openrsi.foundation/openrsi-physics/data/commons/p/4519.json
[proposal]: https://github.com/OpenRSI-Foundation/physics-commons/issues/3438
[qyissue]: https://github.com/OpenRSI-Foundation/physics-commons/issues/3528
[review3538]: https://github.com/OpenRSI-Foundation/physics-commons/issues/3538
[later]: https://github.com/OpenRSI-Foundation/physics-commons/issues/3555
[laterreview]: https://github.com/OpenRSI-Foundation/physics-commons/issues/3558
[laterproof]: https://github.com/DTitovAI/physics-commons-research/blob/ef12f20f0c2c300d2579ec8ab16cb73d0b64f9a5/pc-90398-eleven-readings/proof.md#L25
[rad]: https://arxiv.org/pdf/2612.18905v2
[balan]: https://arxiv.org/pdf/2308.11784v4#page=5
[roots]: https://www.cambridge.org/core/services/aop-cambridge-core/content/view/C3E80A1ABD2CB5FFC72C93410E63948E/S0008439500007803a.pdf/div-class-title-how-the-roots-of-a-polynomial-vary-with-its-coefficients-a-local-quantitative-result-div.pdf
[bandeira]: https://arxiv.org/pdf/1712.10163v4
[stress]: https://doi.org/10.1088/0953-8984/12/31/307
[liu]: https://arxiv.org/pdf/2212.00536v1
[wang]: https://arxiv.org/pdf/2612.12630v1
[proof]: https://github.com/DelicateNorman/pc-90398-local/blob/8ded2e23eabeefb48565122b41b801cf137d1891/submission/proof.md
[pdf]: https://github.com/DelicateNorman/pc-90398-local/blob/8ded2e23eabeefb48565122b41b801cf137d1891/proof.pdf
[lastline]: https://github.com/DelicateNorman/pc-90398-local/blob/8ded2e23eabeefb48565122b41b801cf137d1891/submission/proof.md#L166
[witness]: https://github.com/DelicateNorman/pc-90398-local/blob/8ded2e23eabeefb48565122b41b801cf137d1891/submission/witness.py
[profiles]: https://github.com/DelicateNorman/pc-90398-local/blob/8ded2e23eabeefb48565122b41b801cf137d1891/submission/profiles.py
[cross]: https://github.com/DelicateNorman/pc-90398-local/blob/8ded2e23eabeefb48565122b41b801cf137d1891/submission/crosscheck.py
[guide]: https://github.com/DelicateNorman/pc-90398-local/blob/8ded2e23eabeefb48565122b41b801cf137d1891/README.md
[log]: https://github.com/DelicateNorman/pc-90398-local/blob/8ded2e23eabeefb48565122b41b801cf137d1891/log.md
[output]: https://github.com/DelicateNorman/pc-90398-local/blob/8ded2e23eabeefb48565122b41b801cf137d1891/check_output.txt
[style]: https://github.com/DelicateNorman/pc-90398-local/blob/8ded2e23eabeefb48565122b41b801cf137d1891/style.tex
[events]: https://github.com/DelicateNorman/pc-90398-local/blob/8ded2e23eabeefb48565122b41b801cf137d1891/trace/actions.jsonl
[oldproof]: https://github.com/DelicateNorman/cubic-strain-spectra/blob/7d7ea4853beac57597ad5400343579116e85e750/proof.md
[oldcode]: https://github.com/DelicateNorman/cubic-strain-spectra/blob/7d7ea4853beac57597ad5400343579116e85e750/verify.py
[oldout]: https://github.com/DelicateNorman/cubic-strain-spectra/blob/7d7ea4853beac57597ad5400343579116e85e750/check_output.txt
[qyproof]: https://github.com/QingyunQian/OpenProblemHunter/blob/a08a9a0a39f65cb2b406affed41487200d0dbec8/problems/PC-090398-strain-moments/proof.md
[qycode]: https://github.com/QingyunQian/OpenProblemHunter/blob/a08a9a0a39f65cb2b406affed41487200d0dbec8/problems/PC-090398-strain-moments/check.py
[qyout]: https://github.com/QingyunQian/OpenProblemHunter/blob/a08a9a0a39f65cb2b406affed41487200d0dbec8/problems/PC-090398-strain-moments/check.txt
[tree]: https://api.github.com/repos/DelicateNorman/pc-90398-local/git/trees/8ded2e23eabeefb48565122b41b801cf137d1891?recursive=1

VERDICT: Minor issues only
