# An upper bound from the order of square-lattice bridge heights

**Partial Result for PC-015458**  
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and scope

Count nearest-neighbour walks in \(\mathbb Z^2\) with all vertices distinct, starting at zero, with the order of steps retained and no condition on the endpoint. Write \(c_n\) for their number, \(c_0=1\). Splitting at a fixed time gives submultiplicativity. Thus \(\mu=\inf_{n>0} c_n^{1/n}=\lim c_n^{1/n}\) by Fekete's lemma, and \(2\le\mu\le3\) by directed walks and the prohibition on immediate reversals. Write \(x=1/\mu\), \(w(\omega)=x^{|\omega|}\). Use natural logarithms unless a base is indicated.

**Theorem.** Let \(S(R)\) be the total weight of all such walks of horizontal span at most \(R\), without any length restriction. With \(L=2+\lceil\log_2(2+R)\rceil\),
\[
 \log S(R) \le C L^{5/2}(1+\log L)^2.                         \tag{1}
\]
In particular, at **every** \(n\ge 3\),
\[
 0\le \log(c_n/\mu^n)
 \le C(\log n)^{5/2}(1+\log\log n)^2.                       \tag{2}
\]
Constants denoted by \(C,c\) are absolute positive constants that may change from line to line.

**Provenance.** The [live question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015458/) asks for a limit with a finite positive amplitude. [Counting and displacement of square-lattice self-avoiding walks, v2](https://arxiv.org/abs/2612.12470v2), Theorem A and §2, gives an all-length \(\exp(C\sqrt{\log n})\) bound on the logarithm and uses ordering on alternate branches. A stronger benchmark appears in [Growth of the renewal function for square-lattice bridges, v2](https://zenodo.org/records/25478353), here called [G]. Its Lemma 3.1 gives \(C\log^5(3R)\) for the log of the bounded-span mass. This is the companion to [The ratio limit for self-avoiding walks on the square lattice](https://zenodo.org/records/25477912). These are preprints.

The reflection matching, its use with a fixed bridge and with a first renewal in a window, and the marking by two levels are prior techniques from [G], especially §2, §6 and the section “Turns next to a fixed bridge”. Sections 2–5 below supply the required versions with proofs. We need neither the main renewal growth theorem of [G] nor a ratio limit. The new argument uses a threshold in **renewal mass**. It replaces certain turns by independent bridge heights, controls the resulting order errors, and takes one ordered representative per connected component of the remaining turns. A second estimate discards the fixed bridge at those turns. Summing the better estimate pays for the scales where renewal growth is slow. See §§6–10. The only planar topology input is the Jordan curve theorem in its polygonal separation form.

The right side of (2) is \(o((\log n)^3)\). A polynomial correction would need \(O(\log n)\). The theorem leaves open even that bound and gives neither the coefficient \(11/32\) nor convergence after subtracting \((11/32)\log n\).

## 2. Renewal preliminaries

Use \(X\) for the horizontal coordinate and \(Y\) for the transverse coordinate. A nonempty positive bridge satisfies \(0<X_i\le X_n\) for \(i>0\). Its height is \(X_n\). Negative bridges are defined by reflection. A positive bridge factors uniquely into pieces, the nonempty bridges with no proper bridge factorization. Indeed a line \(X=a+1/2\) crossed exactly once gives a cut just before the crossing, and conversely a concatenation gives such a line. Use all interior cuts. Concatenation in the same direction introduces no intersection because the next bridge leaves its starting level strictly. Empty strings have weight one.

The sum of critical weights of positive pieces equals one. For \(0<z<x\), summation of all ordered strings is finite since \(\sum c_n z^n<\infty\). The sum over pieces at \(z\) is therefore less than one. Increase \(z\) to \(x\). If the limiting sum were strictly less than one, the total weight of bridges would be finite. To see the contradiction, decompose a walk with \(X_i>0\) for \(i>0\) at its last maximum, then the last minimum of the remainder, and continue alternating until the end. This gives alternating bridges with strictly decreasing positive heights. After any cut the tail is strictly on the inner side of that extremum and cannot reach the preceding opposite extremum. The bridges determine the walk. If \(u_j\) is the positive bridge mass at height \(j\), the total strict half-plane mass would be at most \(\prod_{j\ge1}(1+u_j)<\infty\). Cut an unrestricted walk at its first minimum, read the first part backwards and prepend a positive horizontal step to the second. This gives two strict walks, including a possible empty first walk, and recovers the input by deleting the added step and rejoining. This would give finite total mass, whereas \(c_n x^n\ge1\).

Take independent pieces with these probability weights, and let \(H_i\) be their heights, \(S_j^*=\sum_{i=1}^j H_i\), \(S_0^*=0\). For \(r\ge1\) put
\[
 U(r)=\sum_{j\ge0}\Pr(S_j^*\le r),\qquad
 A(r)=(\mathbb E\min(1,H_1/r))^{-1}.
\]
Here \(U\) is exactly the mass of bridges of height at most \(r\), including the empty string. Extend both functions by 1 on \([0,1)\). We have
\[
 U(r)\asymp A(r),\quad 1\le A(r)\le r,\quad
 A(r)\le A(ar)\le aA(r)\quad(a\ge1,\ r\ge1).                 \tag{3}
\]
Indeed \(\Pr(S_j^*>r)\le j/A(r)\) by truncating each summand at \(r\). Sum the lower bound for \(\Pr(S_j^*\le r)\) up to \(A(r)/2\). For the upper bound use \(\Pr(S_j^*\le r)\le e(\mathbb E e^{-H_1/r})^j\) and \(1-e^{-v}\ge (1-e^{-1})\min(1,v)\). The remaining claims follow directly. Also, for any interval of length \(a\ge0\), the bridge mass with height in the interval is at most \(U(a)\). Stop at the first renewal in the interval, then use independence of subsequent pieces. This estimate permits atoms.

## 3. The planar matching used below

For an internal vertex \(i\), let \(F_i\) reflect the path after \(i\) in \(X=X_i\). On the word of increments it negates subsequent horizontal increments. The operations are commuting involutions and preserve the sign \(\sigma_i=\operatorname{sgn}(Y_{i+1}-Y_{i-1})\) at every index. Where both original and reflected paths are simple the sign is nonzero. Two horizontal steps would backtrack in one path, and opposite vertical steps would already backtrack.

### 3.1. Two reflections

Let \(Z\) be a positive bridge of height \(h\). Suppose \(0<i<l<n\), \(F_iZ,F_lZ\) are simple, \(t=X_i\) is a prefix maximum and \(u=X_l\) a suffix minimum. Then \(F_i F_l Z\) is simple if \(u\le t\). For \(u>t\) it suffices that the signs agree, \(h<2u\), and
\[
 a\le i,\ X_a\ge 2t-u\quad\Longrightarrow\quad
      X_c\ge 2t-h\ \text{for all } a\le c\le i.              \tag{4}
\]

Here is the separation argument. Reflect all of \(Z\) in \(X=t\) to form \(J\). The three successive arcs of the proposed image are \(P=Z[0,i]\), \(J[i,l]\), and \(Q=Z[l,n]-(2(u-t),0)\). Simplicity of the single reflections gives \(P\cap J[i,n]=\{J_i\}\) and \(Q\cap J[0,l]=\{J_l\}\). Only \(P,Q\) can cause a problem. For \(u<t\) their horizontal ranges are disjoint, and for \(u=t\) these are disjoint portions of the original simple path.

Suppose \(u>t\) and choose a common lattice vertex \(z\) of \(P,Q\). Intersections of square grid arcs always give a common vertex. Then \(v=2t-u\le X(z)\le t\) and \(z\notin J\) by the two single-reflection tests. Extend \(J\) by the horizontal rays to the right from its start and to the left from its end. This gives a proper simple line by the bridge extrema, separating the plane into two sides. The portion of \(P\) from \(z\) to \(i\) stays at or above horizontal coordinate \(2t-h\) by (4), and \(Q\) stays at or above \(v\ge2t-h\). Both remain strictly to the left of \(2t\) since \(h<2u\).

Stop that portion of \(P\) a small distance before \(i\) and translate it horizontally a still smaller distance to the left. It now avoids \(J[0,i]\), which lies in \(X\ge t\), and remains disjoint from \(J[i,n]\) and the added rays by compactness and the preceding bounds. The end of the left ray is already excluded by the single-reflection test. Start the part of \(Q\) leading to \(z\) just after \(l\) and shift it slightly to the right. It avoids \(J[l,n]\) in \(X\le v\), and the rest of the line by the other single-reflection test and the ray bounds.

For positive signs the first shifted arc is on the left of oriented \(J\) near \(i\). An incoming north step is shifted west, and an incoming east step approaches the west-to-north turn of \(J\) from the west. The second is on the right near \(l\). An outgoing north step is shifted east, and an outgoing east step leaves the north-to-west turn towards the east. These cases exhaust the possibilities by the extremum constraints and simplicity. Negative signs reverse both sides by transverse reflection. The two shifts of \(z\) must however be on the same side for small shifts, since \(z\) is off the line. This contradiction proves the claim.

### 3.2. Injection in a window

Consider simple walks strictly positive in \(X\) after time zero. Write \(P=\max X\), \(j\) for its last occurrence, \(e=X_n\). Fix integers \(k>s\ge0\), a length and a sign at \(j\). Require
\[
 0<j<n,\quad k\le P\le k+s,\quad e<k,\qquad
 X_a\ge k-s \ \Longrightarrow\ X_b\ge e\quad(b\ge a).      \tag{5}
\]
There is an injection into bridges by a reflection at some prefix maximum \(p=X_i\ge k\) of the specified sign, with \(i\le j\). The output has height \(2p-e\).

Use a bipartite matching with these walks on the left and all bridges of that length on the right. In increasing order of the internal times \(i\), match all still free sources to still free simple images under the indicated test. Such images are bridges since the tail lies in \([2k-P,2p-e]\) and \(2p-e>p\). A round has no conflicts by involutivity.

To verify success, for any source \(\alpha\) and any suffix maximum \(l\) of the given sign such that \(Z=F_l\alpha\) is a target, maintain the invariant that while \(\alpha\) is free, \(Z\) stays free through all rounds preceding \(l\). Suppose it first fails in round \(i<l\), when \(\gamma=F_i Z\) takes \(Z\). In \(Z\), \(t=X_i\ge k\) is a prefix maximum and \(u=X_l\le k+s\) is a suffix minimum. If \(u>t\), \(2t-u\ge k-s\), so (5) for \(\gamma\), whose endpoint coordinate is \(2t-h\), gives (4). Also \(2u-h\) is the positive endpoint coordinate of \(\alpha\). Thus §3.1 makes \(Z'=F_i\alpha=F_l\gamma\) simple. It is a target since \(\alpha,\gamma\) agree through \(i\) and \(\alpha\) satisfies (5). Time \(l\) is a suffix maximum of \(\gamma\) of the same sign. The invariant before round \(i\) for \((\gamma,Z')\) makes \(Z'\) free. Hence \(\alpha\) would have matched in that round. This proves the invariant by simultaneous induction. At \(j\) reflection always works, since the reflected tail is strictly beyond the peak. This proves the injection. It applies to any subclass satisfying (5).

## 4. Two estimates on turns

A turn is a simple concatenation of bridges of opposite directions, allowing empty arms. The direction of each in the original order is fixed. Call the lesser height \(b\), the greater \(t\), and fix the side of \(b\), assigning ties to the first arm. Orient the axis so that the original first arm is positive. For nonempty arms, in the forward reading the junction is the last maximum, and in the reverse reading it is the first maximum, as the second original arm leaves the junction strictly. In each application of §3.2 we use the **last** maximum of the walk as read, even if the junction itself is the first. After inversion the reading convention recovers the junction. Fixing or storing the sign costs a factor of two.

### 4.1. A fixed neighbouring bridge

Let \(0\le b\le t\le M\), and keep a prescribed adjacent bridge of height \(y\ge M\) beyond the shorter arm, continuing that arm away from the junction. Require that the turn together with this fixed bridge be simple. Sum only the weights of the two variable arms. For \(b=0\), or separately for each dyadic class \(d\le b<2d\), \(d=1,2,4,\ldots\), the mass is at most \(C A(M)\) for \(M\ge1\). More precisely it maps with bounded multiplicity to bridges of height \(h\le 2M+1\) satisfying
\[
                       |h-t|\le b+1,                       \tag{6}
\]
with input weight at most \(\mu\) times the output weight. The bound is uniform in the fixed bridge.

For zero use the longer bridge itself. Otherwise read from the fixed end, orient the first arm positively and prepend one positive step. The fixed part ends at \(a=1+y\), the peak is \(P=a+b\) and the endpoint coordinate is \(e=a+b-t\in[1,a]\). The extra step ensures positivity even under reversal. Partition \(P\) in this class into at most four integer windows \([k,k+s]\) of width \(s\le\lfloor d/2\rfloor\), \(k-s>a\). Once \(k-s\) is reached the remainder stays at least at \(e\), since the first variable arm stays at least at \(a\) and the second ends at its minimum. Apply §3.2. The reflecting point is after the fixed prefix and \(2k-P>a\), so the transformed tail lies strictly above \(a\). Remove the fixed prefix including its added step and prepend a step to the variable part. This covers possible earlier returns to \(a\) in reverse reading. The resulting bridge has height \(1+b+t-2(P-p)\), with \(0\le P-p\le d/2\), proving (6). Given the fixed prefix, window and sign, undo the last change and the injection. This proves the assertion by (3).

### 4.2. A turn without a fixed neighbour

For \(d\le b<2d\), \(t\le M\), the turn mass alone is at most
\[
 C A(M)\log(3d)\,v_d,\qquad
 v_d=\Pr\{S_j^*\in[d/2,4d]\text{ for some }j\ge1\}.           \tag{7}
\]
Moreover
\[
 v_d\le C\log\!\big(A(16d)/A(d/4)\big)                     \tag{8}
\]
for \(d\ge4\). For (8), stopping at the first such renewal and appending strings of height at most \(d\) gives
\(v_d U(d)\le U(5d)-U(d/4)\). The stopping rule makes the split of each resulting string unique. To estimate the difference, mark an increment in each string of total height in \((d/4,5d]\) with coefficient \(4H_i/d\). These coefficients sum to at least one. Both outside strings have mass at most \(U(5d)\). With \(f(a)=\mathbb E[H_1{\bf1}_{H_1\le a}]\), this gives
\[
 v_d U(d)\le U(5d)-U(d/4)
 \le U(5d)^2\,4 f(5d)/d .
\]
Now \(f(5d)/(16d)\le A(8d)^{-1}-A(16d)^{-1}\), so division by \(U(d)\) proves (8) using (3) and \(1-1/z\le\log z\) for \(z\ge1\).

For (7), read from the end of the longer arm to the peak and down the shorter, again prepending one step. Thus \(P=t+1\) and \(e=P-b>0\). Let \(s=\lfloor d/16\rfloor\) and partition the positive integers into consecutive windows \([k,k+s]\). In the window containing \(P\), \(k>s\) and \(e<k\). Temporarily unfold at the last peak \(j\). In that bridge let \(q\) be the **first** renewal height in this window. It exists because \(P\) is a cut height. If \(q=P\) keep this unfolded bridge.

If \(q<P\), group \(P-q\) in a dyadic interval \([l,2l)\). Cover the possible peaks there inside the original window by at most four integer subwindows \([k',k'+s']\) with \(s'\le l/2\), \(k'-s'>q\). Between the first hit of \(k'-s'\) and \(j\) the path stays above \(q\) by the temporary cut. After \(j\) it stays at least at \(e\). Apply §3.2 on the source, fixing \(q,l\) and the subwindow. The reflection occurs after the cut at \(q\) and no later than \(j\). Its new tail stays above \(q\) since \(2k'-P>q\). Thus all cut tests through \(q\) agree with the temporary unfolding. The output recovers \(q\) as its first renewal in the original window.

In both cases the output height \(h=2p-e\), with \(p=P\) in the direct case, satisfies \(d-2s\le h-k\le 2d+s\), \(h\le 2M+1\), \(d/2\le h-q\le4d\). Given \(d,h\) only boundedly many original windows are possible since they have \(s+1>d/16\) integers. The direct case inverts at the cut of height \(q\). In the other case there are \(O(\log(3d))\) choices for \(l\), then boundedly many labels and a unique inverse. The one added step costs \(\mu\). Reverse the **order of the complete pieces** of each output. This preserves total mass bijectively, and a partial sum of heights now visits \([d/2,4d]\). Stopping there and summing the rest gives \(v_d U(2M+1)\), proving (7).

## 5. A group of branches and the mass of its middle parts

Fix a dyadic \(D\ge16\). Consider \(k\ge1\) consecutive alternating branches of heights in \([D,2D)\) in the strict half-plane decomposition. Their heights decrease strictly. Let \(Z_k(D)\) be the mass of simple such strings with prescribed initial direction, rooted at zero. Write
\[
 A=A(D),\qquad \eta=\log(A(4D)/A(D)),\qquad 0\le\eta\le\log 4.
\]
In each branch use the bridge direction as positive. Independently sample a real level at distance uniformly in \([D/8,D/4]\) from each end towards the other. Select the pieces containing those levels, using intervals of renewal heights. Endpoint ties have probability zero. Call the entire string from the first selected piece through the last the **middle block**. Its height is at least \(D/2\). The two outside strings, called remainders, have heights at most \(M=D/4\). Their concatenation across a junction is a turn.

Here and below a block records its full path. We can bound the marking probability by a coefficient depending on the block alone. For one selected piece of height \(a\) use \(8a/D\) (bound one of the two level tests). For distinct selected pieces of heights \(a,b\) use \(64ab/D^2\) by independence of the levels. Each entire block is restricted to height in \([D/2,2D]\). Summing weights times coefficients over blocks gives at most
\[
 C\left(\frac{f(2D)}D + U(2D)\frac{f(2D)^2}{D^2}\right)
            \le C\eta/A.                                   \tag{9}
\]
Indeed the pieces strictly between two different selected pieces make an arbitrary bridge string. Also \(f(2D)/(4D)\le A(2D)^{-1}-A(4D)^{-1}\) and \(Af(2D)\le 2D\). For the first and last exterior remainders the cost is at most \(C A\) each.

For the upper bounds we sum over these weighted blocks and the remainders as distinct factors. Initially condition on all blocks. Each junction uses a disjoint pair of remainders. We may keep the avoidance with the block adjoining the shorter remainder, as in §4.1, or drop that test as in §4.2. All required subpaths were simple in the input. Discard all other avoidance constraints and the branch height restrictions except the order tests explicitly retained below. This is an upper bound since the marking probabilities summed to one before relaxation and the data reconstruct the path by concatenation.

For later use the same argument with §4.1 on all edges gives the following bound, where \(L\ge 2+\log_2 D\):
\[
              Z_k(D)\le C^k A(\eta L)^k k^{-k/3}.            \tag{10}
\]
Indeed split each junction by the side of its shorter arm, then group **all** dyadic sizes including zero, at most \(C L\) classes in total. For a fixed block the turn mass is \(\le C A L\). Select the interior branch indices \(2,5,8,\ldots\le k-1\). Retain only the strict order of these heights. Integrate all turns not incident to a selected branch at the uniform cost. Each selected height now uses just its own block, possibly the two adjacent blocks, and its two turns. These triples of block indices are disjoint. The remaining factors are independent under normalized product weights. There are boundedly many laws according to the local choices of sides and directions, since we have summed over dyadic sizes. Within a type of \(r\) selected vertices the required strict order costs at most \(1/r!\) by symmetry, including in the presence of ties. With at most \(J\) types and \(p\) selected vertices, \(\prod r!\ge p!/J^p\). Since \(p\ge k/3-O(1)\), this yields (10) using \(p!\ge(p/e)^p\). Here and below constant factors to the power \(k\) absorb finitely many orientation choices, polynomial factors in \(k\), and fixed numerical constants. The unsimplified mass factor is \(C^k A^2(\eta/A)^k(AL)^{k-1}\).

## 6. Choosing a threshold by renewal mass

For the proof of (1) use \(L=2+\lceil\log_2(2+R)\rceil\) and \(16\le D\le R\). We may assume \(L\) large since bounded spans have finite mass by the decomposition of §2. By (10) the sum over \(k>L^6\) is at most \(C A\) for all sufficiently large \(L\). Henceforth \(1\le k\le L^6\). Use
\[
 K=L^{40},\qquad
 m=m_D=1+\#\{d\text{ dyadic},\ 1\le d\le D,\ A(d)>A(D)/K\}.
\]
Call a turn **small** when \(b=0\) or its dyadic class \(d\le b<2d\) satisfies \(A(d)\le A(D)/K\). All other turns are called **large**. Let \(B\) be the largest qualifying small positive dyadic \(d\le D\), or zero if none. Thus every small turn has \(b<2B\) when \(B>0\).

Fix the small or large designation and the side of the shorter arm at each of the \(k-1\) junctions, without specifying the individual dyadic sizes. There are at most \(4^{k-1}\) possibilities. With a fixed adjacent block, §4.1 bounds the integrated cost per small turn by \(C A L\), per large turn by \(C A m\). Two additional facts are essential.

1. If for a small turn only the longer height is needed, we can **replace** it by a height \(h\) independent of the fixed block, within error \(3B\). In the sum with any retained height tests, enlarge the tests to permit this error. By (6), bounded multiplicity per class and at most \(C L\) classes, use the measure \(C L\) times the bridge weights up to height \(2M+1\). For \(B=0\) use the actual longer bridge, with zero error. The normalized bridge law, when \(B>0\), assigns every interval of length \(c_0 B\) mass at most \(C_{c_0}/K\) for any fixed \(c_0>0\), by (3), the interval estimate of §2 and \(U(2M+1)\asymp A\). If both arm heights are needed, the same replacement works with the shorter height replaced by zero, with error at most \(2B\) on that side. This uses the same single image and the same cost for the pair.
2. For large turns **without** a fixed block the total cost is at most \(C A L(1+\log L)\). Indeed (7) and (8) apply. The large dyadic \(d\)'s up to \(D\) form a terminal interval with first value \(d_0\), if nonempty. Their \(v_d\)'s sum to \(O(1+\log K)\) since the logarithmic increments in (8) overlap a bounded number of times and \(A(16D)/A(d_0/4)\le64K\) by (3). The at most two sizes below 4 can be charged directly.

We have \(m\le C L\). For summation over \(D\) we claim
\[
        \sum_{16\le D\le R,\ D\ {\rm dyadic}}\eta_D\,m_D
                        \le C L (1+\log L).                  \tag{11}
\]
For the extra 1 in \(m_D\), sum the two-step logarithmic increments directly. For each fixed dyadic \(d\), the contributing \(D\ge d\) satisfy \(A(D)<K A(d)\) and form an interval. The sum of \(\eta_D\) there is at most \(2\log(4K)\) by telescoping, since the final \(4D\) increases \(A\) by a factor at most four. There are \(O(L)\) choices for \(d\).

## 7. An order estimate with small additive errors

Here is the probability calculation for the replacements. Suppose \(p\le k\le L^6\) independent real variables \(T_1,\ldots,T_p\) have at most \(J\) types, with identical laws within each type. Some positions are designated diffuse, meaning their laws put at most \(C/K\) in each interval of length \(48B\). Suppose either

* no two successive positions are both undesignated, or
* all positions of a given type have the same designation, and we require order only within types, with **exact** strict order for every undesignated type.

In the first case require that the variables admit corrections of absolute size at most \(6B\) making them strictly decreasing. In the second allow such errors within diffuse types. In either case the probability is at most
\[
                             C_J^k k^{-p}.                   \tag{12}
\]
Constants can depend on the absolute interval bound. For \(B=0\) no diffuse assumption is needed, by the ordinary strict-order argument.

For \(B>0\), consider the ordered list in the first case, or the separate lists of diffuse types in the second. Mark consecutive pairs at distance at most \(24B\). Each such pair involves a diffuse variable, so has probability at most \(C/K\) by conditioning on the other. For a given pattern, let \(r\) be the number of positions incident to marked pairs. There is a disjoint matching of marked pairs of size at least \(r/3\). Indeed each maximal run on \(a\ge2\) vertices admits \(\lfloor a/2\rfloor\) disjoint edges. Their events cost at most \((C/K)^{r/3}\) for large \(L\). On the remaining positions strict order of the **uncorrected** variables is necessary within each type. To see this, a remaining position with a successor in its original list must exceed that successor by more than \(24B\), since the allowable corrections cannot reverse such a gap. Its corrected gap exceeds \(12B\), enough to keep its uncorrected value above every later uncorrected value. Exact lists already have the required order.

The test on the remaining positions is independent of the disjoint pair events. It costs at most \(J^{p-r}/(p-r)!\le C_J^k k^{-(p-r)}\), using \(k^j/j!\le e^k\). Since \(K=L^{40}\ge k^3\), summing at most \(2^k\) patterns proves (12). This calculation requires no independence of the errors. We test only the existence of suitable corrections.

## 8. Retaining the fixed blocks

Let \(s\) be the number of small junctions and \(g=k-1-s\) the number of large ones. For a fixed designation and choice of sides the weight is at most
\[
 C^k A\eta^k L^s m^g
       k^{-\max\{k/3,\,s\}}.                                \tag{13}
\]

First use exactly the selection every third branch of (10), now grouping over the small or large class specified at each junction. The uniform costs are \(C A L,C A m\). Only the finite local designation and orientation types matter in the order argument. This proves (13) with exponent \(k/3\).

For the other exponent, replace **both** heights at each small junction by the rule of §6, after dropping order constraints except those we will use. To make this precise, for every input the approximate branch heights are its block height plus the two incident remainder heights, using the replacement values at small turns. At a free end use the true exterior remainder. The true branch heights are within \(6B\) of these values. Thus the original order implies the corrected order test of §7. With blocks and all other data fixed, the weight mapping at the small turns is bounded fibre by fibre by the product of the measures in §6. Its target factors no longer use either adjacent block. One can retain the necessary order test on the images. This step removes the dependence across small junctions.

Delete the small edges of the path on the \(k\) branch indices, leaving \(s+1\) connected components. Orient each deleted edge towards the branch receiving the **longer** remainder. Each component receiving at least one such arrow selects a vertex receiving one, choosing the leftmost if necessary. A component receiving none selects its leftmost vertex. These choices depend only on the fixed designations and sides. In their spatial order the selected vertices inherit the decreasing order test. No two consecutive components can both receive no arrow, as the edge between them points to one.

Integrate all large turns not incident to a selected vertex at their uniform cost \(C A m\), conditional on the blocks. The remaining large-turn factors use only their incident blocks within the component. Each selected height therefore involves at most its own and its immediate neighbours' blocks, its incident large turns, possible free remainders and the incoming independent replacement heights. Outgoing small edges add zero. An image on a small edge occurs in at most **one** selected height. Factors unused by selected heights can be integrated out. This leaves a product of independent groups. Their total mass before the order test is at most
\[
 C^k A^2(\eta/A)^k (A L)^s(A m)^g .
\]
For clarity, a uniform cost for an unused turn is taken as a constant upper bound, removing the turn before integrating blocks. For a used turn we keep its actual conditional measure and bound the total mass of the entire group using the same uniform cost. Normalization is of the actual groups, ignoring zero-mass cases. In particular we never normalize a conditional measure and then assume the law of its block is unchanged.

The selected heights have a bounded number of types. Retained local data consist only of directions, incident edge designations and sides, and whether a free end is present. The other blocks in a long component were integrated out with constant bounds. For a component receiving an arrow the selected height contains an independent normalized bridge height from §6 and hence has the diffuse bound when \(B>0\). Apply the first case of (12) with \(p=s+1\). This proves (13) with exponent \(s\), including when the two exterior remainders belong to the same branch. Taking the better of the two tests gives (13).

As \(m\ge1\) and \(m\le C L\), for \(a=\max\{k/3,s\}\) we have
\[
 L^s m^g \le C^k (L m^2)^a,\qquad
 \eta^k\le C^k \eta^a.
\]
For \(s\ge k/3\) use \(g\le 2s\), and for \(s<k/3\) use \((m/L)^{k/3-s}\le C^k\). Consequently the sum over designations and \(k\le L^6\) is at most \(C A\exp(C\eta L m^2)\). For example, a term \(C^k (u/k)^a\), \(k/3\le a\le k\), is bounded by \(\max(1,(C' u/k)^k)\) for \(k\le C' u\) with \(C'\) large, and by \(2^{-k}\) beyond a sufficiently large constant multiple of \(u\). The sum is \(O(\exp(C''u))\) by \(k!\le k^k\). Include the empty group and the tail from (10) to obtain
\[
 \log\left(1+\sum_{k\ge1}Z_k(D)\right)
                  \le C\big(L+\eta L m^2\big).              \tag{14}
\]

## 9. A second estimate for the same group

For the large junctions discard avoidance with the fixed block, and use §6 item 2. Select the even interior indices \(2,4,\ldots\le k-1\). No edge touches two selected vertices. At a small edge incident to a selected vertex distinguish two cases.

* If the selected vertex has the shorter arm, retain the **true** two-arm measure with the avoidance test against that vertex's own block. Its other block is unused. Only the shorter height enters the selected sum.
* If it has the longer arm, use the independent replacement from §6. The shorter height is unused. This removes dependence on the other vertex's block.

Integrate turns not incident to selected vertices first at their uniform upper bounds. Each selected vertex now has its own group, with its own block and its two incident turn factors. Large turns have no block dependence and can be kept exactly. The same normalization procedure as in §8 yields independent groups with a bounded number of local types. Those with any replacement are diffuse if \(B>0\), and all other heights are exact. Use the second case of (12) within types. It costs at most \(C^k k^{-k/2}\), since there are \(\lfloor(k-1)/2\rfloor\) selected vertices. This time we bound every turn by \(C A L(1+\log L)\). After summing the at most \(4^{k-1}\) assignments the result for \(k\le L^6\) is
\[
 Z_k(D)\le C^k A\big(\eta L(1+\log L)\big)^k k^{-k/2}.
\]
Summing as before, and again using (10) beyond the cutoff, gives
\[
 \log\left(1+\sum_{k\ge1}Z_k(D)\right)
               \le C\big(L+\eta^2 L^2(1+\log L)^2\big).      \tag{15}
\]
The distinction between the two treatments of small edges matters. Applying the fixed-block estimate indiscriminately at both sides of an unselected vertex could leave two selected heights coupled to its block.

## 10. Summing over scales and consequences

Take the smaller of (14) and (15), using the geometric mean on the terms beyond \(L\). Since \(\eta\le\log4\), the bound at one scale is at most
\[
 C L+C\eta m_D L^{3/2}(1+\log L).
\]
By (11) the sum is \(O(L^{5/2}(1+\log L)^2)\). Heights below 16 contribute only an absolute constant to the log by the product in §2. Branches of a given dyadic class occur consecutively. Ignoring avoidance between classes, their group bounds multiply. The incoming direction is determined by the preceding branches and either direction has the same bound by symmetry. We have proved the asserted bound for strict half-plane walks of span at most \(R\).

The first-minimum split of §2 increases the span bound to at most \(R+1\) on each part, at cost \(\mu\) for the added step. This proves (1) with a change of constant. Every \(n\)-step walk has span at most \(n\). Together with submultiplicativity this gives (2).

Two consequences clarify the scope.

* For two independent uniform \(n\)-step walks the probability of meeting only at the common start is \(q_n=c_{2n}/c_n^2\), by reversal and concatenation at their midpoint. Thus \(-\log q_n\le 2\log(c_n/\mu^n)\) obeys the same improved bound. The desired asymptotic would require \(n^{11/32} q_n\to 2^{11/32}/A_{\rm amp}\). This estimate is far from that scale.
* If, additionally, \(A(2^j)/A(2^i)\ge c\,2^{\alpha(j-i)}\) for every \(j\ge i\ge0\) with fixed \(c,\alpha>0\), then \(m_D=O(1+\log L)\). Formula (14) alone yields \(O(L^2(1+\log L)^2)\) for \(\log S(R)\). This is a **conditional** corollary. No such growth hypothesis is used for (1)–(2). The function \(A(r)\) measures bridge renewal and is unrelated to the conjectural amplitude \(A_{\rm amp}\).

## 11. A length cutoff and prescribed-length bridges

The same estimates yield a two-sided comparison for a restricted class at the connective constant. Let \(b_n\) be the number of positive bridges of length \(n\), and set \(F(n)=(2+\log n)^{5/2}(1+\log(2+\log n))^2\) for \(n\ge1\). Then
\[
 0\le -\log(b_n x^n)\le C(1+\log n)F(n).                    \tag{16}
\]
We give details because the height sums in (1) alone do not supply a lower bound at any prescribed length. We use the truncated piece law and the hitting argument of [Counting and displacement, §§2.2 and 5.1](https://arxiv.org/abs/2612.12470v2).

For integer \(m\ge 4\), let \(z_m\) be the unique positive root of
\(\sum_{\xi\ {\rm piece},\,|\xi|\le m} z_m^{|\xi|}=1\).
The polynomial increases strictly, the single positive step is a piece, and §2 gives \(x\le z_m\le1\). Use this distribution on pieces and write \(U_m,A_m\) for the resulting functions. All renewal estimates in §§2, 4, 5 and 6 apply with the same constants because they used only a probability law of positive integer heights. We claim
\[
                      \log(c_n z_m^n)\le C F(n)
                      \quad(1\le n\le m-2).                 \tag{17}
\]

Here is the length bookkeeping for that claim.

* The two strict walks from an \(n\)-step walk have length at most \(m-1\) each. Keep that upper bound on inputs. Consequently the **combined** length of the two variable arms at each junction is at most \(m-1\). Keep this last restriction separately for each turn when relaxing the product. Require that each piece of each middle block and exterior string have length at most \(m\).
* The turn maps produce a bridge whose length is at most the combined variable length plus one. In §4.1 the prescribed prefix is removed before counting. Thus the counted image length is at most \(m\) and every piece of the image is allowed. The weight penalty is at most \(z_m^{-1}\le\mu\). In §4.2 permuting complete pieces also respects the cutoff. The matching itself is purely geometric and has no restriction on intermediate lengths.
* For the independent replacement in §6 use the full set of strings of allowed pieces of height at most \(2M+1\), dropping the bound on combined length **in the target measure**. This gives exactly the renewal interval bound in terms of \(U_m\). The product estimates on marked blocks and arms are unchanged. In particular a combined length restriction within one turn introduces no dependence between different turns.
* For the finitely many small height scales one can use \(U_m(16)\le17\). The first-minimum split costs at most \(\mu\). With \(R=n+1\), the rest of §§5–10 gives (17).

By \(c_{m-2}x^{m-2}\ge1\), (17) implies \(\log(z_m/x)\le C F(m)/m\). Draw independent pieces of this truncated law until their sum of lengths reaches or exceeds \(m\). The stopping length belongs to \([m,2m-1]\). Some deterministic \(j=j(m)\) in this interval has probability at least \(1/m\). Unique factorization gives \(b_j z_m^j\ge1/m\), allowing \(j>m\) because only individual pieces were restricted in this experiment. Hence \(b_j x^j\ge \exp(-C F(m))\).

Starting with \(r=n\) remaining steps, whenever \(r\ge16\) append one of these bridges using \(m=\lfloor r/4\rfloor\). Its length is between \(r/8\) and \(r/2\). After \(O(1+\log n)\) stages fill the residual length by straight steps. The lengths were deterministic, so different choices give distinct bridges. Multiplication proves the upper bound on the deficit in (16). The lower bound follows from the untruncated law of §2, since the strictly increasing partial sums of piece lengths can visit \(n\) at most once. This proves (16) independently of any numerical estimate on the connective constant.

### Verification boundary

The accompanying program checks finite instances of geometric matching, the height and weight bookkeeping, the order argument, and the exponent arithmetic using integer and rational operations. The proof of the infinite statements is the argument above. Finite enumerations do not verify the limiting amplitude, and no numerical value of \(\mu\) is an input.
