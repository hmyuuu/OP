# Gap four at central charges $72n$ by a normalizer orbifold

**Partial Result for PC-13568**  
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statements and scope

Write $c=c_L=c_R$, and count both chiralities and every spin in the Virasoro-primary gap. A finite gauging here is an ordinary bosonic orbifold by internal unitary symmetries preserving the two stress tensors separately. Include the trivial group. Let $\mathcal O_1(c)$ be the class of such gaugings of compact unitary CFTs with unique vacuum and at least one chiral weight-one current on either side **before** gauging.

**Theorem.** For every integer $n\ge1$ there is a compact unitary bosonic full CFT with unique vacuum at $c=72n$ whose gap is exactly four. In particular

$$
\boxed{\quad 4=\max_{\mathcal T\in\mathcal O_1(72n)}
         \Delta_{\rm gap}(\mathcal T)\ \le\ \Delta_{\max}(72n).\quad}
$$

In the examples, every nonidentity twisted sector starts at total dimension at least $9/2$ before projection. There are at least $246\,753$ independent $(2,2)$ primaries from lattice charges alone. The theories do not factor into holomorphic and antiholomorphic theories.

Two further statements specify the range of this result.

* For $c\ge10$, every member of $\mathcal O_1(c)$ has gap at most four. Section 7 gives a short norm proof of this consequence of the weight-one Casimir obstruction.
* Within the narrower construction using an even unimodular positive lattice, the momentum and winding prescription of Section 2, and subgroups of its displayed geometric and exchange lifts, 72 is the **first** possible rank for gap four. This restriction on the lift matters.

The main advance is the rank-72 example. [The prior large-gap construction](https://arxiv.org/abs/2611.23231) gives gap three at 72 in its quadratic-residue family and gap four starting at 128 in its infinite family. Its Theorem 3.3 assumes a perfect geometric group. Here the rank-72 subgroup is solvable and has nontrivial abelianization. We first cancel the anomaly on a larger group, including the mixed term missed by a check on the two factors. Then we use a much smaller normalizer for the spectrum. A multiplicity-free decomposition into 72 lines makes the low-energy calculation elementary. The comparison is with these explicit examples, without a claim that the literature search proves priority.

We do not prove an unrestricted upper bound of four, determine the unrestricted supremum even at 72, or determine if it is unbounded or has a linear asymptote. The constructed sequence has constant gap.

## 2. Full CFT framework and lifts

We use standard compact free-boson quantization and finite gauging of nonanomalous internal symmetries in two dimensions. To specify the outside input precisely, the symmetry lines of a bosonic theory with simple vacuum have an associator class in $H^3(G,U(1))$. If this class vanishes, junctions can be rephased to make their multiplication associative. The ordinary sum over flat finite bundles with these junctions defines a full orbifold. Equivalently one inserts the network of the algebra $\bigoplus_{g\in G}g$ on a cell decomposition. Associativity gives the change of diagonal, and the normalized splitting (the sum of inverse multiplication channels divided by $|G|$) removes a subdivided edge. This is the sewing input. Cutting on a circle gives $\bigoplus_{[g]}\mathcal H_g^{C_G(g)}$, with the centralizer action fixed by the junction choice. Unit phases and orthogonal projections preserve unitarity. The stress tensors descend. In these compact torus examples the twisted oscillators have rational moding with bounded denominators for each group, and zero modes run over discrete shifted lattices with finite ground multiplicity. This gives finite multiplicities below any fixed energy. We use the usual full-CFT notion of finite gauging, without assuming a general existence theorem for holomorphic VOA extensions.

For the gauging formalism see [arXiv:1704.02330, §§4 and 5.3.1](https://arxiv.org/abs/1704.02330), and for these free-boson conventions and the anomaly tests see [arXiv:2611.23231, §§2, 3 and 8](https://arxiv.org/html/2611.23231v1). We spell out the additional mixed-anomaly calculation below. We use two standard properties of symmetry defects.

1. The restriction to an involution is trivial if the unprojected twisted spins satisfy $2(h-\bar h)\in\mathbb Z$. The other class has $T^2$ phase $-1$ for equal central charges. See [arXiv:1904.04833, §2](https://arxiv.org/abs/1904.04833).
2. The projective multiplier for the centralizer of a twist is the slant of the associator class with that twist. This follows by moving the two multiplication junctions past the twisted line. For a central $t$ and a representative $\alpha$, the multiplier is $\alpha(t,k,l)\alpha(k,l,t)/\alpha(k,t,l)$ up to coboundary and orientation convention. See [arXiv:math/0503266](https://arxiv.org/abs/math/0503266) and §8 of the large-gap paper.

Let $L$ be positive definite, even, unimodular of rank $D$, with $(\, ,\,)$ its form. Use the torus CFT with momentum and winding $m,w\in L$,

$$
 p_L=(m+w)/\sqrt2,\qquad p_R=(m-w)/\sqrt2,\qquad
 (h,\bar h)=(p_L^2/2+N_L,p_R^2/2+N_R).
$$

The Lorentzian bilinear form is $(m,w')+(w,m')$, even on the diagonal and unimodular. The central charges are $D$. Use the vertex cocycle $(-1)^{(w,m')}$. For $k\in O(L)$ and exchange $t$, take the lifts on charge ground states

$$
 D_k|m,w\rangle=|km,kw\rangle,\qquad
 t|m,w\rangle=(-1)^{(m,w)}|w,m\rangle .
$$

Their oscillator actions are $(k,k)$ and $(I,-I)$. The geometric action preserves the cocycle, and the coboundary of the exchange sign is $(-1)^{(m,w')+(w,m')}$, the ratio of the exchanged to the original cocycle. Thus these are commuting geometric and exchange actions with $t^2=1$, giving a genuine lift of the direct product. They are unitary. A faithful geometric action gives a faithful product action, as seen already on currents.

## 3. A mixed-anomaly lemma

**Lemma.** Let $P\le O(L)$ be finite. Suppose the 2-torsion subgroup $P_{\rm ab}[2]$ of its abelianization is spanned over $\mathbb F_2$ by images of involutions in $P$. Then the lifts of $P\times\langle t\rangle$ have trivial anomaly. The same holds on every subgroup by restriction.

**Proof.** The restriction to $P$ is geometric with zero antisymmetric background. The kinetic action is defined on fields in any flat $P$-bundle by gluing with linear isometries, with invariant bosonic measure. Equivalently the simple Dirichlet boundary at the origin is fixed by all these lifts (its charge sum has $w=0$ with constant coefficients). A choice of identifications with this boundary gives a scalar two-cochain whose coboundary is the associator, by composing three symmetry lines on it. This is the geometric restriction argument of §8 cited above.

We check **every** $D_k t$ for $k^2=1$, including $k=1$. Put $p=\dim V_+$, $r=\dim V_-$ for the real $k$-eigenspaces, and $x_\pm=(1\pm k)x/2$. The integral symmetric unimodular form

$$
 B(x,y)=(x,ky)
$$

has signature $p-r$. Choose $v\in L$ characteristic for $B$, so $B(v,x)\equiv B(x,x)\pmod2$. Such a class exists and is unique modulo $2L$ by unimodularity, since the diagonal modulo two is linear. Also $kv\equiv v\pmod{2L}$ by invariance and uniqueness.

In the trace with temporal insertion $D_k t$, the contributing charges are $(m,w)=(x,kx)$. The sign is $(-1)^{B(x,x)}=(-1)^{(x,v)}$. Their theta sum is

$$
 \sum_{x\in L}(-1)^{(x,v)}q^{x_+^2}\bar q^{x_-^2},
 \qquad q=e^{2\pi i\tau},\quad \bar q=e^{-2\pi i\bar\tau}.
$$

The left oscillator factor is $\eta(\tau)^{-p}[\eta(\tau)/\eta(2\tau)]^r$, and the right factor is its complex conjugate with $p,r$ exchanged. Under $S$, Poisson summation for the displayed Gaussian gives the dual coset $L+v/2$, exponents $y_+^2/4,y_-^2/4$, and prefactor $2^{-D/2}(-i\tau)^{p/2}(i\bar\tau)^{r/2}$. The eta factors cancel this prefactor, replacing each sign-twined factor by $\eta(\tau)/\eta(\tau/2)$ or its conjugate after cancellation. Thus in the spatially twisted sector

$$
 h=y_+^2/4+r/16+N_L,\qquad
 \bar h=y_-^2/4+p/16+N_R,\qquad y=u+v/2,\quad u\in L,
$$

with $N_L,N_R$ nonnegative half-integers (integer on untwisted modes). An overall choice of phase of the torus block does not affect these exponents. For $k=1$, evenness gives $v=0$ as a choice, and the ground state at $(0,D/16)$ has multiplicity one, from the single zero vector and unit leading oscillator coefficients.

By the [characteristic-vector congruence for integral unimodular forms, Theorem 1](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/vdb.pdf), $B(v,v)\equiv p-r\pmod8$, including indefinite signature. Hence

$$
 2(h-\bar h)\equiv
 \frac{4B(u,u)+4B(u,v)+B(v,v)-(p-r)}8\equiv0\pmod1 .
$$

This proves cyclic level matching. Omitting the sign in the lift would in general miss the characteristic shift.

For completeness, use integral homology and $C=\langle t\rangle$. Since $U(1)$ is divisible, the anomaly is a character of $H_3(P\times C)$. The integral Künneth exact sequence is

$$
 0\longrightarrow H_3(P)\oplus H_3(C)\oplus
 (H_2(P)\otimes C)
 \longrightarrow H_3(P\times C)
 \longrightarrow \operatorname{Tor}_1^{\mathbb Z}(P_{\rm ab},C)
 \longrightarrow0 .
$$

Here $H_2(C)=0$. The two pure terms were just handled. On the tensor term the pairing is the projective multiplier class on $P$ in the $t$-twisted sector evaluated on $H_2(P)$. Since $P$ preserves the unique ground line, that multiplier is a coboundary. The character therefore factors through the last quotient, naturally $P_{\rm ab}[2]$.

For each relevant involution $k$ pull back to $\langle k\rangle\times C$. On $C_2^2$ the two pure cyclic restrictions and the diagonal cyclic restriction together detect every class. Indeed the product sequence gives order eight for $H^3(C_2^2,U(1))$. For coordinate bits $x,y$, the three sign cocycles with exponents $x_a x_b x_c,\ y_a y_b y_c,\ x_a y_b y_c$ on a triple $a,b,c$ have independent restrictions to these three cyclic groups. The sign on three copies of the generator detects the nontrivial normalized cyclic class. All three restrictions of the actual anomaly vanish by the preceding tests, the diagonal being $D_k t$. By naturality the generator of the corresponding Tor quotient maps to the image of $k$ in $P_{\rm ab}[2]$. These images span by hypothesis. This kills the quotient without any choice of a natural splitting and proves the lemma. $\square$

## 4. Choosing the group in rank 72

Use the following published lattice input from [An even unimodular 72-dimensional lattice of minimum 8, §2, Table 1, Remark 2.2(c), Theorem 2.3 and Remark 2.4](https://www.math.rwth-aachen.de/homes/Gabriele.Nebe/papers/Ext72.pdf) ([arXiv version](https://arxiv.org/abs/1008.2862)). We use the first lattice $\Gamma=\Gamma_1$ there.

* $\Gamma$ is positive, even and unimodular of rank 72 with minimum squared norm eight.
* Its isometries contain $U=(A\times B_0):2$ with $A=\mathrm{PSL}_2(7)$, $B_0=\mathrm{SL}_2(25)$. The colon denotes a split extension. On a 36-dimensional complex half the inner group $U_0=A\times B_0$ acts on the tensor product of the faithful 3- and 12-dimensional factors of the Hermitian construction. The complexification of the real space is this half plus its conjugate. The other coset interchanges the halves by the field conjugation in that construction. The central element $z=-I_2$ of $B_0$ acts by $-I$ on the whole space, since the scalar negation on the rank-12 factor is its nontrivial central involution.

The lattice theorem, including the minimum computation, is external. We will need no tables of irreducible characters of $U$. Both inner factors are perfect, since in these fields the upper unipotents are commutators with a diagonal element whose square multiplier differs from one, and upper and lower unipotents generate. Thus $U_{\rm ab}=C_2$ with an involution lifting its generator. Section 3 applies to $U$.

Take the upper unipotent groups $P_7\le A$, $P_5\le B_0$, where the latter is the additive group of $\mathbb F_{25}$, and set

$$
 H=P_7\times P_5,\qquad K=N_U(H),\qquad K_0=K\cap U_0.
$$

The two factors of $U_0$ are preserved by conjugation in $U$. For instance their images in $U_0/Z(U_0)$ are nonisomorphic simple direct factors, and commutators of their preimages recover the two perfect factors. A coset element can be multiplied by an element of $U_0$ to normalize the two Sylow subgroups, by Sylow conjugacy in each factor. Thus $[K:K_0]=2$. Each inner normalizer is the upper triangular group, since the unipotents have a unique common fixed line. It follows that

$$
 |K_0|=(7\cdot3)(25\cdot24)=12600,\quad |K|=25200,
 \qquad C_{K_0}(H)=H\times\langle z\rangle .
$$

Indeed the two diagonal tori act by squares on additive parameters, with the first scalar kernel already divided out in $A$. In particular $K$ is solvable.

### The 72 character lines

Write $R_q=(\mathbb F_q^\times)^2$. On an eigenline with additive character labels $a,b$ the element $(i,j)\in H$ acts by

$$
 \exp 2\pi i\left(\frac{ai}{7}+
       \frac{\mathrm{Tr}_{25/5}(bj)}5\right).
$$

On the three-dimensional factor some nonzero label occurs by faithfulness. Its orbit under the first torus has size three, exhausting that factor. Likewise on the twelve-dimensional factor some nonzero label occurs, and its square-multiplier orbit has size twelve. Thus on one complex half the characters form $a_0 R_7\times b_0 R_{25}$, each with multiplicity one. Since $-1\notin R_7$ and $-1\in R_{25}$, the conjugate half supplies exactly the other $a$-coset with the same $b$-coset. The full label set is

$$
 X=\mathbb F_7^\times\times b_0 R_{25}.
$$

This calculation is independent of the choices of embeddings and the two possible square classes of $b_0$.

The two inner orbits are interchanged by any outer element of $K$. Since every invariant subspace for $H$ is a sum of its distinct eigenlines, transitivity makes the representation of $K$ absolutely irreducible. Consequently the metric spans **all** invariant complex bilinear tensors, including those on two distinguishable copies. The latter fact rules out an alternating tensor at weight three. Moreover, each element outside $H\times\langle z\rangle$ permutes the lines without a fixed point. Outer elements exchange halves, and an inner nontrivial multiplier cannot fix a nonzero label in the corresponding field.

There is a spectral reason to pass to this subgroup. Perfectness forces determinant one on the faithful three-dimensional factor of $A$. A nonidentity involution there must therefore have eigenvalues $1,-1,-1$. Multiplying by $z$ gives a geometric involution with only 24 negative real directions on $\Gamma$. Its two-sided oscillator energy is $24/8=3$. Thus using all of $U$ would prevent an exclusion below four by oscillator energies alone. The normalizer keeps the invariant tensor count small while avoiding that twist.

## 5. All twists, and the extension to $72n$

Take $L=\Gamma^{\perp n}$ and

$$
 P_n=U^n\rtimes S_n,\qquad K_n=K^n\rtimes S_n,\qquad
 G_n=K_n\times\langle t\rangle ,
$$

where the symmetric group permutes the blocks and there is **one** simultaneous exchange. For $n=1$ the symmetric group is trivial. The abelianization of $P_n$ is generated by involutions. The factors $U$ each contribute at most a group of order two with an involutory lift, and the permutations are generated by transpositions. Thus this abelianization is elementary abelian of exponent dividing two. Apply Section 3 to $P_n$, then restrict to $G_n$. Only $G_n$ is gauged. This step avoids any need for a splitting of $K$ itself.

The chiral oscillator ground weight of a real orthogonal twist $R$ with complexified eigenangles $\theta\in[0,1)$, counted with multiplicity, is

$$
 \rho(R)=\frac14\sum_\theta f(\theta),\qquad f(x)=x(1-x).
$$

This is the free-boson mode sum, including $1/16$ for a reflected real boson. See [arXiv:2611.23231, eqs. (13), (43)–(45)](https://arxiv.org/html/2611.23231v1). Additional oscillator and zero-mode energies are nonnegative.

**Twists containing exchange.** The pair is $(R,-R)$. On $0\le x\le 1/2$, $f(x)+f(x+1/2)=1/4+2x(1/2-x)$. Periodically reducing the angles covers the other half. Thus $\Delta\ge D/16=9n/2$, including the twist by exchange alone.

**Geometric twists moving lines.** First consider one block and $(R,R)$. An $\ell$-cycle of lines in a monomial unitary action has eigenangles $(a+x)/\ell$, $0\le a<\ell$, where the cycle product is $e^{2\pi i x}$, $0\le x<1$. Summing both chiralities gives

$$
 \frac12\sum_{a=0}^{\ell-1} f((a+x)/\ell)
 =\frac{\ell^2-1}{12\ell}+\frac{x(1-x)}{2\ell}
 \ \ge\ \frac{\ell}{16}\qquad(\ell\ge2).
$$

For an element of $K$ acting nontrivially on the set of lines this covers all 72 lines and gives $9/2$. For a block permutation moving $s$ blocks, all $72s$ lines on the moved blocks lie in cycles of length at least two, giving at least $9s/2$. This argument allows arbitrary phases on the lines.

**Geometric twists fixing the lines individually.** In a single block the kernel is $H\times\langle z\rangle$. For $(i,j)z^\epsilon$, sum

$$
 E=\frac12\sum_{a\in\mathbb F_7^\times,\ b\in b_0 R_{25}}
 f\left(\left\{\frac{ai}{7}+\frac{\mathrm{Tr}(bj)}5+
                     \frac{\epsilon}{2}\right\}\right)
$$

where braces denote fractional part. Let $(m_0,m_*)$ count zero traces and the multiplicity of **each** nonzero trace as $b$ varies. For $j=0$ this is $(12,0)$. Otherwise $bj$ runs over one square class. The four nonzero trace-zero elements lie in a single class because $\mathbb F_5^\times\subset R_{25}$. The same multiplication acts transitively on nonzero trace values. Thus the other cases are $(0,3)$ and $(4,2)$. Substituting gives the complete table.

| $i$ | $(m_0,m_*)$ | $\epsilon=0$ | $\epsilon=1$ |
|---|---|---:|---:|
| zero | $(12,0)$ | 0 | 9 |
| zero | $(0,3)$ | $36/5$ | $27/5$ |
| zero | $(4,2)$ | $24/5$ | $33/5$ |
| nonzero | $(12,0)$ | $48/7$ | $39/7$ |
| nonzero | $(0,3)$ | $204/35$ | $213/35$ |
| nonzero | $(4,2)$ | $216/35$ | $207/35$ |

Hence the nonidentity minimum here is $24/5>9/2$. When the block permutation is trivial, energies add over blocks and every nontrivial geometric element has at least one nonidentity block. This finishes the bound of $9/2$ for every nonidentity sector, even before projection.

## 6. Untwisted states and existence of the edge

A charged state has

$$
 \Delta\ge (m^2+w^2)/2\ge4 .
$$

For neutral oscillators, the simultaneous product of all $z$'s and the exchange generate independent overall sign changes of the two chiralities. Each side must therefore contain an even number of creation operators. At total weights one through three the only possibilities left are two operators of modes $(-1,-1)$ or $(-2,-1)$ on a single side.

On $L\otimes\mathbb C$ every $K_n$-invariant bilinear tensor is a multiple of the full metric. Indeed, a single-block $z$ kills off-block pairings, Section 4 fixes each diagonal block up to a scalar, and permutations equate the scalars. Thus the only positive states below four are the two stress tensors and their first derivatives, proportional to $L_{-2}|0\rangle,L_{-3}|0\rangle$ and their antiholomorphic versions. These are vacuum descendants. The only state at zero is the original vacuum.

For any norm-eight vector $\lambda$ take the sum of distinct charge ground states in the orbit of $(\lambda,0)$. The lift has sign $+1$ throughout this orbit, which consists of momentum-only and winding-only charges. Each term is a highest-weight state at $(2,2)$, and the sum has positive norm. This proves equality of the gap. Different $K$-orbits of norm-eight vectors in $\Gamma$ give disjoint supports, also for $n>1$, since norm eight forces exactly one occupied block. Section 8 gives $6\,218\,175\,600$ such vectors in one block. Dividing by $|K|=25200$ gives at least $246\,753$ orbit sums without any freeness assumption. Here “charged” refers to the parent labels.

A tensor product of a holomorphic and an antiholomorphic theory with the indicated chiral weight-two spaces would have only the tensor of the stress tensors at $(2,2)$, a descendant. The orbit sums exclude such a factorization. This also illustrates why constraints specific to extremal holomorphic theories at 72 need not apply.

## 7. The upper bound for parents with currents

For the related class-$\mathcal S^4$ Casimir constraint see [arXiv:1509.05529, §4](https://arxiv.org/abs/1509.05529). The Heisenberg-preserving lattice case is also in [arXiv:2611.23231, §7](https://arxiv.org/html/2611.23231v1). Here is a direct argument for the desired full-CFT statement. It does not need an automorphism classification or a choice of preserved Cartan subalgebra.

Suppose for definiteness that there are $d>0$ holomorphic currents. They are primary, since $L_1$ can only land in the vacuum line and $L_{-1}|0\rangle=0$. Choose an orthonormal Hermitian basis with

$$
 [J_m^a,J_n^b]=m\delta^{ab}\delta_{m+n,0}
       +i\sum_e f^{abe}J_{m+n}^e,\qquad
 (J_m^a)^\dagger=J_{-m}^a .
$$

These are the standard weight-one OPE relations. The double pole is the inner product. The simple pole lies in the current space, and invariance of the two-point form makes the real $f^{abe}$ totally antisymmetric. All internal symmetries preserve the whole space and its metric. In particular the untwisted sector retains both invariant contractions

$$
 A_j=\sum_a J_{-j}^aJ_{-1}^a|0\rangle,\qquad j=1,3 .
$$

Moving $J_j^a$ through the two creation modes gives

$$
 \|A_1\|^2=2d+F,\qquad \|A_3\|^2=3d+F,\qquad
 F=\sum_{a,b,e}(f^{abe})^2 .
$$

Indeed the central term from the first commutator contributes $jd$, the zero mode acting on the remaining current contributes $F$, and only $j=1$ has a second central contraction. Since $\langle0|L_2 A_1\rangle=d$ and the stress tensor has norm squared $c/2$,

$$
 \|A_3\|^2=d+\|A_1\|^2\ge d+2d^2/c .
$$

At weight four the vacuum space has basis $L_{-4}|0\rangle,L_{-2}^2|0\rangle$. Its Gram matrix and the overlaps with $A_3$, from $[L_m,J_n^a]=-nJ_{m+n}^a$, are

$$
 M=\begin{pmatrix}5c&3c\\3c&c(c+8)/2\end{pmatrix},
 \qquad b=(3d,3d)^T .
$$

Thus for the orthogonal projection $\Pi_{\rm vac}$,

$$
 \|(1-\Pi_{\rm vac})A_3\|^2
 \ge d+2d^2/c-b^TM^{-1}b
 =d+\frac{d^2(c-10)}{c(5c+22)} >0\qquad(c\ge10).
$$

There is therefore a surviving nonvacuum holomorphic state by weight four. The lowest weight in the holomorphic orthogonal complement of the vacuum module is primary by unitarity and invariance of that complement under the Virasoro modes. The antiholomorphic case follows by interchange. This gives the claimed upper bound on $\mathcal O_1(c)$ and, with Sections 2–6, the exact restricted maximum.

## 8. First possible rank for the displayed lattice lifts

For a general even unimodular $L$ in Section 2, let its minimum squared norm be $M_L$. The positive orbit sum starting from $(\lambda,0)$, $\lambda^2=M_L$, survives any subgroup of the indicated lifts whenever gauged, since the phase is one on the two coordinate axes. Hence its gap is at most $M_L/2$. Arbitrary extra charge-dependent translations are outside this argument.

Here are the required small-rank theta bounds explicitly. The standard [level-one theta modularity and modular-form basis](https://www.math.rwth-aachen.de/~Gabriele.Nebe/papers/venklat.pdf) give $D=8m$ and $\Theta_L=\sum_{\lambda}q^{\lambda^2/2}$ in weight $4m$. A triangular basis is

$$
 E_4^{m-3j}\mathcal D^j,\qquad 0\le j\le\lfloor m/3\rfloor ,
 \quad E_4=1+240\sum_{s\ge1}\sigma_3(s)q^s,\qquad
 \mathcal D=q\prod_{s\ge1}(1-q^s)^{24}.
$$

Here $\sigma_3(s)=\sum_{a\mid s}a^3$. Fix constant term one and successively cancel the coefficients through $q^{\lfloor m/3\rfloor}$ by subtracting the coefficient at $q^j$ times the $j$-th basis element. The next coefficient, at $q^{\lfloor m/3\rfloor+1}$, is as follows.

| Rank | 8 | 16 | 24 | 32 | 40 | 48 | 56 | 64 | 72 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Coefficient | 240 | 480 | 196560 | 146880 | 39600 | 52416000 | 15590400 | 2611200 | 6218175600 |

Thus below rank 72 there must be a vector of squared norm at most six, whether or not all possible cancellations occur. At rank 72 the input minimum eight forces all three cancellations, giving the asserted shell count. Together with the construction, this proves the first-rank statement in Section 1.

## 9. Verification boundary

The accompanying script checks the two normalizer counts, field character orbits, bilinear and sign selection below four, both versions of the diagonal table by exact enumeration, the cycle and exchange identities, the exchange cocycle sign, detection of mixed cyclic classes, and a reflection with a nonzero characteristic shift in rank eight. It recomputes the theta coefficients and verifies the Gram-matrix polynomial identities. Its ten negative controls must each fail for their assigned reason.

The field enumeration is small enough to replace by the six rows of Section 5. The cycle identity holds for arbitrary length by the sums of the first powers and squares of integers, so the finite test through 72 imposes no cutoff on $n$. The reflection example tests the sign convention and does not replace the general congruence theorem. The script does not reconstruct the lattice minimum proof, prove the cited gauging and anomaly framework, or certify the analytic arguments by formal proof checking. These dependencies and the absence of an unrestricted optimality claim are essential to the scope of the result.
