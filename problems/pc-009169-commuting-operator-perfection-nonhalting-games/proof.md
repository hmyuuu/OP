# A tracial construction for the original nonhalting games

**PC-9169 / PC-009169 — Full Solution (proposed proof).**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and route

Use the **actual** Section 12.2 construction of [JNVWY, MIP*=RE, v4](https://arxiv.org/pdf/2001.04383v4)
(hereafter J; all numbered source references below are to this version).
Fix the machine, the parameter chosen there, the hardwired verifier, its
sampler and all the constants of the construction. Write $H_n=V^{\rm Halt}_n$.

**Theorem.** If the machine never halts, then at every $n\ge C_0$,
$H_n$ has a perfect commuting strategy. In fact it can be taken to be
left and right multiplication in the representation of a trace, with
projective measurements whose *left* versions also commute on supported
question pairs. Consequently for the specified output $G_M=H_{C_0}$,
$$
  \operatorname{val}^{co}(G_M)=1,\qquad
  \operatorname{val}^{*}(G_M)\le 1/2.
$$
The second inequality is J, Theorem 12.6. The assertion about the
commuting model is the conjecture in J, opening of Section 12.3, not
its Theorem 12.10. In particular we do not put an upper-bound search in
the machine. Nor do we use the different reduction in
[Lin, MIPco=coRE](https://arxiv.org/pdf/2510.07162v1), Section 6.3.3,
Theorem 6.15 and Pseudocode 10.

Here is the issue with a direct coinduction. Perfect play at $2^n$
suffices for perfect play at $n$, but there is no last index. We first
solve only the **one-context** problem at all indices. Then we induct
simultaneously at all indices on the **length of a trace word**.
After taking the matrix trace over the question register, consecutive
letters meet at a common seed, so two letters can be charged as one
letter at the next index. The difficulty is not the length estimate but
independence of the place of joining. There is a genuine four-cycle
condition. We prove it using the fact that in a single repetition
coordinate, two jointly queried measurements that both change the seed
and carry answer information can only read the **same side**.

We use J for the definition, resource bounds, finite introspection
completeness (on a trivial input) and classical PCP correctness. We give
the trace argument, including all the consistency, positivity and
base-case arguments, below. No soundness, rigidity or parallel
repetition theorem for the commuting model is assumed.

## 2. Contexts and moments

The two question sets are disjoint by tagging the player. A **context**
$e=(x,y)$ is a supported pair, **not** a seed; multiple seeds giving
that pair use the same context. Use finite local answer alphabets,
possibly restricted by the question. Let $W_e$ be a nonempty set of
winning answer pairs in that context. We may use just a subset of
winners. In this proof we use all winners within the indicated short
formats. Put $C_e=\mathbb C^{W_e}$ with pointwise operations and
complex conjugation. A leg means one of the two tagged questions.
Functions of a leg restrict to $C_e$ by reading its answer.

Form a vector space $U$ by taking the direct sum of the $C_e$ and
identifying all units and the copies of each function of each common
leg (quotient by the span of the differences). Write $[f]$ for the
class. Do **not** multiply arbitrary classes in $U$. A product at a
specified context always means the class of the pointwise product
there. No injection of $C_e$ into $U$ is assumed.

An order-$s$ table consists of multilinear scalar forms $T_r$ on $U^r$
for $0\le r\le s$, with:

1. $T_0=1$; cyclic invariance and conjugation under reversed adjoint;
2. deletion of a unit, and fusion of two consecutive letters represented
   in one $C_e$ into their pointwise product, giving the corresponding
   shorter moment (including around the cyclic boundary);
3. $T_1$ given on each context by a probability distribution; and
   $T(P^*P)\ge0$ for any linear combination $P$ of words of length
   at most $\lfloor s/2\rfloor$, using reversal and adjoints for $*$.

Order one is just compatible winning distributions (perfect
nonsignalling play). A table to all orders gives the desired commuting
strategy. Indeed extend by linearity to the free tensor algebra on
$U$. Fusion and unit deletion make the trace vanish on the two-sided
ideal of the local multiplication and unit relations, so it descends
to the quotient. Give this algebra the inner product
$\langle b,c\rangle=T(b^*c)$, divide by the null space and complete.
Each answer indicator acts by a contraction on the left: for a
projection $p$, the squared norms of $pb$ and $(1-p)b$ add to that of
$b$. The right action has the same property by traciality. These
actions thus descend and extend to commuting projective measurements
(left for Alice, right for Bob), summing to identity. With vector $1$,
a losing pair has probability zero by local multiplication. Unused
answers get zero projections and unsampled questions arbitrary
measurements. The countable word span gives separability.

### Products

If a game is a finite product of coordinates with tuple answers,
contexts the tuples of contexts and $W_{\mathbf e}=\prod_j W_{e_j}$,
take the product of the coordinate moments on elementary tensors,
then extend multilinearly. Leg functions are spanned by products of leg
functions, so the identifications hold, as do the local relations.
Positivity follows by taking tensor products of Gram vectors of the
coordinate words of length at most $\lfloor s/2\rfloor$ (the finite
positive semidefinite Gram matrices have such vectors by diagonalization).
This works even for words of different lengths in one Gram matrix.
Equivalently one can pad with units. We will take the product **after**
constructing the moments for one coordinate.

## 3. A transfer lemma

Call the shorter-index single coordinate the parent and the
larger-index whole game the child. Let $I$ be a nonempty finite set
of basis indices, each with a child context $e_i$. A transition $i\to j$
carries a pair of functions, one at $e_i$ and one at $e_j$, obtained
from the same function of the common legs. Thus it carries a scalar
if there are no common legs, a function of one answer if there is one,
and an arbitrary function in the same context if both coincide.
We only need the two endpoint restrictions. They give one class in
$U$. For two transitions $i\to j\to h$ their **join** is the class of
the product at $e_j$, denoted by $\odot_j$.

For each parent context $p$ suppose we have a linear matrix assignment
$f\mapsto F(f)$ on $C_p$, with $F(f)_{ij}$ a transition as above.
We require:

* The unit maps to the identity, and $F(f^*)_{ji}$ is the conjugate
  of $F(f)_{ij}$ with the endpoints reversed. On a common parent leg,
  the assignments agree at both endpoints, independently of $p$.
* For $f,g\in C_p$,
  $$
    \sum_j F(f)_{ij}\odot_j F(g)_{jh}=[F(fg)_{ih}].                  \tag{1}
  $$
  This is an identity in the **linear** child space $U$.
* **Side condition.** For functions of the two individual parent legs
  of a supported pair, consider consecutive entries $i\to j\to h$
  of their two matrices in either order. If $e_i\ne e_j$ and
  $e_j\ne e_h$, and neither entry is scalar, the two common child
  legs have the same player tag (hence they are the same question at
  $e_j$).

These hypotheses do not require an algebra representation of the child.

### The recursive prescription

For $r=1$ take the normalized sum of $T_1$ of the diagonal entries,
where $T$ denotes the child table. For $r\ge2$, expand a matrix trace:
sum over $i_1,\ldots,i_r\in I$, divide by $|I|$, and for each closed
path take the letters
$$
   u_t=F(f_t)_{i_t i_{t+1}},\quad i_{r+1}=i_1 .
$$
**Join at least one disjoint adjacent pair**, reading all singletons
as classes. Use the child moment on the resulting cyclic list. We
will show every such choice gives the same answer. At $r=2$ the two
choices give the same $T_1$ because the product is a function of the
common legs. In particular by (1) this rule fuses two letters of a
parent context.

Here and below the order-one prescription preserves probability:
for a parent atom $f=f^*=f^2$, (1) on the diagonal expresses its value
as a normalized sum of child expectations of pointwise absolute
squares. It preserves the unit and common-leg marginals.

### Reblocking closed paths

We record the precise combinatorics. Assume the child has a table
through $r-1$. For a fixed path, any partial matching with at least one
pair has the same value as using just one of its pairs: split the
other joins using fusion in reverse, never going above length $r-1$.
Two disjoint candidate pairs can therefore be compared. For $r\ge5$
even two intersecting distinct pairs admit a third pair disjoint from
both (the remaining consecutive run has length $r-3\ge2$). This proves
independence for these lengths.

For $r=3$, if a letter is scalar, remove it: the other two can be
evaluated at their common junction by fusion. If two consecutive
contexts coincide, all letters can be evaluated in that context:
the product at the remaining junction of the two crossing letters
transfers there as a function of the common legs. If all three contexts
are distinct and no letter scalar, the three distinct edges of a
bipartite graph are pairwise incident. They must form a star, since a
triangle is impossible. All products then transfer on the common leg.
This proves the claim for length three.

For $r=4$ write the two possible double joins as
$$
       T_2(ab,cd)\quad\hbox{and}\quad T_2(bc,da),                    \tag{2}
$$
with products at the respective junctions. Assume moments through
three. If one letter is scalar, say $a$, split $cd$ on the left and
$bc$ on the right, and use cyclicity. If three consecutive letters
$a,b,c$ can be evaluated at one context with the products $ab,bc$
transferable there, both sides equal $T_2(abc,d)$ by splitting one
join and fusing the other way. This applies when the middle letter
$b$ has equal endpoint contexts. It also applies when $a,b$ are
both on the same single leg: transfer $ab$ on that leg to the $bc$
junction. Rotations are allowed. Otherwise successive shared legs
alternate sides. The only remaining case is a rectangle of single-leg
letters, each consecutive pair supported. In fact the two questions
on either side must differ, or there is a repeated adjacent context.

Call the equality (2) on these single-leg rectangles the **square
identity**. It suffices that it hold on the child. The following
observation supplies it, without circularly assuming fourth moments.

### Why the square identity propagates already at order three

Suppose the parent moments through three have been made by the
prescription, and the child has moments through three, **not** assumed
to satisfy the square identity. For four parent leg functions around
a supported rectangle evaluate each expression (2) in the parent.
Use the length-two prescription, equivalently the ordinary normalized
matrix trace evaluated with child $T_2$ on the two entries (by fusion).
Apply (1) separately to the two entries. By agreement on leg functions
we obtain the same four individual matrices for the two expressions.
After cyclic reindexing the two sums are over the same four-step paths
and compare exactly the two child expressions (2), path by path.
The exceptional alternating case is impossible: all four transitions
would have different endpoint contexts and be nonscalar, but two
consecutive such entries from compatible parent legs have the same
side by the side condition. The preceding nonexceptional comparisons
use only child moments through three. Thus the parent has the square
identity. A product of coordinates inherits it by multilinearity:
on elementary leg tensors compare factor by factor. Degenerate
rectangles in a factor also obey (2), by the same three-letter
argument (if opposite questions repeat then two consecutive junctions
are the same context).

### Table axioms and positivity

Consequently we can make order two and then three simultaneously at
all levels given compatible order one; then deduce the square identity
everywhere; then make order four and all successive orders. Here are
details that ensure that this does give tables rather than only cyclic
numbers.

At order $r$ only moments up to $r-1$ are needed for the prescription.
Reblocking gives cyclicity and reversal with adjoints. Linearity and
common-leg agreement give descent in every slot. A unit for $r\ge3$
can be left single, joining two of the remaining neighbors in the
resulting linear run. Its diagonal Kronecker delta identifies the two
indices, and unit deletion gives the shorter prescription. For $r=2$
this is immediate. To fuse consecutive letters of the same context,
join precisely them, and sum over their intermediate index by (1).
This gives the shorter trace expansion with $r-1$ child slots. For
$r-1\ge2$ one can perform a join in that expansion by child fusion;
for $r-1=1$ it is the diagonal prescription. This also explains why
(1) need hold only in the linear quotient.

For positivity at $r=2$, pad with units and use the same sum of
absolute squares as for order one, now for any linear combination of
matrices. For $r=2d$, $d\ge2$, pad words to length $d$. In each
forward half of a path join slots $(1,2),(3,4),\ldots$ within the
half, leaving the last slot single if needed. In the adjoint half
use the reversed grouping. For a word $w$, let $P_{ih}(w)$ be the
sum of the resulting child words over all forward paths from $i$ to
$h$. The matrix of parent moments is
$$
 T^{\rm par}(v^*w)=\frac{1}{|I|}\sum_{i,h}
       T\big(P_{ih}(v)^*P_{ih}(w)\big).                              \tag{3}
$$
Indeed the two paths share just their endpoints and the reversed joins
are adjoints. Each child word has length $\lceil d/2\rceil$, and
$2\lceil d/2\rceil\le 2d-1$. This is positive semidefinite by the
already constructed child table. Odd orders add no positivity
requirement. This proves the transfer assertion.

## 4. The game and the auxiliary finite measurements

Fix a nonhalting machine. Take $N=2^n$, $R=N^\lambda$. We detail
the interface to J because the trace transfer would not follow just
from a statement about the *values* of a compression.

* By J, Figure 16 and Lemmas 12.2, 12.3, 12.5, the sampler for $H_n$
  is that of the compressed verifier, the original verifier is
  $\lambda$-bounded of level nine, and the nonhalting branch simulates
  precisely its compressed decider. By Figure 15 and Section 11.2 this
  is a direct product of $k(n)=(\lambda n)^\tau$ copies of the
  **detyped anchored answer-reduced introspection** game. In particular
  the child sampler on a uniform binary seed $z$ has outputs
  $L^A(z),L^B(z)$, with the same fixed machine and parameter at index
  $N$. The parent coordinate and the child here are different objects.
* We only play with short well-formed answers. At an inactive detyping
  view use the empty answer; at an active anchor use $0$; for an active
  answer-reduction question use the indicated point or line format
  of J, Table 1, including a correctly formatted zero of that type if
  the datum is unused. In one coordinate take all accepted pairs in
  these formats. At $H_n$ take the product of these sets encoded by
  canonical tuples. These are the $W_e$ used below. We will prove
  nonemptiness independently in Section 6.
* We recall the length facts behind this restriction. In detyping
  (J, Definitions 6.15–6.18 and Lemma 6.19) the typed verifier is run
  on the active edge, within its declared bounds. The parameter
  inequalities of J, Section 12.1, especially (182), (186), (187),
  give the question, time and description bounds (160) for the actual
  introspection verifier. Thus the short answers and their encodings
  in Sections 10.6 and 11.1 fit the detyping and anchoring bounds.
  J, Section 11.2 (construction and completeness proof of Theorem
  11.4), budgets for parsing the canonical tuples, bookkeeping and
  all coordinate calls. Figure 16 step 5's prefix convention loses
  nothing here: the timeout-bounded repeated machine only inspects
  the budgeted prefix (J, Section 3.1 and Lemma 12.3); in particular
  the parsing of the well-formed tuples is covered. The tuple answers
  are legal in Definition 5.33, and at index $N$ their lengths are
  at most $R$ by $\lambda$-boundedness. This use of the product
  does not assume a tensor factorization of arbitrary strategies
  and does not require a statement about malformed strings.

**Detyping convention.** A view is active if its graph component is
the appropriate $\mathrm{view}_A(u)$ or $\mathrm{view}_B(v)$ of
J, proof of Lemma 6.19. If both are active the types form an edge:
the graph seed must contain both vertex encodings and the bit of the
other neighbor indicator seen on each side must be one (J, Figure 2).
The other seed component then gives the typed questions. Conversely
every supported typed pair occurs that way, by using those two
encodings. If one is inactive the detyped decider accepts without
a comparison. This applies at **each** detyping separately.

### Extracting just the finite register needed

For clarity we give a black-box use of the **tensor-product** completeness
part of J, Theorem 8.3(1), rather than needing a new self-test or
any choice of a different hiding predicate. Apply it to the
$\lambda$-bounded verifier with the **same** sampler $S^{\rm Halt}$
and a constant accepting decider. This is only to obtain some finite
matrices; no decider is changed in any game we play. The sampler
already obeys the bounds, the constant acceptor fits the universal
slack in Lemma 12.5, and the antecedent holds by the trivial PCC
strategy. The typed questions, graph and all tests other than the
game check are the same by J, Section 8.2, Figures 9–10. In particular
the hiding procedure, including its prefix conventions, is taken
exactly as in that theorem.

Restrict the perfect PCC strategy to the active views of this
introspection game. They give all typed pairs by detyping. The typed
sampler uses identical maps on both sides and has every self-loop.
For each typed question, agreement on the loop implies
$(A_a\otimes1)\psi=(1\otimes B_a)\psi$ for each answer (the squared
norm of the difference is the mismatch probability for the indicator).
By PCC consistency (J, Definitions 5.8–5.11) each of these measurements
also transfers to itself. On the support of the first reduced density
matrix $\rho$ the two versions therefore coincide. Indeed
$(D\otimes 1)\psi=0$ implies $D\rho^{1/2}=0$, and all these projections
commute with $\rho$ by transferring across the vector in the partial
trace. Restrict to any positive eigenvalue space of $\rho$, nonzero
and finite dimensional. This gives, on one finite space $K$, PVMs
(projection valued measurements) indexed by the typed vertices,
commuting on each supported pair. On a forbidden pair of outcomes
the product is zero: transfer the second projection to the first side
in the zero joint probability and use commutation and faithfulness on
the selected block. Hence all edge checks hold as projection relations.
This argument works also if one starts directly from the typed
completeness construction in J, Section 8.3.2.

Forget the answer component $a$ in INTRO, SAMPLE and READ by summing
the associated projections. Write $Z_z$ for the coarse graining of
the PAULI-$Z$ measurement to the seed register $V$. Use $I$ to index
an orthonormal basis of $K$ respecting these blocks. Denote its seed
by $z_i$ and use the child context
$$
                  e_i=(L^A(z_i),L^B(z_i)).
$$
The seeds need not have equal multiplicities, or even all occur.
For $v=A,B$, write
$$
                 P^v_y=\sum_{z:L^v(z)=y} Z_z .
$$
The following are exact operator consequences of Figure 10:

1. The coarse SAMPLE-$v$ measurement is $Z_z$, by test 2(a).
   The coarse INTRO-$v$ measurement is $P^v_y$, by 2(b).
   In each assertion the commuting pair has zero products on
   inconsistent labels, so summing the other measurement proves
   equality with the indicated marginal.
2. The coarse READ-$v$ measurement, with labels $(y,y^\perp)$,
   refines $P^v_y$ by 3(a). Its neighboring HIDE-$\ell$ measurement
   commutes with it and therefore preserves all $P^v_y$ blocks.
   HIDE–READ tests do not inspect $a$.
3. On the INTRO-$A$, INTRO-$B$ edge these diagonal measurements
   yield only supported child pairs, regardless of the distribution
   of $z_i$. The auxiliary acceptor was used on this edge only;
   we will impose the real child predicate below.

This extraction only invokes the published finite completeness
theorem for an always-accepting input. In particular we do not
assert that the unmodified game admits a finite perfect strategy.
No identification of the two complementary register projections
in a variable-prefix hiding check is required in this argument.

**Source convention worth making explicit.** In J, Figure 10(3c),
the more informed endpoint supplies the prefix for the next linear
map. The detailed explanation, item 6 and footnote 37, discusses
projections with different prefix arguments; the induction just
after (101) uses a common tail label. For a prefix-dependent
register partition one should not simply equate projections with
different prefix arguments. This is why we invoke Theorem 8.3(1)
for the published test itself. We keep both HIDE measurements
and their entire joint law on that edge, up to restricting to a
block on which forbidden products are still zero. We never have
to certify a new HIDE–HIDE answer pair for that edge in the
transfer. Section 6 uses all-zero vector fields on it. As with any
application of that theorem, if a literal implementation were
found to violate its finite completeness guarantee, the extraction
above would require separate justification for that implementation.

## 5. Verifying the transition hypotheses

### 5.1 Restoring the answer component

At an actual introspection question, attach to each of INTRO,
SAMPLE and READ for side $v$ the child answer for the leg
$(v,y)$, with $y=L^v(z)$ for SAMPLE. **Attaching** means using
the coordinate function of that answer in a child context, not
sampling an answer independently. On any supported pair of
introspection questions use the following joint rule, also allowing
one or both questions to be inactive in detyping. Inactive
measurements are trivial. Within each of the blocks specified below
we have an ordinary joint PVM for the coarse labels: multiply the
commuting projections on the edge. Postprocess it with the indicated
classical child data.

* **No attachments.** Use the auxiliary joint PVM with scalar
  coefficients, on all of $K$.
* **One side $v$ attached**, possibly on both vertices. Work blockwise
  on $P^v_y K$, with classical parameter the single answer $a$ for
  $(v,y)$. Give that same answer to each attached vertex. All the
  coarse measurements involved preserve the blocks. Indeed, excluding
  loops, the edges involving attachments in J, Figure 9, are
  PAULI-$Z$–SAMPLE, SAMPLE–INTRO, INTRO–READ, READ–HIDE-$\ell$
  for the corresponding side, and the game edge treated next. The
  first two use diagonal seed data (the full PAULI-$Z$ PVM refines
  $Z_z$); the next two use the refinement and commutation proved
  above. A single active vertex also preserves its blocks.
* **Both sides attached.** This can only be the game edge. The two
  coarse labels are diagonal, with the pair in $e_i$. On basis
  index $i$ use the actual answer pair in $W_{e_i}$, in the order
  prescribed by the side tags.

For fixed classical data these are PVMs supported on answers accepted
by the actual introspection decider. For one side, the equalities
in the sampling and reading checks use the identical answer, and
the remaining auxiliary checks are unaffected. For two sides this
is exactly the definition of $W_{e_i}$, since test 4 calls the
actual child decider. The sampler and decider calls fit $R$ steps.
The restored fields are in the honest formats of J, Figures 10–11
and Section 8.3.2: the seed or question and dual are in $V$, and
$|a|\le R$, so fit the introspection size check (the Pauli register
has $2^m\log_2 q$ bits with $2^m\ge R$, $\log_2 q>1$; the fixed
vector fields use at most two such registers). Unchanged auxiliary
labels already passed the same checks. If only one view is active
there is no edge predicate to meet. Even in that case its local
label and length are valid by the loop and the same size bounds.

In particular, taking either marginal gives the **individual**
coarse measurement with its own attachment, or the individual
unattached measurement. On a game edge this just restricts a
one-leg function to $W_{e_i}$. On a one-side edge it is the ordinary
marginal identity for a joint PVM, for every fixed $a$. For the
unattached partner the blockwise restrictions reassemble to its
original matrix. These are identities at both endpoints of matrix
entries, not just equalities of probabilities.

### 5.2 Why the original answer reduction preserves this form

Here we need the specific support of J, Sections 9.2 and 10.5.2.
A single seed $s$ of the detyped introspection sampler fixes a pair
$q_A,q_B$ of introspection questions. In the answer-reduced typed
game the ORACLE role gets $s$, an isolated role $v$ gets $q_v$.
The two roles in one sample always use the **same** $s$, even when
both are oracles. The additional PCP questions do not change this
fact. Thus for one supported pair the two outputs are functions of
just **one** of the joint PVMs above, with the very same classical
parameters. If there is just an isolated question one uses only
its marginal. If both roles are identical and isolated, use the
same outcome twice.

For each accepted introspection transcript fix one classical PCP
completion from J, Theorem 10.28(3), for the actual detyped
introspection decider, not the auxiliary acceptor. Existence applies
by the bounds (160); take the first proof in a fixed ordering if
necessary. Its first two polynomials are the prescribed encodings
of the two individual answers, with the prefix and blank convention
of J, Section 10.6. They do not depend on the other answer. An
oracle returns the requested point evaluation or line restriction;
an isolated role returns the corresponding datum of its own
encoding when queried for its block, and a formatted zero otherwise.
This rule passes J, Figure 14:

* same type sees the same data and gives the same answer;
* the isolated point agrees with the corresponding oracle component;
* every tested line restricts the same polynomial as the point on it,
  and the individual proof blocks agree with the bundled evaluation;
* the game check accepts at **every** point, since the classical
  completeness probability is one on the finite uniform point set.

The overlaps of point registers used here are precisely (161).
The argument is pointwise in joint outcomes; it does not require
a simultaneous assignment to different introspection contexts.
If both oracles occur they use the same fixed completion. If a
marginal is isolated its response is independent of which $s$
realizes its question. Thus the common-leg identities still hold.
Detype, anchor and detype as in J, Sections 6.3 and 11.1: a lone
active question uses its individual measurement, with the anchor
always answered by $0$. These operations preserve the same
description. This covers a parent coordinate, including its
automatically accepted contexts.

### 5.3 Matrix entries and the side condition

For a function $f$ of the two parent answers, $F(f)$ is the sum of
the joint projections weighted by $f$ of their postprocessed outputs,
with classical parameters retained. More explicitly, we have exactly
the following possibilities:

1. an ordinary scalar-entry matrix;
2. a direct sum over $y$ of matrices $F_y(f;a)$ on $P^v_y K$, with
   entries functions of the answer $a$ on the common leg $(v,y)$;
3. a diagonal matrix with $i$-th entry a function of the pair in
   $W_{e_i}$.

In case 2 an entry crossing blocks is zero; otherwise restrict the
answer function at both endpoints. Case 3 uses no extension off the
winning set. Unit and adjoint hold pointwise. Common-leg agreement
follows from the marginal argument, also when different descriptions
of a joint measurement are needed for the two contexts. For (1),
in case 1 use ordinary PVM multiplication. In case 2 all nonzero
terms have $i,j,h$ in one block and the product at $j$ is the
restriction of the product as functions of the **same** $a$.
Its class transfers to any context in that block, so summing gives
ordinary matrix multiplication for fixed $a$, followed by restriction.
In case 3 only $i=j=h$ contributes and multiplication is pointwise
on $W_{e_i}$. This verifies (1) in the linear quotient, including
when some leg answers are absent from particular winning sets.

Finally, in a supported coordinate if two individual leg entries
are nonscalar and change context, case 1 is excluded and case 3
is diagonal. In case 2 both belong to the same side $v$, since
each individual matrix is a marginal of this **one** block
description. This verifies the side condition. In particular it
would not suffice merely to know that compression preserves perfect
play. A joint nondiagonal oracle carrying two freely varying child
answers could invalidate the four-cycle argument.

## 6. Starting the construction without an infinite assumption

First, for each $H_n$ there is a perfect order-one table independently
of the next game. This step must not assume a perfect child strategy.

At the **zero seed** of $H_N$ both graph views in the outermost
detyped anchor of every coordinate are inactive. The zero seed
therefore gives the two zero questions, and canonical tuples of empty
answers are accepted. This uses J, Figure 2, Definition 6.17,
Section 11.2 and Figure 16. Fix that single winning child transcript.

Use the following compatible **edge distributions** in typed
introspection, not a joint quantum realization. Put both PAULI
answers, all point and line data, both kinds of PAIR answers and
all sampling and hiding vector fields equal to zero. Use the fixed
child answers in the corresponding INTRO, SAMPLE and READ slots.
The CL functions send zero to zero; all dual maps are linear.
Consequently these deterministic data pass the sampling, hiding,
game and consistency checks. For the Pauli subgame (J, Figures
4, 7, 8), use the following exception for the magic-square questions.

* When $\gamma=0$, give zero there too. The active pair and point
  checks then agree.
* When $\gamma=1$, fix cells 1 and 5 to bit zero and give every
  other variable a fair marginal. For a row or column take the
  uniform distribution on assignments with those fixed bits and
  the required parity (odd only on column three). Each line contains
  at most one fixed bit. Each unfixed bit is fair, by flipping it
  together with another unfixed bit on the line. On an incidence
  edge use the line sample and its indicated bit, and on a loop copy
  the sample. The only point links to the square are to the two fixed
  cells and require zero. Inactive pair checks impose nothing.

The square question includes the data determining $\gamma$ and
these data agree across an incidence edge. Thus all marginals are
well defined. Any unconstrained edge can use a product of marginals.
There is no claim that the square has a deterministic solution.

Pass these distributions through detyping as above. To obtain
answer-reduction **edge distributions**, sample the joint answers
for the one underlying seed and use the classical postprocessing
of Section 5.2. An isolated player's marginal is independent of the
unseen seed by the compatibility just proved; an oracle has the
seed in its question. Inactive views and anchors are handled by the
same fixed answers, then take products. This proves the order-one
assertion and nonemptiness of every $W_e$, with no recursive premise.

Now fix the increasing chain $n_0=n$, $n_{t+1}=2^{n_t}$. At each
level fix once and for all the finite transfer data of Sections 4–5.
The space of order-one tables is nonempty and compact: it is a
closed subset of a finite product of probability simplexes. The
order-one transfer followed by repetition is continuous (linear in
each copy before taking their product). For each depth $D$, choose
the preceding order-one solution at level $D$ and transfer it back
to zero, filling later levels arbitrarily by order-one solutions.
Take a subsequence converging at every fixed level, by successive
subsequences and the diagonal argument. For each level its transfer
equation holds eventually along this subsequence, so holds in the
limit. This is the only infinite boundary choice.

With those compatible order-one tables fixed, define order two at
**all** levels using child order one, and order three using child
order two. The square argument in Section 3 now uses order three
at the next level to certify the identity at every level, including
the products. In particular it does not invoke order four at any
level. Define order four using order three; continue by induction
on the length. At each stage the single-coordinate table is formed
before its product, and its lower orders are the ones already used
because all formulas are unchanged. This gives tables to all orders
and hence by Section 2 a perfect commuting strategy at $n_0$.
Taking $n_0=C_0$ proves the theorem.

## 7. Scope and reproducibility

The only data supplied from finite completeness of introspection
are the auxiliary matrices for **the same sampler with a trivial
input decider**. This is a cited theorem, not an extrapolation from
a numerical example. In particular the proof uses J, Theorem 8.3(1)
for the construction to which J applies it in Section 12.1. It does
not address alternative implementations that fail the paper's
finite completeness or format guarantees. No algorithm computing
the limiting trace, finite-dimensional approximation of it, or
general commuting soundness theorem is asserted.

The accompanying standalone checker verifies the finite case splits
used for reblocking and descent of the square identity, the register
and role compatibility cases, the fixed-bit edge distributions,
detyping and zero response rules, and exact algebraic transfer
checks. It includes deliberately false inputs which must fail. It
does not replace the quantified arguments (in particular compactness,
the induction, and Hilbert space completion), reprove the cited
theorems, or instantiate the enormous machine-dependent game.

### Guide to the independent finite checks

* For the cycle check, partition the positions separately according
  to equality of the two question tags, using restricted growth
  strings. For each transition choose any subset of its common legs
  as dependencies. A monomial is a mask of its original positions;
  it can be placed at a context containing their dependencies.
  Scalar factors can be pulled out. The checker searches cyclic
  words of masks connected by splitting or merging colocated
  monomials, allowing **no more than $r-1$ slots**. It compares
  all choices of the first join. This checks formal identities,
  not sampled numerical moments. A path that needs no such splitting
  (two shared legs at identical contexts, for example) is included.
  The only unresolved patterns through length four are the two
  orientations of the rectangle. The role check tests those patterns
  against the actual attachment edges, including the two directions,
  loops, oracle, isolated and inactive cases. Vertices elsewhere in
  the Pauli test are equivalent for this computation: none attaches.
* The graph check projects arbitrary graph sampling to the two
  encoding flags and two revealed adjacency bits, and also runs
  the complete two-vertex sampler. The bottom check constructs
  the parity distributions independently from the row/column
  predicates. The PCP check is about provenance of the polynomials
  on the question types, not a test of the cited PCP theorem.
* The matrix check is a separate finite regression example, **not**
  a proposed strategy for $G_M$. It uses the four binary seed pairs
  as basis indices; the child has a qubit per side, measuring in
  the computational or Hadamard basis according to its question.
  The joint diagonal control reads both answers. The READ control
  keeps one question and reads the other seed bit in the Hadamard
  basis. The checker builds the resulting rational projections,
  checks both refinements, joins entries via the middle context,
  and compares two cyclic pairings against direct matrix products.
  The separate restriction check allows different sets of admissible
  answers at the two endpoints, even missing individual leg values.
