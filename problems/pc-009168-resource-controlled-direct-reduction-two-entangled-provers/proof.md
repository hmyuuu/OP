# Eliminating provers by testing teleportation with fresh Pauli keys

**Partial Result for [PC-9168](https://openrsi.foundation/openrsi-physics/commons/p/PC-009168/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result

Let \(G\) be any one-round game from the question. Write its questions
as \(x,y,z_1,\ldots,z_f\), where \(f=k-2\), and call the first two
players A and B. All the questions may be correlated. The verifier may
keep private randomness. Write \(\omega(G)\) for the supremum over
finite-dimensional tensor strategies. Pad the classical interfaces to
fixed lengths, with the usual decoding of valid answers. Use a public
dyadic \(0<D\le\Delta\) within a factor two of the gap. As usual for
gap transformations the thresholds are known to sufficient precision
(a dyadic separator with the margins used in §8 suffices).

**Theorem 1.** Fix a public polynomial budget \(M\) in
\(k,T_V,C,1/D\). There is a uniform classical two-prover interactive
proof with completeness at least \(3/4\) and soundness at most \(1/4\)
under the following hypotheses.

* For completeness use any supplied honest strategy winning with
  probability at least \(c\). After preparation, the last \(f\) players
  together use at most \(M\) wires and gates for their question-to-answer
  circuits, including the local shares they use. More generally a
  polynomial-time conversion to this form losing at most \(D/8\)
  in success suffices.
* For soundness assume only \(\omega(G)\le s\).

There is **no public upper bound** on the shared state preparation,
the size of the first two players' shares, or their answer circuits.
Unused purifying systems can go to either of them. The compiler, new
verifier and communication cost are polynomial in
\(k,T_V,C,M,1/D\). The honest circuit transformation, resulting gates
and qubits cost polynomial in those parameters and \(m,T_P\).
The format allows any number of input bits and output bits within
these budgets. As usual circuits include their classical control costs
and use a fixed finite gate set, for example Clifford+T with reversible
classical gates. A budget for a different efficiently compilable gate
set can include compilation to the required precision.

**Corollary 2.** If each of the last \(f\) players gets one bit and
answers one bit, the original honest strategy needs **no size promise
at all**. The other two interfaces remain arbitrary. This includes
three-player games with just one binary question and answer interface.
There is also an unbounded gate count version with polynomially many
possible questions per removed player, polynomial local input
dimension and arbitrary answer lengths. See §§9–10.

**Theorem 6 (§11).** The same reduction permits an interactive
stage involving only B, followed by arbitrary adaptive interaction
with the bounded players, followed by an interactive stage involving
only A. The two outer stages allow unbounded strategies.

The output can have polynomially many rounds. The construction leaves
arbitrary one-round games and general input interaction open.
In particular it does not give a way to set \(M\) from the verifier
alone for unrestricted honest circuits.

### Why this is a prover reduction

Even with three binary interfaces, simply grouping a pair can
increase the value for **every** choice of pair. Give all three
players independent fair bits \(x_i\), privately sample one of
\((1,2),(2,3),(3,1)\) with probabilities \(1/2,1/4,1/4\), and
test \(a_j=x_i\) for the sampled \((i,j)\). The separated value
is exactly \(1/2\) by no-signalling. Any merged pair can satisfy
its own edge with certainty while the other edges still pass
with probability \(1/2\). The binary corollary applies even
when the two other interfaces are enlarged without a size bound
on their local strategies.

Two-prover delegation of a bounded computation alone gives no reason
why an unbounded B's answer and a delegated player's answer should
come from separate tensor factors. Here B must give its game answer
**before** performing any delegated measurements. The tests extract
an array of Bell pairs after this answer, using a single isometry on
A independent of B's question and answer. In the comparison strategy
A's half of a fresh array is used during state preparation. The other
halves are distributed to the removed players. No delegated quantum
register stays with B. The analysis must also handle adaptive
measurement requests. Testing every fixed request sequence separately
would generally cost exponentially much. Lemma 4 below gives equality
of weighted states for each prefix using independent random requests
in the test.

## 2. Circuit representation and layout

A can announce descriptions of the bounded circuits to the verifier
before it draws any game randomness. The verifier validates the gates,
wires and output positions, and makes the description public to both
players. Invalid descriptions are replaced by a fixed valid layout.
A dishonest announcement simply conditions the shared state before
play. Any resulting mixture is allowed in the original game. We work
conditionally on a description, with all numeric bounds padded using
the **public maximum**. Alternatively use a fixed universal circuit.

Each circuit uses ordinary data wires including blank work wires and
a question register initialized to zero. In the simulation the
verifier applies the question by updating an initial Pauli frame.
The circuit ends in computational basis measurements. Deferred
measurements and reversible Boolean control give this form with
polynomial overhead. One can use real gates
\(X,Z,H,\mathrm{CNOT},\mathrm{Toffoli},\mathrm{controlled}\text{-}H\).
For clarity, give each such player a private ancillary eigenvector
of \(J=XZ\) with eigenvalue \(i\), prepared in the shared state.
A phase \(T\) is implemented by applying
\((I+J)/\sqrt2=HZ\) to that ancilla controlled by the data bit.
This implements \(e^{i\pi/4}\) on the one branch and returns the
ancilla unchanged. Powers and inverses suffice. Controlled \(Z\) is
Clifford. Controlled \(H\) is implementable exactly by conjugating
controlled \(Z\) by a target rotation about \(Y\) through \(\pi/4\),
a Clifford conjugate of \(T\) up to global phase.
All constant gate types \(U\) are real and map every Pauli under
conjugation to a Clifford. For a controlled Hermitian Clifford \(V\),
the control \(X\) maps to \(X\otimes V\), the control \(Z\) is fixed,
and a target Pauli maps to a Pauli followed by a controlled Pauli
with a possible control phase in \(\{1,i,-1,-i\}\). These are
Cliffords. This covers both non-Clifford types above.

Use the real Pauli representatives \(P_{a,b}=X^aZ^b\) with binary
vector indices. Ignore global signs in gate updates. For an \(h\)-wire
gate \(U\), write \(d=2^h\) and set
\[
 |\Phi_d\rangle=d^{-1/2}\sum_j |j,j\rangle,\qquad
 |U;t\rangle=(I\otimes P_t U)|\Phi_d\rangle .
\]
The \(d^2\) vectors for fixed \(U\) form a real orthonormal basis by
Pauli trace orthogonality. Bell measurement means the basis
\(|I;o\rangle\). Measuring the current wires and the first half of
\(|U;t\rangle\) with outcome \(o\) gives the unnormalized map
\(d^{-1}P_t U P_o\), by contraction of the two sums. This holds with
any reference. Each pair is read by its \(XX,ZZ\) signs in a fixed
order, which determine \(o\).

Allocate \(N\) qubit pairs across the two new provers. On B's side
denote the qubits collectively by E. They include the following.

1. Data wires for all the removed players.
2. Resource blocks R. Put an identity teleportation block before
   computation on **every** wire. For each elementary gate \(U\)
   allocate a block for \(U\) and a bank of \(4^h\) blocks for
   \[
        K_v=(U P_v U^T)^{-1}, \qquad v\in\{0,1\}^{2h}.
   \]
   Each is a real Clifford. Distinct indices use distinct blocks,
   including when the actions agree up to phase.
3. Idle pairs if necessary. Choose \(N\ge2\) a power of two bounding
   the total pairs, the number of resource blocks, the number of
   measurement steps and the total number of raw answer bits along
   any path. Increase it to the next power of two as needed. It is
   polynomial in the public parameters.

For honest play the new provers also share the original state,
with A holding all the removed shares. A first teleports the data
into E, reporting the Bell outcomes \(l\). A next measures its resource
halves in their respective bases \(\{|U;t\rangle\}\) and reports all
labels \(t\). This prepares the indicated states on B's halves, since
the bases are real. These are efficient measurements by applying the
inverse basis change (move \(U\) to the first half by transposition).
The labels are independent uniform conditional on the data teleport.
A can now receive \(x\) and play A. B plays its original \(y\) and
returns \(b\) before seeing any measurement requests. All these
operations on disjoint parties can be ordered as in §3.

### The request algorithm

For each removed player separately initialize the frame with \(l\)
and the question bit flips, so that the physical state is \(P_p\)
times the desired state. Identity teleportation updates the frame to
\(P_t P_o P_p\). Then for each \(U\) in public order do the following.

* Ask for Bell measurements through the block for \(U\). With raw
  outcome \(o\) send the bank index \(v=o+p\) (binary addition on
  the affected wires). At this instant the physical output equals
  \(P_t K_v^{-1}\) times the intended gate output.
* Ask for Bell measurements through \(K_v\). If their result is \(o'\)
  and the bank block label is \(t'\), the new frame is
  \[
        P_{t'}K_v P_{o'} P_t K_v^{-1}.
  \]
  This is a Pauli. Continue on the new output wires.

Measure the designated outputs in \(Z\) and undo frame bit flips.
All the routing is determined by the layout and earlier bank indices.
B sees only these indices and the fixed requests, never \(l,t,x,z\)
or decoded results. Each Bell teleport on up to three wires is one
step with all its raw bits returned together. Use a fixed order of
players and gates, performing all initial identity steps before any
gate and all final readouts after the gates. The algorithm makes
sense with arbitrary labels
and states, even ones on which the frame interpretation is false.
On such states the **ideal** algorithm still defines separate local
measurements, one for each removed player.

## 3. Five experiments

First sample the original questions privately and always take B's
answer to \(y\) with the same timing and interface. Then use one
of the following experiments. Messages with the same specified
content and local history are identical, including padding and
timing. In particular there are no experiment identifiers. Use
dummy waits for the other party's operations, with no information
about lengths or answers. The verifier never routes a game answer
to the other party.

More explicitly, reserve an A slot for a single, a context or
the request for \(l\), then a slot for a prediction or a request
for \(t\) if applicable, then a slot for \(x\) in Play. B receives
the same fixed waits during these slots, followed by its first
post-answer request, either a single, a context or the start of
the path. The path test samples its whole setting string privately
in advance. Thus A can receive its single in the first slot
without any earlier messages revealing the experiment. Distinguish
different kinds of local requests by tags. Canonically parse or
pad all replies, keeping the schedule independent of their contents.

* **Calibration** uses the single observables and contexts of §4
  on the post-answer state. Let \(\epsilon_0\) be its failure rate.
* **Path** runs the measurement sequence on B with all bank indices
  chosen independently uniformly, supplied at their usual times.
  Choose one raw bit position uniformly with padding to \(N\)
  (unused positions always pass). Ask A for the single named real
  Pauli corresponding to that \(XX,ZZ\) or \(Z\) sign and compare.
  Its coordinates can be computed from the sampled path. Write
  \(\epsilon_1\) for failure probability.
* **Preservation** collects \(l\) from A as in §2. Pick a qubit of E
  uniformly and \(X\) or \(Z\) uniformly. For a resource qubit ask
  A after \(l\) to predict B's single named measurement, and ask B
  that name as in calibration. Other positions pass. Write
  \(\epsilon_2\) for failure probability.
* **Resource** collects \(l,t\) from A as in §2. Pick a resource
  block uniformly with padding to \(N\). For its \(q=2h\le6\)
  qubits set \(F=|U;t\rangle\langle U;t|\) with the indicated block
  gate and label. Sample a uniform Hermitian Pauli tensor \(P\)
  on the block. Estimate \(\operatorname{Tr}(F\rho)\) by
  \[
           2^q \operatorname{Tr}(FP)\, b_P ,
  \]
  where \(b_P\) is B's single named sign. Use \(+1\) for identity
  and a zero term for odd numbers of \(Y\)'s. This is unbiased for
  ideal measurements by the Pauli expansion, since \(F\) is real.
  Use dyadic coefficients rounded to absolute error at most
  \(\eta\) **after** scaling. They are in \(\mathbb Q(\sqrt2)\)
  before rounding and can be enclosed by bisection. The signed
  loss is one minus the estimate, zero on padding, with expectation
  \(L_3\). Its absolute value is at most 66. B never learns the
  label or the coefficient.
* **Play** collects \(l,t\), then asks A for its answer to \(x\).
  Run the request algorithm on B, and use the original predicate
  with the decoded answers. Let \(p\) denote success probability.

Experiment selection and the conversion of signed scores to a bit
are in §8. Honest play has zero first three losses, \(|L_3|\le\eta\),
and the original game success on the supplied circuits.

## 4. Calibration with polynomially many contexts

This section includes the robustness estimate to specify the dependence
on precision. Use the whole set of single names for nonidentity real
Hermitian Pauli tensors of weight at most six on \(N\) sites. A sign
on a name is handled by classical output negation. Use the following
commuting contexts.

* Each pair of different-site \(X,Z\) generators can be queried jointly,
  with either choice of generator on each site.
* For each nonsingle-generator name include its defining product
  context. Split disjoint factors into two pieces with even \(Y\)
  counts by grouping \(Y\)'s into pairs. For the irreducible pair use
  \(Y_iY_j=-(X_iX_j)(Z_iZ_j)\). For each product \(R=\pm PQ\),
  query the three signs and check their product. Recursion terminates
  at generators and requires at most twelve leaves for weight six.
* For each ordered pair \(i\ne j\) put
  \(a=X_i,b=X_j,c=Z_j,d=Z_i\) and include the rows and columns
  \[
        \begin{array}{ccc}
        a& b & e=ab\\
        c& d & f=cd\\
        g=ac & h=bd & u=gh
        \end{array}
  \]
  with product \(+I\) except for the last column with product
  \(-I\). In this display \(gh=Y_iY_j=-ef\).
  All three entries commute within each row or column.

Use single vs same single, and for every context and every entry,
context vs that single, in both orientations. Check agreement and
any required parity. Sample the elementary tests uniformly padded
to \(2^{24}N^6\), padding passing. This suffices by
\(\sum_{j=1}^6 {N\choose j}3^j\le 6\cdot3^6N^6\) and the context
counts above. Honest measurements on Bell pairs succeed perfectly.

**Lemma 3 (calibration).** Put
\[
      \delta=2^{44}N^9\sqrt{\epsilon_0}.
\]
There are local isometries under which the post-answer state is
within vector norm \(\delta\) of
\[
       |\Phi_2\rangle^{\otimes N}_{A_E E}\otimes|\xi\rangle_{J_A J_B}
       \tag{1}
\]
and each single name on the actual state is within \(\delta\)
of the corresponding ideal Pauli acting on (1). Norms here and
below for pure states with external classical flags are root mean
square over the flags. Use the same flag probabilities in (1).
A's isometry is independent of the original questions and \(b\).
B's may depend on \(y,b\). Hidden purifications can be included on
the junk systems.

**Proof.** Purify locally, using projective dilations on fresh
ancillas for each question and extending operators off the used
subspaces. Record \(y,b\) as controls on B and carry verifier flags
in a direct sum. Suppress flags in vector estimates. Each agreement
test gives a difference of reflected vectors of norm at most
\(e_0=2^{13}N^3\sqrt{\epsilon_0}\). The same bound holds for a
context parity product minus the specified sign. Indeed squared
norm is four times failure probability. A context entry differs
from its same-side single by at most \(2e_0\) via the opposite single.

Here is the error accounting for word manipulation. A suffix of
\(j\) single reflections acting on the state can be moved to the
opposite side in reverse order with cost \(je_0\), transferring
the rightmost first. A same-side replacement with state error \(r\)
therefore costs at most \(r+2je_0\) in front of that suffix. A word
of at most three context entries differs from the corresponding
single word by at most \(12e_0\), replacing from the right.
Consequently each signed product relation holds on the state to
\(13e_0\) (order the context product so left multiplication cancels
the desired factors), and cross-site commutations to \(24e_0\).
In the square \(gh\) and \(-ef\) are within \(26e_0\). Substitution
of the two factors on each side costs at most \(28e_0\) per side.
Thus \(acbd\) and \(-abcd\) agree to \(82e_0\). Cancel \(a\) on the
left and move \(d\) to the opposite side to obtain anticommutation
of \(c,b\) to \(84e_0\). This covers every site. The same calculations
apply to both players.

For either side write \(W_g=X^\alpha Z^\beta\) for its ordered
generator word, \(g=(\alpha,\beta)\in\mathbb F_2^{2N}\), and use
the isometry
\[
       Vv=2^{-N}\sum_g |g\rangle W_g v .
\]
For a generator \(s\), sorting \(W_g W_s\) into
\((-1)^{\beta_g\cdot\alpha_s}W_{g+s}\) costs at most
\(2^{12}N^3 e_0\) on the state. There are at most \((2N+1)^2\)
swaps with suffix length at most \(2N+1\), and cancellations are
exact. Thus \(VW_s\) intertwines to this accuracy with
\[
      L_s|g+s\rangle=(-1)^{\beta_g\cdot\alpha_s}|g\rangle .
\]
The \(L_s\) have the exact Pauli relations, as follows directly
from these signs. Choose a basis of the simultaneous \(+1\)
\(Z\)-space, then translate it by the \(X\)'s. This identifies the
register with \(N\) ideal qubits and a multiplicity space.

For a general name recursively substitute the product contexts.
There are at most eleven internal substitutions and twelve leaves
since each \(YY\) pair contributes four generators. Each substitution
costs at most \((13+24)e_0\) by the suffix rule. Intertwine the
resulting word one generator at a time, from the left, using the
same suffix rule for the difference of two isometries with
generator actions. The total error per name is at most
\(2^{17}N^3 e_0\). In particular, for each ideal paired \(XX,ZZ\)
stabilizer the two extracted single generators agree to
\((2^{13}N^3+1)e_0\). The commuting stabilizer projectors give a
total squared norm outside the Bell subspace bounded by the sum
of their failure probabilities. Project and normalize separately
per flag, using any unit junk vector at zero projection. The
root mean square vector change is at most
\(2\sqrt{2N}(2^{13}N^3+1)e_0\). Together these bounds are below
\(\delta\), proving the lemma. \(\square\)

For use in comparisons, extend all post-isometry instruments to
the whole target spaces, agreeing on the image. On (1), replacing
an experiment's one single-name check by the ideal one changes
its probability from the original by at most \(4\delta\).
This follows by applying the two projectors \((I\pm P)/2\) and
the vector bounds, with any opposite-side instrument by
contractivity. For a random name picked from opposite-side
answers one must account for branching. In the resource test the
**block and Pauli name can be sampled independently of the labels**.
Only the scoring coefficient depends on them. The other tests
also use independently sampled names (for the path, conditional on
the independent path coins). Thus the same bound applies, with
a factor at most \(2\cdot66\) for the signed estimate.

## 5. Tests on the reference state

Work on (1), leaving both junk systems otherwise unrestricted.
Keep the actual A instrument producing \(l,t\), then later an
answer given \(x\). Keep B's actual path instrument, which may
depend on \(y,b\). Denote the path discrepancy with ideal A by
\(u\), the preservation failure with ideal B by \(v_0\), and the
average ideal block infidelity with padding by \(w\). Then
\[
 u\le\epsilon_1+4\delta,\qquad v_0\le\epsilon_2+4\delta,\qquad
 0\le w\le L_3+K\sqrt{\epsilon_0}+\eta,\quad K=2^{64}N^{12}.
 \tag{2}
\]
Only calibration and elementary Pauli expansion enter (2).
In particular we have not assumed that B's adaptive behavior
on a postselected state is certified.

Use trace distance \(\mathcal D(\rho,\sigma)=\|\rho-\sigma\|_1/2\).
In a flag sector let \(\rho_l\) be the subnormalized marginal
on B after \(l\), and \(\rho_{l,t}\) the refinement after A's
second message. Summation over classical indices below means a
block diagonal state when the indices are retained. Put
\(\sigma_l=\operatorname{Tr}_R\rho_l\). We claim that the marginal
with both messages retained is within average distance
\[
        \gamma= 3N\sqrt{v_0}+2\sqrt{Nw}
\]
of the ensemble
\[
     \widetilde\rho_{l,t}
        =\sigma_l\otimes\frac{1}{2^{|R|}}
             \bigotimes_j |U_j;t_j\rangle\langle U_j;t_j|.
        \tag{3}
\]
Here \(|R|\) counts resource qubits. There is one label per basis
vector, hence \(2^{|R|}\) tuples.

For any resource generator \(P=X_i,Z_i\), its prediction error
\(p_P\) implies distance at most \(2\sqrt{p_P}\) between the
state with \(l\) retained and its conjugate by \(P\). Indeed on
a purification the predicting reflection on A and \(P\) have
vector difference \(2\sqrt{p_P}\), and the former leaves the
marginal fixed. Twirl by each generator, averaging conjugation
and identity. These channels commute. Telescoping by contractivity
costs at most \(\sum_P\sqrt{p_P}\le 2N\sqrt{v_0}\) in flag average.
The fully twirled state is \(\sigma_l\otimes I_R/2^{|R|}\).

On the other hand, a joint basis measurement on R after \(l,t\)
would give \(t\) except with probability at most \(Nw\), by the
union bound on different blocks. Compare coherently copying the
old label into a fresh register with coherently writing the basis
measurement there. The overlap of the two purifications is the
agreement probability, so the distance is at most
\(\sqrt{2Nw}\) on average. Discard the old label and dephase the
new one. The second construction now just measures R after \(l\),
since summing over the old label is a local trace-preserving
operation on A. On the twirled state this gives exactly (3).
This proves the claim, including correlations with B's junk.

For either actual or ideal paths we may pass to a purification
of (3) at average distance at most \(\sqrt{2\gamma}\), retaining
the same A answer measurement. To see this, purify each conditional
B state using A's remaining system with extra workspace. Choose
purifications of the new blocks attaining the root fidelities
with the old ones by the polar decomposition, keeping copies
of \(l,t\) as flags. The overlap summed over blocks is at least
\(1-\mathcal D\) by the fidelity inequalities, giving the stated
bound by concavity. This comparison may depend on every flag.
It is used only to bound a distance, never to construct a source
strategy. In (3), summing over \(l,t\) recovers exactly the original
B marginal
\[
      \rho_* =2^{-N}I_E\otimes \xi_{J_B}.
      \tag{4}
\]
This last identity uses the exact Bell product in (1).

## 6. From a random path to an adaptive path

Condition on the flags of (1), including all original questions.
A path prefix consists of the settings \(s_{\le j}\) through
step \(j\) and raw outcomes \(r_{<j}\) up to but excluding that step.
Only bank indices vary, and \(q(s_{\le j})\) is their product
probability under independent uniform choices. For fixed settings
let \(E_{<j}\) be the product of the ideal outcome projectors at
the preceding steps. These act on disjoint qubits, including when
the output half of a previously used resource is later measured.
A gate's output half was untouched by its own Bell measurement.
Let \(\mathbf1_s(l,t,r_{<j})\) indicate that the request algorithm
with those raw outcomes would have chosen those settings, up to
and including the current one.

**Lemma 4 (prefix identity).** For the ensemble (3),
\[
 \sum_{l,t}\mathbf1_s(l,t,r_{<j})
       E_{<j}\widetilde\rho_{l,t}E_{<j}
     =q(s_{\le j})E_{<j}\rho_*E_{<j}.                         \tag{5}
\]
This holds as an operator on all of B, with the measured qubits
retained. In particular it holds also when some bank requests
are exponentially unlikely.

**Proof.** First consider the initial identity teleports. There are
no choices then. Before all of them finish, (5) is just linearity
and (4). For the rest fix \(l\) and any state of the data and
reference conditioned on it. Each Bell result on \(h\) wires
has probability \(4^{-h}\) independent of this state and of the
resource labels, by the contraction in §2. Measured pairs factor
out in the specified rank-one Bell states. After all identity
steps the frame on each active wire is a uniform Pauli independent
of the others, even conditional on \(l\) and the raw prefix.
Indeed each receives a distinct independent output mask. The
underlying logical state is independent of these masks. Idle
qubits and junk are included in its reference.

For explicit induction at the start of a gate, condition on the
previous settings and raw outcomes. Unused blocks have independent
uniform labels. Active wire frames are independent uniform Paulis,
also independent of the logical state. The next raw \(o\) is
uniform. For the affected wires the index \(v=o+p\) is consequently
uniform given the raw prefix including \(o\). Conditioning on its
specific value does not change any other active frame. **Before**
the bank measurement the affected output is masked by the unused
fresh \(P_t\) of the gate just traversed, independent of this
index. Thus even at this intermediate prefix the affected wires
twirl to the identity independently of the reference. After the
bank measurement its new \(P_{t'}\) makes the updated frame uniform
and independent, by the formula of §2. The logical action of this
two-step procedure is \(U\) for every index. Unselected bank blocks
stay averaged to the identity. This establishes the induction,
including gates on several wires. One can process all initial
identity steps globally before any gates, as we stipulate here.

It follows that the probability of the settings with the specified
Bell outcomes is \(q(s_{\le j})\) times the product of their
\(4^{-h}\) factors. Conditional on them, all unmeasured active and
unused resource qubits average to the normalized identity, and
measured pairs are the fixed Bell projectors. The untouched
reference has its original marginal since the logical operations
are unitary. Averaging \(l\) restores the idle and junk marginal
in (4). This is precisely the right side of (5). Final \(Z\)
readouts have no subsequent choices, so projection of this same
identity gives (5) throughout the readouts. \(\square\)

**Lemma 5 (adaptive comparison).** On (1), the difference in
success probability between Play with actual and ideal B path
measurements is at most
\[
           2\sqrt{2\gamma}+4N\sqrt{Nu}.                       \tag{6}
\]

**Proof.** First work on a fixed path. Use a projective dilation of
B's full sequential strategy with prefix projectors \(D_{\le j}\)
on one enlarged space. For precision, one may retain all outcomes
coherently in fresh record registers, controlling later operations
on those records and never changing them. For fixed settings pull
the record projectors back through the unitaries to the start.
Earlier records commute with the later unitaries, giving the same
prefix projector for every continuation. For each next setting,
the children partition \(D_{<j}\). Include workspace in \(J_B\)
in (4). Equivalently a branch is represented by its input-space
projector rather than its physical post-measurement vector, since
only classical B outputs are used and the other side commutes.

On (1) mirror the ideal prefix on \(A_E\) by transposition.
For each fixed setting sequence the ideal parities commute.
Their joint mirror has exactly the individual marginals sampled
by Path. Hence the probability of disagreement of any prefix bit
with the actual B record is bounded in flag and random-path average
by \(Nu\), by the union bound. For each prefix length this yields
\[
   \mathbb E_{\rm flags,s}
       \sum_{r_{\le j}}\|(D_{\le j}-E_{\le j})\sqrt{\rho_*}\|_2^2
       \le 2Nu,                                               \tag{7}
\]
where \(\|\cdot\|_2\) denotes the Hilbert–Schmidt norm. Indeed
replace \(E_{\le j}\) acting on the purification by the mirror
on A, expand the squared norms, and use commutation across sides.
This argument compares whole prefix projectors. Individual
consistency on a state altered by feedback is never assumed.

Pass to the purifications in (3) at cost at most
\(2\sqrt{2\gamma}\) for comparing the two experiments. Postpone
A's answer measurement, which commutes with all the controlled
operations given the classical labels. For each \(l,t\) and fixed
original questions, coherently record the raw history using the
tree of \(D\)'s, or instead the ideal measurements. The squared
norm in each leaf gives the correct probability even jointly with
A's measurement. On a fixed history the actual step can be
implemented by a complete projective partition \(Q_o\) whose
restriction to \(D_{<j}\) is \(D_{\le j}\) for next outcome \(o\).
Assign the orthogonal complement to a fixed child. Denote the
ideal next projectors by \(P_o\). These step isometries use only
the settings and raw history, independent of any further hidden
labels.

Telescope the record isometries with the ideal steps first and
actual steps afterwards. For the term at step \(j\), the squared
norm sums over histories and outcomes. Its summand on B involves
applying \(Q_o-P_o\) to the state already projected by \(E_{<j}\).
Summing the hidden labels using (5) gives exactly
\[
 \mathbb E_{\rm flags,s}
       \sum_{r_{<j},o}
      \|(Q_o-P_o)E_{<j}\sqrt{\rho_*}\|_2^2 .
\]
This sum uses settings through step \(j\), with no dependence
on later settings. Use
\[
 (Q_o-P_o)E_{<j}
     = Q_o(E_{<j}-D_{<j})+D_{\le j}-E_{\le j}.
\]
The \(Q_o\)'s partition the identity, so the root of the sum
is at most \(2\sqrt{2Nu}\) by (7) at the two lengths. At the
empty prefix the difference vanishes. There are at most \(N\)
steps. Trace distance after reading the records is bounded by
the vector difference. Using \(2\sqrt2\le4\) gives (6).
All estimates allow mixtures by taking the flags in orthogonal
summands. \(\square\)

## 7. Returning to separated players

Let \(p_{\rm id}\) be Play on (1) with ideal B path operations
and the actual A instrument. We show
\(p_{\rm id}\le\omega(G)+\delta\).
This is the point at which conditioning on \(y,b\) must be removed.

In the source strategy start from the new provers' state **before**
B receives \(y\). Apply only A's isometry of Lemma 3 and discard
the extracted \(A_E\), keeping \(J_A\). B uses its original answer
instrument, with no path. For each \(y,b\), the resulting \(J_A\)
marginal is within average distance \(\delta\) of the \(J_A\)
marginal in (1). Indeed B's post-answer isometry cannot affect
this marginal, and partial trace is contractive. Discarding \(A_E\)
commutes with B's instrument, hence the answer weights also agree.

Still during shared state preparation, A creates **fresh** Bell
pairs \(A'_E E'\) locally, and applies its lifted \(l,t\)
instrument to \(A'_E,J_A\). It keeps its remaining system for the
answer to \(x\). Distribute the disjoint portions of \(E'\) and
copies of the relevant classical labels to their respective
removed players. This all precedes the questions and is an
allowed preparation even for a highly malicious original
instrument. On receipt of \(z_i\), player \(i\) runs its own
ideal request algorithm locally. All steps depend only on that
player's data, labels, question and record. The procedure with
fresh pairs agrees with the ideal comparison up to the stated
marginal distance, since the ideal paths ignore \(J_B\).
This constructs a finite-dimensional source strategy. It uses
neither (3) nor any flag-dependent choice of purification.

Moving from the actual state to (1) for Play also costs at most
\(\delta\). Combining with (6) proves
\[
 p\le\omega(G)+2\delta+2\sqrt{2\gamma}+4N\sqrt{Nu}.            \tag{8}
\]

## 8. One score and constant final gap

Take \(D\) a reciprocal power of two as above. With \(K\) from (2)
set
\[
  \tau=(D/(16K^2))^8,\qquad
  a=\tau D/(4096K^2),\qquad
  \eta=\tau D/4096,\qquad
  \beta=a\tau/4.
\]
If \(\epsilon_0,\epsilon_1,\epsilon_2,w\le\tau\), (2) gives
\(\delta\le K\sqrt{\tau}\), \(u,v_0\le5K\sqrt{\tau}\)
and \(\gamma\le10N\sqrt K\,\tau^{1/4}\). By (8) the excess is
at most \(K^2\tau^{1/8}=D/16\). For example the coefficient
after taking out \(\tau^{1/8}\) is bounded by
\(2K+10\sqrt N K^{1/4}+9N^{3/2}\sqrt K\le K^2\).

Define
\[
 L=\epsilon_0+\epsilon_1+\epsilon_2+aL_3,\qquad
 S=\beta p-L .
\]
The small resource weight is important because its signed loss
can be negative for uncalibrated measurements. By (2) and completing
a square,
\[
 L\ge\tfrac12\epsilon_0+\epsilon_1+\epsilon_2+aw
      -(a^2K^2/2+a\eta),\qquad
 a^2K^2/2+a\eta\le\beta D/64 .
\]
If any of the four thresholds fails, \(L\ge a\tau-\beta D/64\)
and \(S\le0\). Otherwise \(S\le\beta(\omega(G)+D/8)\).
Thus on no inputs \(S\le\beta(s+D/8)\) without any resource
restriction on the provers. These bounds hold for each announced
description, hence also for mixtures. On yes inputs the converted
strategy gives \(S\ge\beta(c-D/8)-a\eta\ge\beta(c-D/4)\).

Choose each of the five experiments with probability \(1/8\), with
three dummy outcomes. Return a bit with conditional probability
\(1/2+8S_i/2^{16}\), where \(S_i\) is the signed term in \(S\)
estimated by that experiment, zero for a dummy outcome. This is
a valid dyadic coin because \(|S_i|\le66\). Its mean is
\(1/2+S/2^{16}\). A separating threshold is
\(1/2+2^{-16}\beta(s+D/2)\), rounded with error at most
\(2^{-16}\beta D/16\). The margins are at least
\(g=2^{-16}\beta D/8\) on each side.

Repeat sequentially \(n=\lceil 4/g^2\rceil\) times with fresh
verifier coins, accepting if the sample average reaches the
threshold. Honest provers use fresh copies. On no inputs, after
conditioning on the entire past, the remaining finite state and
local strategies are still admissible strategies for the next
trial. Subtract the conditional means from the bits. The sum has
second moment at most \(n\) by orthogonality of martingale
differences. A wrong decision in either case requires an absolute
deviation at least \(ng\), of probability at most \(1/(ng^2)\le1/4\).
No parallel repetition assertion is used.

All layout padding, enumeration of contexts, sampling, coefficient
rounding and threshold arithmetic use polynomial time. In
particular all reciprocal precisions and \(n\) are polynomials of
fixed degree, albeit large. Honest play adds Bell pairs, constant
size basis changes, local storage and polynomial classical control,
with \(n\) copies of the original preparation and answer circuits.
The description is obtained by circuit rewriting with no search
for a winning strategy. This proves Theorem 1.

## 9. Unbounded binary measurements via a cyclic register

Here the compiler can choose the budget independently of all
honest circuits. Dilate the two possible answer measurements of
one removed player to reflections \(A_0,A_1\) on a common workspace
by initializing ancillas and using \(U_i^\dagger Z_{\rm out} U_i\).
This preserves the full joint distribution on the initial subspace.
Let \(R=A_0A_1\). For a power of two
\(L_0\ge (32k/D)^2\) use the preparation isometry
\[
      J_0|\psi\rangle=
        (2L_0)^{-1/2}\sum_{j=0}^{L_0-1}\sum_{b=0}^1
              |j,b\rangle R^j A_0^b|\psi\rangle .
\]
The new player keeps **only** the index register. All old systems
may be retained as unused purification. On the index use the
two permutation reflections
\[
 B_0(j,b)=(j,1-b),\qquad
 B_1(j,b)=(j+2b-1\bmod L_0,1-b).
\]
Measure the chosen sign by a controlled permutation with a
Hadamard ancilla. This is a uniform reversible circuit of size
polynomial in \(\log L_0\), including the question control.
For every vector, including a vector entangled with a reference,
\[
 B_0J_0=J_0 A_0,\qquad
 \|B_1 J_0-J_0 A_1\|_{\rm op}\le 2/\sqrt{L_0}.
\]
Indeed right multiplication by \(A_1\) takes \(R^j\) to
\(R^{j-1}A_0\) and \(R^jA_0\) to \(R^{j+1}\). Only two orthogonal
index slots wrap. Each difference is at most two before the
normalization. The coherent sign measurement isometry
\(\sum_\pm|\pm\rangle (I\pm B_i)/2\) therefore differs after
intertwining by at most \(2/\sqrt{L_0}\) in vector norm. Telescope
over the removed players. The probability loss is at most
\(2k/\sqrt{L_0}\le D/16\).

The honest map prepares a uniform register by Hadamards, applies
the controlled \(A_0\), and uses at most \(L_0\) controlled copies
of \(R\) using comparisons with the index. A controlled dilated
reflection needs only the computation, a controlled phase and
its inverse computation. This is polynomial in the original
strategy size and \(k,1/D\). In particular no eigenbasis of a large
matrix has to be computed. The limited post-question budget in
Theorem 1 now follows from the interface alone.

## 10. A second conversion using many stored channel states

Suppose instead that each removed player's local **input**
dimension and number of possible questions are bounded by public
polynomials. Use the computational input register convention
(\(q\) qubits have dimension \(2^q\)) and an efficiently indexed
question set, for instance all strings of a specified logarithmic
length. The original circuit size, temporary workspace and answer
alphabet size need no polynomial bound in these dimensions.
Answer bit length still counts in \(C\). Here is a direct
polynomial circuit implementation of the required approximate
port selection, with its error estimate.

Pad the input dimension to a power of two \(d\) at least
\(256k/D\) and at least the original dimension, within a factor
two of their maximum. For each question precompute \(m_0\)
independent copies of
\((I\otimes V)|\Phi_d\rangle\), where \(V\) is the dilated
answer isometry for that question, ignoring padding as needed
by retaining the unused bits. Keep only each first half and
each output answer register. Extra work qubits may go to an
unused purification. The following analysis includes them.
Select the array for the actual question coherently or by
ordinary classical control.

For the current input and port \(j\)'s first half let \(\Pi_j\)
project onto \(\Phi_d\). Write \(\psi\) for the joint pure state
with reference and all ports, \(e\) for the uniform index vector,
\(s_0=e\otimes\psi\),
\[
 \Pi=\sum_j|j\rangle\langle j|\otimes\Pi_j,\quad
 Q=|e\rangle\langle e|\otimes I,\quad
 g_0=d\Pi s_0,\quad \lambda=1/d .
\]
Then \(g_0\) is unit, \(\langle g_0,s_0\rangle=\lambda\), and
reading the index on \(g_0\) gives the desired answer on that
port by Bell contraction. With \(A=m_0^{-1}\sum_j\Pi_j\),
\[
   \|(A-\lambda^2)\psi\|^2
       =\lambda^2(1-\lambda^2)/m_0,\qquad
   \|Qg_0-\lambda s_0\|\le 1/\sqrt{m_0}.
\]
For the first identity each diagonal expectation is
\(\lambda^2\) and each ordered off-diagonal expectation is
\(\lambda^4\), by tracing out distinct independent maximally
mixed first halves. The second follows by substituting \(Q\).

Apply \(r_0\) iterations of \((2Q-I)(I-2\Pi)\) to \(s_0\).
On the plane of \(s_0,g_0\) the ideal iteration replacing \(Q\)
by \(|s_0\rangle\langle s_0|\) has good amplitude
\(\sin((2r_0+1)\theta)\), \(\theta=\arcsin(1/d)\), by multiplying
the two planar reflections. The vector orthogonal to \(s_0\)
in this plane is \((g_0-\lambda s_0)/\sqrt{1-\lambda^2}\).
The two iterations thus differ on every unit vector of this
plane by at most \(4/\sqrt{m_0}\). Telescope with ideal iterations
first to bound the final error by \(4r_0/\sqrt{m_0}\).

Choose an integer \(r_0\) within one of \(\pi d/4\), computable
by elementary rational bounds, so \(r_0\le d\).
Since \(0\le\theta-1/d\le 1/d^3\) for \(d\ge2\) by integration,
the ideal angle differs from \(\pi/2\) by at most \(6/d\). The
ideal vector is within \(6/d\) of \(g_0\). Take \(m_0\) the next
power of two at least \((256dk/D)^2\). Total error is at most
\(6/d+4d/\sqrt{m_0}< D/(8k)\). Reading the selected answer and
discarding all other registers gives the same bound on joint
output trace distance with the reference. The computation needs
only uniform-index reflections, controlled Bell tests and indexing
the stored answers. All use polynomially many gates by multiplexing
over the array with reversible controls. Precomputation costs
polynomially many uses of the supplied honest circuits. Summing
the errors over players proves the second assertion of Corollary 2.
The conversions of §§9 and 10 can be used on different players
within the same total loss budget.

## 11. Adaptive interaction between two unrestricted stages

**Theorem 6.** Suppose the source has the following public order.

1. The verifier interacts with B alone.
2. The verifier interacts with the \(f\) removed players, with
   arbitrary adaptive questions and classical answers.
3. The verifier interacts with A alone and decides.

The middle stage has a fixed schedule of message slots with
fixed lengths, allowing padded local null messages. Its honest
strategies have a public polynomial bound on their total local
circuit size and wires used after preparation, including their
quantum memories. Either outer stage can be empty. All three
stages allow the verifier's decisions to depend on its private
tape and all earlier messages. Theorem 1 holds with \(r\) included
among the polynomial parameters, and with soundness for arbitrary
finite-dimensional interactive strategies. In particular the
constant amplified gap still holds. A one-round game can also
be scheduled this way by retaining all questions privately and
ignoring earlier answers in sending them.

**Proof.** Use the following changes to the protocol.

* Conduct the whole B stage before any test, identically in all
  experiments. Pad the stage to the public time bound so A's view
  of the waits is fixed. In Lemma 3 the flags are the verifier's tape and
  this stage's transcript. B's isometry can depend only on its
  own view, and A still has no game input. Conditional on the
  transcript, purify the post-instrument state as before.
* A announces a separate circuit for each middle player before the
  B stage. In each message slot a fixed segment consumes a fresh
  question register, updates a private memory and produces a fresh
  answer register measured in \(Z\). Measured qubits are retired.
  A player needing to retain its answer makes a computational basis
  copy before measurement. Dilation of each instrument, reversible
  control and storage of unused environments give this form with
  polynomial overhead. All controls depending on local history
  are gates of this fixed circuit. Enforce the wire separation and
  schedule when validating the description.
* Teleport **all** data including future question registers and
  execute all initial identity steps once. In Play, at each
  incoming message flip the frame of the allocated wires by the
  classical question. This implements logical \(X\) injections.
  Decode each outgoing \(Z\) result immediately and use it in
  the original verifier's private simulation. The layout seen
  by B is fixed apart from bank indices. In Path use the same
  raw measurements and independent uniform bank requests.
  Reserve A's final stage only after all steps on B, with fixed
  waiting slots. A gives \(l,t\) before this stage as before.

Here is the extra assertion needed for (5). Within the proof
on (3), refine the ideal evolution by the **decoded** middle
history. Conditional on \(l\), the outer flags, a raw prefix,
settings and a decoded history of positive weight, the active
frames at gate boundaries remain independent uniform and the
logical state follows the decoded history. This holds after
the initial identities and is preserved by the two gate steps
of Lemma 4. A question only translates some frame bits by values
fixed by that history, while applying the same logical bit flips.
An outgoing bit is different. If \(a\) is its logical result
and \(r'\) the raw bit, then \(r'=a\oplus p_X\), where \(p_X\)
is an independent uniform bit of the retiring wire. For each
fixed \(r'\), the subnormalized reference and remaining logical
state in branch \(a\) is **one half** the ordinary measurement
branch, averaged over the retiring wire's frame. This is the
identity
\[
  \frac14\sum_{p:\,p_X=r'\oplus a}
      \langle r'|P_p\,\rho\,P_p^\dagger|r'\rangle
      =\tfrac12\langle a|\rho|a\rangle
\]
on the other systems, after removing their own frames. No
remaining frame was conditioned by this event. The measured
wire factors out in the known raw state \(|r'\rangle\).
Multiple bits follow by iteration.

For fixed raw prefix and settings, each decoded branch thus has
its ordinary logical weight times the same product of raw Bell,
raw readout and setting probabilities. These factors are independent
of the decoded history. Twirling the remaining active wires leaves
the corresponding conditional reference marginal. Summing over
decoded histories restores the original reference marginal because
the entire adaptive logical process, with outcomes forgotten,
is trace preserving on the active systems. This remains true at
an intermediate bank request by the fresh gate mask argument.
Crucially the verifier has no responses from A's final stage
when computing these questions. This proves (5) on all prefixes.

Lemma 5 now compares the joint classical record and A's residual
state before the final stage. Given the record and private tape,
running the final stage is a channel, so it cannot enlarge this
distance. For §7 the same initial discarding on A commutes with
the **entire** B stage. The fresh-pair construction distributes
separate memories in preparation. Each removed player can execute
the ideal algorithm segment by segment on its own messages, and
A runs its last stage on its residual system. This reproduces
the ideal adaptive middle process up to the same marginal error.
Thus (8) and the amplification apply unchanged. \(\square\)

## 12. Relation to earlier work

* [MIP* = RE, §1 immediately before §1.4](https://arxiv.org/pdf/2001.04383#page=15)
  identifies the loss of prover complexity in the halting route.
  [Two prover perfect zero knowledge for MIP*, introduction](https://arxiv.org/pdf/2404.00926#page=3)
  starts its conversion at the level of BCS games. Neither route
  is used as a subroutine here.
* [Quantum Teleportation is a Universal Computational Primitive](https://arxiv.org/abs/quant-ph/9908010),
  [A classical leash for a quantum system](https://arxiv.org/abs/1209.0448)
  and [Verifier-on-a-Leash](https://theoryofcomputing.org/articles/v020a003/)
  are antecedents for gate teleportation and classical delegation.
  [The Parallel-Repeated Magic Square Game is Rigid](https://arxiv.org/abs/1609.06306)
  and [Test for a large amount of entanglement, using few measurements](https://arxiv.org/abs/1610.00771)
  concern the calibration mechanism. Section 4 gives the
  elementary estimates used here.
* For structural results on two dichotomic observables see
  [Extremal quantum correlations for N parties with two dichotomic observables per site](https://arxiv.org/abs/quant-ph/0512100).
  Section 9 requires a circuit map from the given strategy and
  gives it directly. The programming idea in §10 comes from
  [Asymptotic Teleportation Scheme as a Universal Programmable Quantum Processor](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.101.240501).
  See also [Efficient Algorithms for All Port-Based Teleportation Protocols](https://arxiv.org/abs/2311.12012).
* The proposed reduction combines post-answer extraction and the
  independent-mask prefix identity (5) to retain **two arbitrary
  original players**. The budget is charged only to the others.
  Sections 9 and 10 supply explicit ways to remove the online
  gate bound for particular interfaces. No optimality of the
  polynomials or priority for the constituent primitives is claimed.

