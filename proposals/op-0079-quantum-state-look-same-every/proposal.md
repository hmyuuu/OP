# [New problem] Can a quantum state look the same in every mutually unbiased basis when the dimension is a prime 1 mod 4?

### Field

Quantum measurement and tomography — outcome statistics of a complete set of mutually unbiased bases.

### Statement

Let $p$ be an odd prime and $\omega=e^{2\pi i/p}$. Take the standard complete set of $p+1$ mutually unbiased bases of $\mathbb C^p$. It consists of the computational basis $\{|j\rangle\}$ and, for $m=0,\dots,p-1$, the basis

```math
|b_{m,j}\rangle=\frac1{\sqrt p}\sum_{x=0}^{p-1}\omega^{mx^2+jx}\,|x\rangle ,\qquad j=0,\dots,p-1 .
```

Measure a pure state $\psi$ in one of these bases. The result is a list of $p$ probabilities. The state is **MUB-balanced** if all $p+1$ bases give the same list, up to the order of its entries.

**Is there a prime $p\equiv1\pmod 4$ for which a MUB-balanced state exists?**

- **Yes** means one explicit state for one such prime ($p=5,13,17,29,\dots$).
- **No** means a proof that none exists for any such prime.

Deciding a single prime, for example $p=5$ or $p=13$, is a partial result.

### Best known result

| Dimension $d$ | MUB-balanced state | Source |
|---|---|---|
| $2^n$ | exists | Wootters and Sussman, as reported in [1,2] |
| prime power, $d\equiv3$ mod 4 | exists | explicit formula [1]; second construction [2] |
| $9\equiv1$ mod 4 | **exists** | new here, exact check supplied |
| prime, $d\equiv1$ mod 4 | **open** | this problem |

**The question in the literature.** Amburg, Sharma, Sussman and Wootters [1] say that their argument "does not work at all for d = 1 (mod 4), and it appears to be an open question whether a MUB-balanced state exists in any of those cases." Appleby, Bengtsson and Dang [2] also say that this case "remains open". They conjecture that the known states are the only ones in odd prime power dimensions. Andersson et al. [3] write that such states "presumably do not exist" in dimension 5. They give no proof.

**A state in dimension 9 (new, not yet peer reviewed).** Label the basis by $\mathbb F_9=\{a+bi\}$ with $i^2=-1$, and let $\omega=e^{2\pi i/3}$. The state

```math
\psi=\tfrac1{\sqrt5}\bigl(|0\rangle-\omega(|1\rangle+|{-1}\rangle)-\omega^2(|i\rangle+|{-i}\rangle)\bigr)
```

gives the list $(0,0,0,0,\tfrac15,\tfrac15,\tfrac15,\tfrac15,\tfrac15)$ in all ten bases of the standard set. So $d\equiv1$ mod 4 is not an obstruction by itself, and the conjecture in [2] fails for $d=9$. This is why the question is now about primes.

**The method behind all these examples cannot work for the primes in question (new).** In each case above, Clifford symmetries of the state carry any basis to any other. For primes $p\equiv1$ mod 4 I prove that this is impossible. *If a state is MUB-balanced, the Clifford unitaries and antiunitaries that fix it do not act transitively on the $p+1$ bases.* The proof is in `sources.md`, Section 2. A balanced state may still exist without such symmetry.

**Numerical evidence (not a proof).** I minimized the mismatch between the $p+1$ sorted lists from random starts.

| Search | $p\equiv3$ mod 4 (states known) | $p\equiv1$ mod 4 |
|---|---|---|
| all states | $p=7$: found | $p=5$: 0 of 103,600 starts |
| even or odd states | $p=7$, $11$: found | $p=5$, $13$, $17$: 0 of 105,300 starts |
| states with a cyclic Clifford symmetry | $p=7$, $11$, $19$: found | $p=5$, $13$, $17$, $29$, $37$: none found |

The evidence is good for $p=5$. For $p\ge13$ it covers only states with some symmetry. A search over all states also misses the known states at $p=11$, so its failure at $p=13$ means little.

### Why it matters

A complete set of mutually unbiased bases is a standard measurement scheme for state tomography. A MUB-balanced state is a pure state with no preferred basis in this scheme. It is also a minimum uncertainty state: the total Rényi-2 entropy over the $p+1$ measurements is as small as possible [1,2].

The conditions strongly outnumber the free parameters, so any example needs a structural reason. Known examples have one, and it is excluded here. A "yes" would reveal a new mechanism. A "no" would be a rare case where the residue of the dimension mod 4 decides whether a kind of quantum state exists.

### How an answer can be checked

**Yes.** Submit $p$ and the state in one JSON file, with entries in a number field $\mathbb Q[x]/(f)$. Then run

`python3 -I -B verify_proposal.py --candidate FILE`

The program computes all $p(p+1)$ probabilities exactly and compares the lists. The format is in `sources.md`, Section 4. It loses no generality: if a balanced state exists for some $p$, then one with algebraic entries exists for that $p$. A numerical state with a small residual is not a proof.

**No.** Submit a proof for all primes $p\equiv1$ mod 4. This needs expert review or a Lean proof.

**Partial results.** For a fixed $p$ the question is a finite system of polynomial equations, so nonexistence can be certified by computer algebra or interval arithmetic. The case $p=5$ has 8 real parameters.

The default run uses only the Python standard library and takes a few seconds. It checks the known states for $p=3,7,11,19$, the new state in dimension 9, the arithmetic in the symmetry theorem, and ten wrong inputs that must be rejected. It does not decide the question.

### Sources

1. I. Amburg, R. Sharma, D. M. Sussman and W. K. Wootters, [States that "look the same" with respect to every basis in a mutually unbiased set](https://doi.org/10.1063/1.4904317), *Journal of Mathematical Physics* **55**, 122206 (2014). Read as [arXiv:1407.4074v3](https://arxiv.org/abs/1407.4074). States the open question in Section I and again in Section VI.
2. D. M. Appleby, I. Bengtsson and H. B. Dang, [Galois unitaries, mutually unbiased bases, and MUB-balanced states](https://doi.org/10.26421/QIC15.15-16-1), *Quantum Information and Computation* **15**, 1261–1294 (2015). Read as [arXiv:1409.7987v2](https://arxiv.org/abs/1409.7987), Sections 1, 11 and 12.
3. D. Andersson, I. Bengtsson, K. Blanchfield and H. B. Dang, [States that are far from being stabilizer states](https://doi.org/10.1088/1751-8113/48/34/345301), *Journal of Physics A* **48**, 345301 (2015). Read as [arXiv:1412.8181](https://arxiv.org/abs/1412.8181).
4. D. McNulty and S. Weigert, [Mutually unbiased bases in composite dimensions – a review](https://doi.org/10.22331/q-2026-04-01-2051), *Quantum* **10**, 2051 (2026). Read as [arXiv:2410.23997](https://arxiv.org/abs/2410.23997). It describes MUB-balanced states and reports no result for $d\equiv1$ mod 4.

I found no later answer (searched 29 December 2026). The dimension 9 state and the symmetry theorem are new to my knowledge and have not been reviewed.

### Materials

- `sources.md`: proofs, search details, file format and literature audit
- `duplicate_check.md`: catalog and issue search
- `verify_proposal.py` and `verification_output.txt`: checking program and its output

### Tools used

Claude Code (`claude-opus-5-6`), web and arXiv searches, Crossref, Semantic Scholar, GitHub API, Poppler, NumPy for the numerical search, Python 3 standard library for the verifier.

### AI trajectory

To be linked by the proposer before posting.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
