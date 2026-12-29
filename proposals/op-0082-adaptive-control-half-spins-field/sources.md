# Sources, proofs and checks

Notation: $k=n/2$. The hidden set is $x$, with $|x|=k$. There are $N=\binom nk$ possible sets. $|\psi_x\rangle$ is the state of probe and ancillas when the hidden set is $x$. The Gram matrix is $G_{xy}=\langle\psi_x|\psi_y\rangle$. Perfect identification means $G=I$ at the end.

**Status.** Sections 1 to 4 are new to my knowledge. No one has reviewed them. The case of one faulty spin with a fixed probe is published [1].

## 1. Protocols as a sequence of Gram matrices

**Only the Gram matrix matters.** Two families of states with the same Gram matrix are related by an isometry that does not depend on $x$. With ancillas, a control operation can apply it. So before each exposure step we may choose any family with the current Gram matrix. Measurements during the exposure can be postponed to the end.

**One step.** Let the field act for a time $\theta$ without control. In the $Z$ basis, let the up set $U$ label a basis state of the $n$ spins. The field gives it the phase $e^{\pm i\theta|x\cap U|}$, up to a phase that is the same for all $x$. So one step is

$$G=\sum_U G_U\ \longrightarrow\ G'=\sum_U D_U^\dagger\,G_U\,D_U,\qquad G_U\succeq0,\quad D_U={\rm diag}_x\,e^{i\theta|x\cap U|}.$$

Every split of $G$ into positive parts $G_U$ is allowed. This is the standard semidefinite form of a query algorithm.

**Symmetry.** Average the strategy over all permutations of the spins, and keep a record of the permutation. Then $G_{xy}$ depends only on $r=|x\setminus y|$. A protocol with $m$ equal steps is given by vectors $v\in\mathbb C^N$, each with a step number, an up set $\{1,\dots,h\}$ and a weight $w\ge0$. Each vector stands for the average of $w\,\pi v(\pi v)^\dagger$ over all permutations $\pi$. Define the class sums

$$q_r(v)=\frac1N\sum_{|x\setminus y|=r}\bar v_x v_y .$$

They are real, because the pairs $(x,y)$ and $(y,x)$ are in the same class. The protocol is valid and perfect if and only if, for all $r$:

- in step 1, $\sum w\,q_r(v)=\binom kr^2$ (all $\psi_x$ equal at the start);
- in each later step, $\sum w\,q_r(v)$ equals $\sum w\,q_r(D v)$ of the step before;
- after the last step, $\sum w\,q_r(Dv)=\delta_{r0}$.

`verify_proposal.py` checks these equations with integers. It uses $\tan(\theta/2)$ rational, so $e^{i\theta}$ has rational parts. Positivity is automatic. The total time is $T=m\theta$.

**Longer times are never worse.** Before the extra time, swap the probe into the ancillas and leave the spins in $|0\dots0\rangle$. They get the same phase for all $x$.

## 2. Best fixed probe: $T_{\rm fixed}(n)=\pi(1-1/n)$

Prepare a state, wait a time $T\le\pi$, measure. Let $P_w$ be the probability that the probe has $w$ spins up in the $Z$ basis. After symmetrization, the overlap of two outputs with $|x\setminus y|=r$ is

$$g_r=\sum_wP_w\,\frac{[y^w]\,f_r(y)}{\binom nw},\qquad f_r(y)=(1+y)^{n-2r}\,(1+2\cos T\,y+y^2)^r .$$

Here $[y^w]$ is the coefficient of $y^w$. The two factors come from the $n-2r$ spins on which $x$ and $y$ agree and the $2r$ spins on which they differ. We need $g_r=0$ for $r=1,\dots,k$.

**Unique solution.** All $f_r$ are palindromic, so we may assume $P_w=P_{n-w}$. Write $P_w=\binom nwQ_w$. The condition says that the linear functional $y^w\mapsto Q_w$ vanishes on $f_1,\dots,f_k$. Palindromic polynomials of degree $n$ form a space of dimension $k+1$. The functions $f_0,\dots,f_k$ are a basis of it when $\cos T\neq1$. So the functional is unique up to a factor. Put $\delta=\pi-T$. The polynomials $f_1,\dots,f_k$ all vanish at $y=e^{\pm i\delta}$. Hence

$$Q_w\ \propto\ \cos\bigl((w-k)\,\delta\bigr).$$

The sign is fixed by $\sum_w\binom nw\cos((w-k)\delta)=(2\cos\tfrac\delta2)^n>0$.

**Positivity.** All $Q_w\ge0$ if and only if $k\delta\le\pi/2$, that is $\delta\le\pi/n$. For $\pi/n<\delta<\pi$, let $j$ be the first integer with $j\delta>\pi/2$. Then $j\le k$ and $j\delta<\frac{3\pi}2$, so $\cos(j\delta)<0$. Therefore perfect identification is possible exactly for $\pi(1-1/n)\le T\le\pi$. $\square$

*Remark.* Here all spins are exposed for the full time. One can also ask for a one-shot probe in which each spin may be exposed for a shorter time. A linear program on a grid of exposure times gave the same threshold for $n=4$ and $6$. I do not use this.

## 3. Lower bound on $T(n)$

**One affected spin among $m$.** Let $\psi_x$, $x=1,\dots,m$, evolve under $\frac12Z_x$ plus any control that does not depend on $x$. Let $S=\sum_x\psi_x$ and $\|S\|=m\cos\varphi$. At the start $\varphi=0$. At the end the states are orthonormal, so $\cos\varphi=1/\sqrt m$.

The control does not change $\|S\|$. Write $\psi_x=S/m+\psi_x^\perp$, so $\sum_x\psi_x^\perp=0$ and $\sum_x\|\psi_x^\perp\|^2=m\sin^2\varphi$. The part $S/m$ does not contribute, because $\langle S|Z_x|S\rangle$ is real. So

$$\Bigl|\frac{d\|S\|^2}{dt}\Bigr|\le\Bigl|\sum_x\langle S|Z_x|\psi_x^\perp\rangle\Bigr| .$$

Expand in the $Z$ basis with values $z_x=\pm1$. Since $\sum_x\psi_x^\perp=0$, we may replace $z_x$ by $z_x-\bar z$, where $\bar z$ is the mean. Now $\sum_x(z_x-\bar z)^2=m(1-\bar z^2)$. This is at most $m$ for even $m$ and at most $m(1-1/m^2)$ for odd $m$. The Cauchy–Schwarz inequality gives

$$\frac{d\varphi}{dt}\le\tfrac12\kappa_m,\qquad\kappa_m=1\ (m\text{ even}),\quad\kappa_m=\sqrt{1-1/m^2}\ (m\text{ odd}).$$

So every strategy needs at least the time

$$S(m)=\frac{2\arccos(1/\sqrt m)}{\kappa_m}.$$

For even $m$, the published fixed probe [1] reaches this value. So for one affected spin and even $m$, control does not help. For $m=3$ the bound is $116.11^\circ$ and the published one-shot threshold is $120^\circ$.

**Half of the spins.** Tell the experimenter $k-1$ of the affected spins. One affected spin remains among $n-k+1=\frac n2+1$ candidates. This is a subset of the original hypotheses, so it cannot be harder. Hence

$$T(n)\ \ge\ S\bigl(\tfrac n2+1\bigr)\ \ge\ 2\arccos\frac1{\sqrt{n/2+1}},\qquad \pi-T(n)\le2\arcsin\frac1{\sqrt{n/2+1}} .\qquad\square$$

Multiplied by $\sqrt n$, the right side tends to $2\sqrt2$. For $n=2$ the bound is $90^\circ$ and equals $T_{\rm fixed}(2)$, so $T(2)=\pi/2$.

## 4. Upper bounds from computer search

**Method.** For fixed $m$ and $T$, the conditions of Section 1 are a semidefinite program. I split it into small blocks with the symmetry group of the up set. The largest block for $n=12$ has size 7. I then searched for the smallest feasible $T$.

**Convergence in degrees.** A smaller time with more steps is expected. Every entry is a numerical upper estimate of $T(n)$.

| $n$ | $m=4$ | $m=8$ | $m=16$ | more steps |
|---|---|---|---|---|
| 4 | 119.43 | 118.89 | 118.78 | 118.75 ($m=32$) |
| 6 | 131.30 | 130.51 | 130.41 | 130.38 ($m=32$) |
| 8 | 138.41 | 137.41 | 137.19 | 137.15 ($m=32$) |
| 10 | 143.41 | 142.01 | 141.77 | 141.76 ($m=24$) |
| 12 | 147.37 | 145.96 | 145.14 | — |

As a test, the same program was run for one affected spin among $m'$. It gave $116.12^\circ$, $120.00^\circ$ and $129.50^\circ$ for $m'=3,4,5$. Section 3 gives $116.11^\circ$, $120^\circ$ and $129.49^\circ$. A run for $n=14$ did not finish in the time I allowed.

**Exact certificates.** I rounded the solver output to integer vectors at a slightly larger $T$. The weights then follow from linear equations, which the verifier solves exactly. All weights are positive.

| $n$ | steps | $T$ (deg) | time for one affected spin among $n$ (deg) |
|---|---|---|---|
| 4 | 4 | 119.7013 | 120 |
| 6 | 4 | 131.6997 | 131.8103 |
| 8 | 6 | 138.3003 | 138.5904 |
| 10 | 5 | 143.0496 | 143.1301 |

**What was tried and did not settle the limit.**
- The fixed probe of Section 2 saves only $\pi/n$.
- The bound of Section 3 uses only $\|S\|$ for one spin at a time. The numerical times lie clearly above it.
- I looked for a pattern in the solver output and found none that extends to all $n$.

## 5. Literature audit (29 December 2026)

| Source | Read | What it contributes |
|---|---|---|
| Skotiniotis et al., PRR **6**, 033329 (2024), [doi](https://doi.org/10.1103/PhysRevResearch.6.033329) | arXiv:1808.02729v3: unitary section, conclusions, search of the text | One faulty unitary, one query. Threshold $\cos\phi=-1+1/\lceil n/2\rceil$. Restriction to one query and extension to sequences are stated there |
| Llorens, Sentís, Muñoz-Tapia, Quantum **8**, 1452 (2024), [doi](https://doi.org/10.22331/q-2024-08-28-1452) | arXiv:2312.13020v2: abstract, search of the text | $k$ anomalous states; Johnson scheme |
| Ali, Hillery, PRA **110**, 012619 (2024), [doi](https://doi.org/10.1103/PhysRevA.110.012619) | arXiv:2407.20435: abstract, introduction, conclusion, search of the text | Several detectors fire; minimum-error and unambiguous single-shot detection. The words "adaptive" and "sequential" do not occur |
| Llorens et al., arXiv:2605.04981v1 (preprint) | abstract, introduction, passages on sequential strategies | Unknown unitary fault; numerics for small $n$ show no gain from sequential strategies |
| Hillery, Gupta, Zhan, PRA **107**, 012435 (2023), [doi](https://doi.org/10.1103/PhysRevA.107.012435) | arXiv:2210.17254: abstract, search of the text | At most one detector fires; single-shot |
| Zhan, Gupta, Hillery, ACM Trans. Quantum Comput. **5**(2) (2024), [doi](https://doi.org/10.1145/3655028) | arXiv:2306.17401: search of the text | One detector fires; threshold angle and conjectured best initial state |
| Deng, arXiv:2611.22530v1 (preprint) | abstract, introduction, search of the text | One unknown local channel; code-based probes |
| Farhi, Gutmann, PRA **57**, 2403 (1998), [doi](https://doi.org/10.1103/PhysRevA.57.2403) | arXiv:quant-ph/9612026: abstract | Search with an always-on Hamiltonian; time bound by a related argument |
| Yonge-Mallo, arXiv:1108.2479 (preprint) | abstract, introduction | Adversary bounds hold for Hamiltonian oracles |

I read the arXiv versions, not the typeset journal pages. I checked titles, volumes and article numbers of the journal papers with Crossref. I listed papers that cite the first two sources with OpenAlex (20 and 11 entries) and screened them by title. I opened those that looked close: arXiv:2609.17411 (known states only) and arXiv:2611.22530. A Zenodo note on the Zhan–Gupta–Hillery conjecture concerns one detector. I read only its description.

Some arXiv keyword queries returned no entries at all, so I do not count them as evidence. An unpublished or differently worded result could still exist.

**Topics examined and dropped**
- Most incompatible sets of qubit measurements: covered by PC-12419 and our own issue #10827.
- Shortest global Rydberg CZ gate: listed as solved in the catalog (Problem 101).
- Worst case of the pretty good measurement for equally likely pure states: a short calculation settled it.

## 6. Candidate format

A protocol for one even $n\le14$ is a JSON file:

```json
{"n": 4, "m": 4, "tan_half": "244/913",
 "vectors": [{"step": 0, "h": 2, "re": [1,1,1,1,1,1], "im": [0,0,0,0,0,0]}],
 "weights": ["1/2"]}
```

- `m` is the number of equal steps, and `tan_half` is $\tan(\theta/2)$ for one step.
- `step` runs from 0 to $m-1$. The up set is the first `h` spins.
- `re` and `im` are integers, one for each set $x$. The sets are in lexicographic order, as in `itertools.combinations(range(n), n//2)`.
- `weights` is optional. Without it, the program solves for the weights. This works only if they are unique.

The example shows the format only. It is not a valid protocol. Run `python3 -I -B verify_proposal.py --candidate FILE`. Exit code 0 means accepted.
