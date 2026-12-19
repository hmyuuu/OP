# Source notes for PC-10476

Write $s=d(d+1)/2$ and let $M$ be the second moment of the uniformly weighted set of distinct rays. The relative operator error here is $s\|M-M_H\|_{\rm op}$, since the moments vanish on the antisymmetric space and $s M_H$ is the identity on the symmetric space.

## Which problem and error measure?

- [McNulty and Weigert, §9.7, p. 68](https://arxiv.org/pdf/2410.23997#page=68) pose the minimal-bases question. Their Eq. (9.8) requires care. If applied literally to all homogeneous polynomials, taking $f(x)=-\|x\|^4$ reverses the numerical order of the proposed endpoints for $\epsilon>0$. The attached problem specifies the operator formulation.
- [Ambainis and Emerson, Definition 2 and Eq. (1), p. 2](https://arxiv.org/pdf/quant-ph/0701126#page=2) give the two multiplicative positive-semidefinite inequalities together with the exact first moment. Taking weights $1/|D|$ and $t=2$ gives the specified formulation.
- [González Avella et al., §3.2, Definition 10 and Theorems 15–16, pp. 10–11](https://arxiv.org/pdf/2404.18847#page=10) use frame-potential excess $\eta=s\,\mathrm{tr}(M^2)-1$ at order two. Note: their [Appendix F, Eq. (84)](https://arxiv.org/pdf/2404.18847#page=21) implies $(d-1)/(2(k+1))$ under Definition 10, differing by a factor of four from Eq. (22); none of our proofs depend on that mean. Their Eq. (22) reports a mean of $2(d-1)/(k+1)$ under the stated simplex-design eigenbasis and independent uniform phase assumptions. Eq. (16) implies relative operator error at most $\sqrt{(s-1)\eta}$ for the corresponding moment. An expectation of $\eta$ does not specify a sharp operator threshold for a particular family.
- [Castellano et al., §§IV–V, Eqs. (14), (19) and (21), pp. 4–6](https://arxiv.org/pdf/2602.13099#page=4) identify absolute worst-case error with operator norm. Theorem 5 directly bounds **squared Hilbert–Schmidt error** using the spectral tail after partial transposition. The paper derives an operator bound by norm comparison. At order two, $M_H^\Gamma=(I+|\Omega\rangle\langle\Omega|)/(d(d+1))$, where $\Omega=\sum_i e_i\otimes e_i$. The generic tail vanishes at $N=d^2$. Specializing to unions of bases permits extra linear dependencies among the transposed frame vectors.

## Construction and proof ingredients

- [Roy and Scott, Corollary 3.2 and Theorem 3.3, pp. 6–8](https://arxiv.org/pdf/quant-ph/0703025#page=6) treat **exact** designs with basis weights. The lower bound of $d+1$ and the equality characterization concern their weighting convention. A union with common rays counted once needs its own justification.
- [Klappenecker and Rötteler, Construction I](https://arxiv.org/pdf/quant-ph/0502031#page=1) give the Wootters–Fields odd-prime-power bases with phases $\mathrm{Tr}(ax^2+bx)$ and the coordinate basis. Their Example 2 gives an explicit complete set in dimension four.
- [Gurvits, Example 2.3 and Theorem 2.4, pp. 7–8](https://arxiv.org/pdf/0711.3496#page=7) give stability and capacity facts for determinantal polynomials and a lower bound for the coefficient of $\prod_i x_i$. [Fact 4.9(2), p. 18](https://arxiv.org/pdf/0711.3496#page=18) gives closure under extracting the linear coefficient in a variable, allowing the zero polynomial. Example 2.3(1) states the corresponding discriminant criterion for a binary quadratic.

- [Brierley, Weigert and Bengtsson, §§3–4](https://arxiv.org/pdf/0907.4097#page=5) classify the dimension-four and dimension-five MUB families used in §§5 and 7 of the proof. The operator-error optimizations in §7 use the representatives in their Eqs. (12), (24), (35) and (36).
- [Cárdenes Wuttig and Tindall, Theorem 3](https://arxiv.org/pdf/2611.06917#page=6) report a computer-assisted classification in dimension six. The optional endpoint enhancement in §5 uses their exclusion of four MUBs. No such exclusion is needed for the dimension-six intervals displayed in the main table.

The papers checked do not supply optimal positive-error thresholds for $m=d$, $d=4$, or $m=(d+1)/2$ in the stated uniform-ray operator problem. This is a limited source check, with no claim of exhaustive priority.
