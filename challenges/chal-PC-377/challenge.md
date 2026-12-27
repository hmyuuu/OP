# [Challenge] PC-377: Changing the signal mode reverses the exceptional-point comparison

### Problem

PC-377

### Challenge type

Statement is ambiguous or differs from its source

### Description

The [Problem and Still open sections](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/69979ef6a32c14bd1c37b8045323a0e7808275f4/commons/p/PC-000377/index.html#L59-L64) ask whether a given exceptional point (EP) beats **every** noncoalescent competitor at matched energy, readout and dissipation or stability. They mention operator embedding but leave open whether competitors must preserve the mode on which the signal acts. A frequency shift of a fixed mode and the same shift of any normalized mode are two physically different comparisons. This changes the answer even when the signal operators are rank-one projectors with identical spectra, the ports and loss operators are identical, and the observation time is fixed.

Please specify the allowed signal couplings in the physical mode basis. For example, require the same $V=\partial_\theta H$ in all devices, or give the allowed set of $V$ as part of each comparison and quantify over it. The fixed two-ring checker can stay unchanged.

### Evidence and references

[Lau and Clerk, Eq. (2)](https://arxiv.org/pdf/1805.11760v1#page=3) (published 17 October 2018) distinguish the parameter from its coupling matrix. [Wiersig and Rotter, Eqs. (25)–(26) and §4.1](https://arxiv.org/pdf/2603.10614v2#page=5) (published online 16 June 2026) show how the location of a perturbation affects QFI. [Accepted solution #110](https://github.com/OpenRSI-Foundation/physics-commons/issues/110) (submitted 3 December 2026) already [explains the unbounded effect of a free signal scale](https://github.com/JD-AI-Research-Labs/physics-commons-pc377/blob/ee21185c9e9fd6b318ff4915a270033a76116ced/comparison.md#L34-L38). Here the scale is fixed. The two rules below differ only in whether a competitor may change the signal mode.

Use [#110's passive cascade](https://github.com/JD-AI-Research-Labs/physics-commons-pc377/blob/ee21185c9e9fd6b318ff4915a270033a76116ced/pulse.md#L3-L34) with both rates one and replace its perturbation by $\theta V$. Start the modes in vacuum, drive port 1 with a coherent pulse $u$, and collect only port 2 over $0\le t\le 1/2$. Fix $\int |u|^2dt=1/2$ at a common carrier. With the rows of $C$ giving the vacuum couplings, take

```math
C=\begin{pmatrix}1&0\\0&1\\1&1\end{pmatrix},\quad
H_\theta=\begin{pmatrix}d_1&i/2\\-i/2&d_2\end{pmatrix}+\theta V,\quad
A=-iH_0-C^\dagger C/2=\begin{pmatrix}-1-id_1&0\\-1&-1-id_2\end{pmatrix}.
```

At the operating point $\theta=0$ both poles have amplitude decay rate one at all real detunings. Fix the candidate $d=(0,0)$, $V=P$. Compare against $`d_1\ne d_2`$. Use

```math
P=\frac1{10}\begin{pmatrix}1&-3\\-3&9\end{pmatrix},\qquad
Q=\frac12\begin{pmatrix}1&-1\\-1&1\end{pmatrix}.
```

Both have eigenvalues $0,1$. They shift different normalized superpositions of the two modes. This changes the physical coupling because the first two rows of $C$ fix the mode basis. Both unfold the defective drift since the derivative of its discriminant at zero is $4iV_{12}\ne0$.

Write $a=V_{11}$, $b=-V_{12}$, $`f_j(t)=e^{-(1+id_j)t}`$, $`g=f_1\ast f_2`$ with causal convolution. Differentiating the port transfer $`-[(sI-A+i\theta V)^{-1}]_{21}`$ at zero gives, up to phase, the impulse response

```math
K_{V,d}=b(g+g\ast g)+a(f_1\ast g)+(1-a)(f_2\ast g).
```

The observed field is coherent, so $`F=4\|K_{V,d}\ast u\|_2^2`$. At zero detuning $K_{V,0}=e^{-t}[bt+t^2/2+bt^3/6]$.

**Same signal mode.** For every $`d_1\ne d_2`$, the phase varies inside the integral for $g$, giving $`|g(t)|<te^{-t}`$ for $`t>0`$. Thus $`|K_{P,d}|<K_{P,0}`$. The EP wins for the common flat pulse $u=1$. It also beats each separately optimized competitor. The kernel on the finite time square is square-integrable, so the convolution is compact and has a maximizing pulse. Using its absolute value at the EP gives strictly larger output derivative magnitude wherever the pulse has accumulated nonzero input, hence strictly higher QFI.

**Same signal spectrum, mode allowed to change.** Take $d=(1,-1)$ and $V=Q$. Each convolution integrand has phase of magnitude at most $t$ because its nonnegative time arguments sum to $t$. Hence $`\mathrm{Re}\,K_{Q,d}\ge(7/8)K_{Q,0}`$ since $\cos t\ge1-t^2/2$. On $`0<t\le1/2`$,

```math
\frac78 K_{Q,0}-\frac76 K_{P,0}
=te^{-t}\frac7{480}(6-10t+t^2)>0.
```

This competitor beats the same EP by a QFI factor greater than $49/36$, using either the flat pulse or a nonnegative EP-maximizing pulse. The latter exists by positivity of the EP kernel. The comparison is strict against individual devices and needs no gap above a supremum.

### Exploit submission

Not applicable. This concerns the statement.

### Affected submission

None. The calibrated comparison in #110 remains valid in its stated class.

### AI trajectory

Codex assisted with the audit, derivation and verification. The redacted work log is in `log.md` alongside `verify_challenge.py` and `verification_output.txt`. A full session export is unavailable.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent. No number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
