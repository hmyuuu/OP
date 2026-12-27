# PC-90930 · A two-mode bath outside the stated exponential class

The [listed problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90930) admits two damped Lindblad modes whose bath correlation has a double pole. The proposed exact characterization by finite sums of ordinary exponentials would discard this realization. For the example below it also attains the minimum mode count at a positive error tolerance.

The draft in [challenge.md](challenge.md) asks for a correction to the class description. The matrix definition can stay in place. The proof does not separate the optimal counts of two approximation classes at positive tolerance or settle the remaining polynomial bound. A pair of nearby simple poles can approximate a double pole.

## Reproduce offline

From this directory, use Python 3 with its standard library.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_challenge.py
```

[verification_output.txt](verification_output.txt) contains the expected output. The script checks the matrix identities, the spectral numerator, the determinant enclosure and the error bound. The proof below explains why those checks suffice. [sources.md](sources.md) lists the primary PDFs and duplicate checks. [log.md](log.md) records the work.

## An admissible realization

Use vacuum initial conditions and the card’s two-sided spectrum. With $g=(1,0)^T$, set

```math
h=\begin{pmatrix}2&1/2\\1/2&2\end{pmatrix},\quad
\Gamma=\mathrm{diag}(1,\sqrt{3}),\quad
K=\tfrac12\Gamma^\dagger\Gamma+ih=(1+2i)I+
\underbrace{\tfrac12\begin{pmatrix}-1&i\\ i&1\end{pmatrix}}_{B}.
```

The eigenvalues of $h$ are $3/2$ and $5/2$. The damping matrix is strictly positive. Since $B^2=0$, the positive-lag correlation is

```math
\alpha(t)=g^\dagger e^{-Kt}g=(1+t/2)e^{-zt},\qquad z=1+2i.
```

For $x=\omega-2$, Hermitian extension to negative lags gives

```math
J(\omega)=2\mathrm{Re}\left(\frac1{1-ix}+\frac{1/2}{(1-ix)^2}\right)
=\frac{3+x^2}{(1+x^2)^2}.
```

This spectrum is positive and integrable. The time correlation is continuous and absolutely integrable. The coefficient $1/2$ of $(s+z)^{-2}$ in its one-sided Laplace transform precludes any exact finite sum of ordinary exponentials. Repeated rates only add their residues. Even on a finite interval of positive length, equality of the analytic positive-lag formulas would imply equality on the entire positive half-line.

The same correlation in the target Gaussian bath and in the vacuum dilation of the two modes gives the same reduced dynamics at every time for any prescribed system drive. In the control interaction picture, Gaussian contraction expresses all ordered bath moments through this correlation and its reverse. The coupling $S$ is unchanged. This proves the two-mode upper bound for the full control class.

## A finite-error lower bound

Set $S=Z/2$, $T=6$ and $\varepsilon=10^{-8}$. The comparison uses the full diamond norm and tolerance $2\varepsilon$. The choice $S^2=I/4$ makes a shift proportional to $S^2$ unobservable.

**One permitted experiment suffices for the lower bound.** Turn off the drive and start the qubit in $|+\rangle$. Let $m(t)$ be the complex coherence divided by its initial value. The two conditional oscillator displacements differ by the field integral times the eigenvalue gap of $S$, which is one. The magnitude of their vacuum overlap is the exponential of minus half the squared displacement difference. Hence

```math
F(t)=-\log |m(t)|
=\tfrac12\int_0^t\int_0^t \mathrm{Re}\,\alpha(u-v)\,du\,dv
=\int_0^t(t-u)\mathrm{Re}\,\alpha(u)\,du .
```

This identity also follows from the Gaussian formula in the [materials for #9027](https://github.com/fykuang02/open-problem/blob/cfe82d7e72035e653ec7e8dd84896043d942925e/problems/PC-90930/README.md) with constant sign and unit gap.

**Zero or one mode forces a singular matrix.** Put $d_j=F(j+2)-2F(j+1)+F(j)$ and $`M_{ik}=d_{i+k}`$ for $i,k=0,1,2$. Since $`F''(t)=\mathrm{Re}\,\alpha(t)`$,

```math
d_j=\int_0^1\int_0^1\mathrm{Re}\,\alpha(j+u+v)\,du\,dv.
```

A single mode has $\alpha(t)=a e^{-\lambda t}$ for $t\ge0$. Thus $d_j=\mathrm{Re}(b e^{-j\lambda})$ for a fixed complex $b$. The matrix is a sum of at most two rank-one matrices, including for zero frequency or zero damping. With zero modes it vanishes.

**The target is separated from singularity.** The script integrates the Taylor polynomial of $e^{-zu}$ through degree 96 against $(t-u)(1+u/2)$ in rational arithmetic. The $k$-th term after taking the real part is

```math
\mathrm{Re}((-z)^k)\frac{t^{k+2}}{(k+2)!}
\left(1+\frac{t(k+1)}{2(k+3)}\right).
```

On $0\le u\le t\le6$, $|e^{-zu}|\le1$ and $`|z|<3`$. The integral remainder gives error at most $`72\cdot18^{97}/97!<10^{-25}`$ per sample. Each second difference has at most four times this error. For two $3\times3$ matrices with entries bounded in modulus by one, the determinant difference is at most 18 times the largest entry difference. Expand six signed products and telescope their three factors. The resulting certified bounds are

```math
\max_{0\le j\le6} F(j)<2,\quad
\max_{0\le j\le4}|d_j|<1/5,\quad
-0.00006350510<\det M<-0.00006350509 .
```

**Allowed channel error cannot close this gap.** On this input, the trace norm of the output difference is $|m-\widetilde m|$, so the difference of magnitudes is at most $2\varepsilon$. At the seven sample times, $`|m|>e^{-2}>1/9`$ and both magnitudes exceed $1/10$. The log changes by at most $10(2\varepsilon)$ and each entry by at most $40(2\varepsilon)$. All entries remain below one in modulus. The determinant can therefore change by at most $18\cdot40\cdot2\varepsilon=0.0000144$. It cannot reach zero. The definition on the card thus gives $N_{\mathrm{PM}}(2\varepsilon)=2$ for this bath.

## Draft status

Nothing was posted. The contributor’s publication and credit consent boxes remain unchecked for personal review. The redacted work log is a session summary, with no raw client transcript or separate trace export.
