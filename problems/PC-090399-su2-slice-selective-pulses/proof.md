# Eight certified improvements for PC-90399

**Result.** For each of the eight points in Jiachen Tu's [PC-90399 proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1443) at [version 1.1](https://github.com/JiachenTu/physics-commons-su2-slice-selective/tree/42238be85a8a09bf992f4ee2364ffdc8175ff077), the table gives a pulse of the same target with **at least 0.5 less duration and at least 0.1 less energy simultaneously**. Each pulse has 512 uniform slices. The integer certificate below proves, for every pulse,

```math
\begin{aligned}
\max_k |\Omega_k| &\le 0.999982, &
\max_k |\Omega_{k+1}-\Omega_k|/(T/512)&\le 9.9998,\\
\inf_{\rm pass} F_{\rm gate} &\ge 0.997016, &
\inf_{\rm stop^- \,\cup\, stop^+} F_z &\ge 0.995015 .
\end{aligned}
```

Both end slices are zero. Each box includes its boundary. All have $0.85\le\lambda\le1.15$, with $|\Delta|\le0.55$ in the passband and $1.30\le|\Delta|\le3.20$ in the stopbands.

**Scope.** This solves the stated improvement problem, which asks for one certified improvement on either target. These are feasible upper bounds. For each target the four new points are mutually nondominated within the list. Global Pareto optimality, minimum duration and minimum energy remain undetermined.

## Waveforms and comparison

The reference energies use the six decimal places in the [pinned frontier summary](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/frontier/frontier_summary.json). New energy bounds round **up** and savings round **down**. The last two columns refer to the displayed pairing. Each JSON link gives the full input to the checker.

| Pulse | Reference $T$ | Reference $E$ | New $T$ | New $E$ at most | $T$ saved | $E$ saved at least |
|---|---:|---:|---:|---:|---:|---:|
| [rx90, 29.5](rx90_T29.5.json) | 30 | 17.316782 | 29.5 | 16.481084513 | 0.5 | 0.835697 |
| [rx90, 30](rx90_T30.json) | 31 | 15.887860 | 30 | 14.937775384 | 1 | 0.950084 |
| [rx90, 37.5](rx90_T37.5.json) | 38 | 15.178511 | 37.5 | 14.318603463 | 0.5 | 0.859907 |
| [rx90, 43.5](rx90_T43.5.json) | 44 | 13.282678 | 43.5 | 12.348738473 | 0.5 | 0.933939 |
| [rx180, 33.5](rx180_T33.5.json) | 34 | 16.135333 | 33.5 | 15.743014285 | 0.5 | 0.392318 |
| [rx180, 35.5](rx180_T35.5.json) | 36 | 15.755871 | 35.5 | 14.491393098 | 0.5 | 1.264477 |
| [rx180, 37.5](rx180_T37.5.json) | 40 | 15.638937 | 37.5 | 12.421083938 | 2.5 | 3.217853 |
| [rx180, 39.5](rx180_T39.5.json) | 42 | 12.619626 | 39.5 | 12.080521966 | 2.5 | 0.539104 |

### Construction and data credit

The starting points were Jiachen Tu's [published waveform data](https://github.com/JiachenTu/physics-commons-su2-slice-selective/tree/42238be85a8a09bf992f4ee2364ffdc8175ff077/frontier), [licensed](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/DATA_LICENSE.md) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). In table order the starting durations were 31, 31, 44, 44 for `rx90` and 34, 42, 42, 42 for `rx180`. The new files are adaptations. I changed duration and slice count, reoptimized the complex samples, and quantized both components.

I kept time symmetry, interpolated samples at new slice centers, and varied the duration and resolution in stages. At fixed duration I minimized energy by sequential quadratic programming. I differentiated the symmetric propagator recurrence below in reverse order with respect to both control components. After each finite constrained solve I searched both parameter coordinates for local fidelity minima, added new constraint points and repeated. The last stage used 512 slices, a nominal peak cap of 0.99998, an adjacent jump cap of $10T/512-0.00002$ and fidelity targets 0.000018 above the specified thresholds. These were search settings. Finite iterations and quantization can miss them. Only checks on the final data enter the result.

### Exact representation

The table `WAVES` in [the standalone verifier](verify_all.py) gives all eight witnesses independently of the JSON files. Each key is (rotation in degrees, $s=2T$). Read each block as 256 consecutive integer pairs $`w_k=(X_k,Y_k)`$. Set $A=2^{24}$ and

```math
\Omega_k=\Omega_{511-k}=(X_k+iY_k)/A,\qquad 0\le k<256.
```

The JSON decimals encode those dyadics exactly. All fit exactly in binary64. The first pair vanishes. The central jump vanishes and all other jumps occur in equal-magnitude pairs. Hence the verifier needs only first-half sums, maxima and differences. It compares squared magnitudes with squared limits and computes

```math
E=\frac{s}{512A^2}\sum_{k=0}^{255}(X_k^2+Y_k^2).
```

The output supplies the exact fractions. The comparisons use the fractions before rounding. The [official specification](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/spec.json) accepts either an energy saving of 0.1 at no greater duration or a duration saving of 0.5 at no greater energy. The table verifies both inequalities for each assigned pair.

## Independent continuum proof

The argument uses exact integer operations on the data, including for the transcendental error estimates. No assumption on the optimizer, floating-point roundoff or location of an extremum is needed.

### 1. Symmetric propagation

Let $`\sigma=(\sigma_x,\sigma_y,\sigma_z)`$ be the Pauli matrices. The propagator starts at the identity and satisfies

```math
\dot U=-\frac{i}{2}(\lambda\Omega_x,\lambda\Omega_y,\Delta)\cdot\sigma\, U .
```

Write $`U(q)=q_0 I-i\sum_{j=1}^3 q_j\sigma_j`$. The Pauli product rule gives quaternion multiplication, with real unit quaternions representing the propagators. For a rotation about $x$ through angle $\theta=\pi/2$ or $\pi$, the target quaternion is $(\cos(\theta/2),\sin(\theta/2),0,0)$. The half absolute trace overlap and the modulus of the upper left matrix entry are therefore

```math
F_{\rm gate}=|q_0\cos(\theta/2)+q_1\sin(\theta/2)|,\qquad
F_z=\sqrt{q_0^2+q_3^2}.
```

For one slice put

```math
r=\frac{s}{4N}(\lambda\Omega_x,\lambda\Omega_y,\Delta),\quad
p=(\cos |r|,\, r\,\mathrm{sinc}(|r|)),\quad N=512,
```

where $\mathrm{sinc}(x)=\sin(x)/x$ with value 1 at zero. This follows by exponentiating the constant Hamiltonian, since the square of $r\cdot\sigma$ is $|r|^2 I$. Starting at $q=(1,0,0,0)$ and taking first-half indices from 255 down to 0, enclose the current product by the two equal slices. With $J=\mathrm{diag}(1,-1,-1,-1)$ the update is

```math
q\longmapsto p q p=2p(p^\top Jq)-Jq=(2pp^\top-I)Jq.
```

Indeed $pq+\overline{pq}=2(p^\top Jq)$ and $\overline{pq}\thinspace p=\bar q$ for unit $p$. This update is orthogonal. Changing the sign of $\Delta$ reverses only coordinate 3 of $p$. The same reflection commutes with $J$ and preserves inner products, so induction gives exactly the same reflection of $q$. Thus both fidelities are even in detuning. It suffices to certify the four intervals

```math
[0,33]/60,\quad [78,116]/60,\quad [116,154]/60,\quad [154,192]/60
```

each times $[51,69]/60$ in $\lambda$. The first is the positive half of the passband and the last three cover the positive stopband.

### 2. Nodal propagation error

Use Euclidean norms and let $Q=2^{60}$. The field norm is at most $`\sqrt{1.15^2+3.20^2}<7/2`$. Since $7s\le2N$, we have $|r|\le1/4$. At each rational node, `node` forms the integer numerators of $r$ over a common denominator exactly, then rounds $u=|r|^2$ down to a multiple of $1/Q$.

Use Taylor polynomials through $u^6$ for cosine and sinc. The sum of the scalar and vector truncation errors is at most

```math
4^{-14}/14!+4^{-15}/15!<1/Q
```

by the alternating series bound, including the factor $|r|$ on sinc. To evaluate each polynomial, start at 1 and for $i=6,\ldots,1$ apply $v\mapsto1-uv/d_i$ with $d_i=(2i-1)2i$ for cosine and $d_i=2i(2i+1)$ for sinc. The product divided by $d_i$ is rounded down on the same lattice. Exact and computed intermediates lie in $[0,1]$. If the previous discrepancy was at most $e$, the next is at most

```math
1/Q+1/(2Q)+e/32.
```

Here the second term comes from rounding $u$, and $u/d_i\le1/32$. Induction bounds both evaluation errors by $2/Q$. Multiplying the computed sinc by the exact vector $r$ and flooring each coordinate adds at most $\sqrt{3}/Q$ in norm. The computed slice $\tilde p$ therefore has error less than $`(1+2+2/4+\sqrt{3})/Q<6/Q`$.

The matrix in the update changes by at most $`2(2+6/Q)6/Q<30/Q`$ in operator norm, by expanding the difference of the two outer products. The code floors each output coordinate once, adding at most $2/Q$ in norm. If the current computed quaternion has norm at most 2, its error increases by at most $62/Q$ because the exact update is orthogonal. This closes inductively from the identity, since $`256\cdot62/Q<10^{-13}`$. The bound holds for the entire quaternion at every interpolation node.

### 3. From nodes to a uniform polynomial approximation

For either parameter $x=\Delta$ or $x=\lambda$, with the other fixed, the true quaternion satisfies

```math
\left\Vert\partial_x^n q\right\Vert_2\le (T/2)^n\le (87/4)^n .
```

To see this, perturb $x$ by $h$. Factor the propagator as the unperturbed solution times an interaction-picture solution. The latter starts at the identity and satisfies $\dot V=hB(t)V$, where $B$ is the derivative of the original generator conjugated by a unitary. Its operator norm is at most $1/2$ by the amplitude bound. Iterating the integral equation gives the coefficient of $h^n$ as the integral of an ordered product of $n$ factors over a simplex of volume $T^n/n!$. The resulting series converges absolutely by this bound. Multiply by $n!$ to bound the derivative. For real quaternion coordinates $`U(v)^\dagger U(v)=\Vert v\Vert_2^2 I`$, so the operator norm equals the Euclidean quaternion norm, also for derivatives.

Map each coordinate interval affinely from $t\in[0,1]$. Use the 22 detuning and 16 scale nodes in `D_NODES` and `L_NODES` divided by $M=1024$. The following finite checks explain the choice of nodes without relying on any approximate node formula. Write $x_i$ for the listed integers in one direction, $n$ for their count and $w$ for the physical interval length. For each integer $`0\le j<M`$ define

```math
v_i=\max(|j-x_i|,|j+1-x_i|),\quad
W=\prod_i v_i,\quad
d_i=\prod_{k\ne i}(x_i-x_k).
```

Whenever $Mt\in[j,j+1]$ we have $`|Mt-x_i|\le v_i`$. The sum of absolute Lagrange basis functions there is bounded by $`\sum_i W/(v_i|d_i|)`$. The routine `basis` checks this is at most 4 everywhere in each direction. The ordinary interpolation error for the true quaternion is bounded by

```math
\frac{\max_j W}{n!}\left(\frac{87w}{4M}\right)^n.
```

Indeed project onto any unit vector, subtract the scalar interpolant and a multiple of the monic nodal polynomial to force an extra zero at the evaluation point, and apply Rolle's theorem $n$ times. The error vanishes at the nodes themselves. Taking the supremum over projections gives the vector bound. The verifier checks the displayed expression is at most $3\cdot10^{-9}$ for $w\le38/60$ in detuning and $10^{-9}$ for $w=18/60$ in scale.

Let $`I_D,I_L`$ denote the two interpolation operators and $P$ the tensor polynomial made from the **computed** quaternions. The exact-data interpolation error splits as $`(1-I_D)q+I_D(1-I_L)q`$. The two operator norms in the uniform norm are at most 4 each. Including the nodal errors gives the uniform bound

```math
\Vert q-P\Vert_\infty
\le 3\cdot10^{-9}+4\cdot10^{-9}+16\cdot10^{-13}<10^{-8},
```

where the norm takes the supremum of Euclidean lengths. This works on each entire closed rectangle.

### 4. Convex bounds on the polynomial

For degree $m=n-1$, the Bernstein weights $\binom{m}{k}t^k(1-t)^{m-k}$ are nonnegative and sum to one. Products of these weights have the same properties. Thus $P$ lies in the convex hull of its tensor coefficients. To compute the change of basis, expand each Lagrange polynomial as

```math
\frac{1}{d_i}\prod_{k\ne i}\big((M-x_k)t-x_k(1-t)\big).
```

Dividing the coefficient of $t^a(1-t)^{m-a}$ by $\binom{m}{a}$ gives its Bernstein coefficient. `basis` stores the matrix with a common positive denominator. `certify` applies the two matrices to the nodal table, retaining all denominators including $Q$.

For any patch where the desired coefficient bounds do not yet hold, bisect one axis, alternating axes starting with detuning. In one dimension take adjacent averages repeatedly. The first entries at levels $0,\ldots,m$ give the left coefficients and the last entries in reverse level order give the right coefficients. For example the left coefficient at level $k$ is $`2^{-k}\sum_{i=0}^k\binom{k}{i}b_i`$ for original coefficients $b_i$. Expanding the Bernstein sum with this replacement gives the original polynomial at $t/2$ by the binomial theorem. Reversing the parameter gives the right half. `split` uses sums and shifts with common denominator increased by a factor $2^m$. All children cover their parent including the shared edge.

For each final patch `prove_patch` establishes one of the following convex conditions on every coefficient vector $b$.

* For `rx90` in the passband, $`(b_0+b_1)/\sqrt{2}\ge0.9970161`$. The test checks positivity before squaring.
* For `rx180` in the passband, $b_1\ge0.9970161$.
* In a stopband, $`b_1^2+b_2^2\le1-0.9950151^2`$.

The same conditions therefore hold for $P$ throughout each patch. The first two are unit linear projections onto the corresponding target quaternion. Even after subtracting $10^{-8}$ they imply the claimed absolute gate fidelity. In the stopbands the projected vector $`(P_1,P_2)`$ has norm at most one. Moving by less than $10^{-8}$ increases its squared norm by less than $3\cdot10^{-8}$. Exact unitarity gives

```math
F_z^2=q_0^2+q_3^2=1-q_1^2-q_2^2
\ge 0.9950151^2-3\cdot10^{-8}>0.995015^2.
```

The [verbatim output](verification_output.txt) lists the four leaf counts per waveform in the interval order of Section 1. Across all eight runs there are 1,098 certified leaves, with maximum depth 15. An unresolved patch would cause rejection. This finishes the proof.

## Reproduction and official criterion

Run the independent verifier with Python 3.9 or newer, standard library only. The first command verifies the embedded data, checks any adjacent named JSON copies byte for byte and prints the recorded output. The second also exports all eight files to a new directory.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -IS -W error verify_all.py
python3 -IS -W error verify_all.py --emit pulses
```

The verifier refuses optimized Python. One negative control changes both end slices by one quantization unit. The other negates both RF components of the first `rx90` pulse, preserving peak, slew and energy. The nodal calculation at $(0,1)$ then has absolute target projection below $1/2$, so the true gate fidelity there is below 0.51 even allowing the proved error. The continuum test must also reject that mutation.

For the required external check, take Jiachen Tu's [unaltered checker](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/checker.py), [specification](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/spec.json) and [frontier](https://github.com/JiachenTu/physics-commons-su2-slice-selective/tree/42238be85a8a09bf992f4ee2364ffdc8175ff077/frontier) from commit `42238be85a8a09bf992f4ee2364ffdc8175ff077`. The spec SHA-256 is `472a5bc1dbdc98d1386d832924014405bfd09b2b40809dee2649280efd4a1015`. With `repo` pointing to that checkout, run from the directory containing the exported `pulses` folder.

```sh
for file in pulses/rx*.json
do
    python3 "$repo/checker.py" --spec "$repo/spec.json" --pulse "$file" \
        --frontier "$repo/frontier/frontier_summary.json" || exit 1
done
```

I ran the checker with Python 3.13 and NumPy 2.5.5. Its self-test passed, and its separate replay of the eight reference files ended with `ALL CERTIFIED`. All eight candidate commands exited 0 with `hardware_ok`, `passband_certified`, `stopband_certified`, `continuum_certified` and `improves_frontier` true. The checker reported the following, including some additional comparisons beyond the assigned pairs.

| Target | New $T$ | Checker $E$ | Cells evaluated | Improved reference durations |
|---|---:|---:|---:|---|
| rx90 | 29.5 | 16.481085 | 276520 | 30 |
| rx90 | 30 | 14.937775 | 388272 | 30, 31, 38 |
| rx90 | 37.5 | 14.318603 | 387344 | 38 |
| rx90 | 43.5 | 12.348738 | 504624 | 44 |
| rx180 | 33.5 | 15.743014 | 352032 | 34, 36 |
| rx180 | 35.5 | 14.491393 | 388856 | 36, 40 |
| rx180 | 37.5 | 12.421084 | 474920 | 40, 42 |
| rx180 | 39.5 | 12.080522 | 412872 | 40, 42 |

The official checker evaluates its adaptive certificate in binary64 with a $10^{-10}$ safety allowance. Its sampled center minima are upper bounds on the infima. The stronger uniform lower bounds in this answer come from the separate integer proof above.
