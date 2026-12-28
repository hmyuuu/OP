# Sources and derivations

## 1. Sources and what was opened

| Source | Checked | Used for |
|---|---|---|
| Tóth et al., *New J. Phys.* **11**(8), 083002 (2009), [10.1088/1367-2630/11/8/083002](https://doi.org/10.1088/1367-2630/11/8/083002) | Crossref: `journal-article`. Introduction, Section 3 (decomposition (31) and the list of axes) and conclusions read as arXiv:0903.3910. | The 21 settings. The statement that better bounds are wanted |
| Wieczorek et al., *Phys. Rev. Lett.* **103**(2), 020504 (2009), [10.1103/PhysRevLett.103.020504](https://doi.org/10.1103/PhysRevLett.103.020504) | Crossref: `journal-article`. Fidelity passage read as arXiv:0903.2213. | 21 settings in the experiment, 31.5 h |
| Michałek, Moon, Sturmfels, Ventura, *Ann. Mat. Pura Appl.* **196**(3), 1025–1054, [10.1007/s10231-016-0606-3](https://doi.org/10.1007/s10231-016-0606-3) | Crossref: `journal-article`, online 2016, volume 2017. Section 6 read as arXiv:1601.06574. | Real rank of ternary sextics |
| Zhou, Guo, Ma, *Phys. Rev. A* **99**(5), 052324 (2019), [10.1103/PhysRevA.99.052324](https://doi.org/10.1103/PhysRevA.99.052324) | Crossref: `journal-article`. Table I, Section V, Appendix D read as arXiv:1902.07496v2. | General bounds. For D(6,3) its lower bound N−2m+1 is only 1 |
| Gühne, Lu, Gao, Pan, *Phys. Rev. A* **76**(3), 030305 (2007), [10.1103/PhysRevA.76.030305](https://doi.org/10.1103/PhysRevA.76.030305) | Crossref: `journal-article`. Read in part as arXiv:0706.2432. | 2N−1 settings for W states (Section 6 below) |
| Sun et al., arXiv:2609.37442 (2026, preprint) | Passage on state characterization read. | 21 settings are still in use. The eight-photon state uses 29 |
| Wang et al., arXiv:2609.33094 (2026, preprint) | One passage read. | 29 settings for eight photons |

**Limit of this check.** The journal PDFs were not opened. The text was read in arXiv versions.

### Key passages

- Tóth et al., Section 3: "21 measurement settings are needed to measure" the projector, with the axes x, y, z, x±y, x±z, y±z, √3x±z, √3z±x, √3y±z, √3z±y and x±y±z. "Needed" refers to their decomposition. No lower bound is given.
- Tóth et al., conclusions: "recent results on the symmetric tensor rank problem suggest that decompositions more efficient than the one in Observation 1 are possible, however, they involve complex algorithms. Thus, it would be interesting to look for better upper bounds for the number of settings used for symmetric operators."
- Wieczorek et al.: 183 correlation measurements in the standard Pauli bases, 21 settings with symmetry, measurement time 31.5 h.

## 2. The condition on the settings

**Claim.** Settings $i=1,\dots,k$ with axes $`a_{iq}`$ determine the fidelity if and only if the six-body tensor $T$ is a linear combination of the $k$ tensors $`a_{i1}\otimes\cdots\otimes a_{i6}`$.

**Proof.**

1. The statistics of setting $i$ are equivalent to the averages of all products of the operators $`a_{iq}\cdot\sigma^{(q)}`$ over subsets of qubits. The fidelity is linear in $\rho$. So the settings determine it if and only if the projector $|D\rangle\langle D|$ is in the real span of these products.
2. Compare the six-body parts. This gives the condition on $T$. So the condition is necessary.
3. It is also sufficient. On a symmetric state, $`\sigma^{(p)}\cdot\sigma^{(q)}`$ has the value 1 for each pair of qubits. So the contraction of $T$ on two slots gives the four-body tensor of the other four qubits. Two more contractions give the two-body tensors and the number 1.
4. The contraction of $`a_{i1}\otimes\cdots\otimes a_{i6}`$ on slots $p,q$ gives $`(a_{ip}\cdot a_{iq})`$ times the product of the other four. Setting $i$ measures it. So all lower even orders follow.
5. A correlation of $|D\rangle$ is nonzero only if $x$, $y$ and $z$ each occur an even number of times. The reasons are: the amplitudes are real, the number of ones is fixed, and a flip of all bits does not change the state. So all odd orders vanish. The verifier checks this. ∎

**The polynomial.** For equal axes, $T$ is described by the polynomial $`p(n)=\langle D|(n\cdot\sigma)^{\otimes6}|D\rangle`$. This is a diagonal element of a rotation by $\pi$ in the spin-3 representation: $p=-P_3(2n_z^2-1)$ for unit $n$, with the Legendre polynomial $P_3$. As a homogeneous polynomial it is $r^6-9r^4z^2+9r^2z^4-z^6$.

**The fidelity formula.** Let the axes be unit vectors, equal on all qubits, with $`T=\sum_iW_ia_i^{\otimes6}`$. For outcomes $`s_q=\pm1`$ the even subset products add up to $`\frac12[\prod_q(1+s_q)+\prod_q(1-s_q)]`$. This is 32 if all outcomes are equal and 0 otherwise. The factor $1/64$ gives

$$\langle D|\rho|D\rangle=\tfrac12\sum_iW_i\Pr{}_i(\text{all six outcomes equal}),\qquad \sum_iW_i=1 .$$

## 3. Lower bound

Group qubits 1–3 and 4–6. A product term becomes a $27\times27$ matrix of rank one. The matrix of $T$ has rank 10 (exact elimination in the verifier). So $k\ge10$. This holds for any axes.

**Equal axes at $k=10$.** If $k=10$, the ten vectors $`a_{i1}\otimes a_{i2}\otimes a_{i3}`$ span the range of the matrix. The range is in the symmetric tensors. A symmetric nonzero product has parallel factors. The same argument works for each group of three qubits. So a solution with 10 settings must use the same axis on all qubits. For $k=11$ or 12 this argument does not work.

## 4. Upper bounds

**17 settings.** The 21 published axes form 11 orbits under sign changes. The sixth powers of the orbits x, y, z, x±y, √3x±z, √3z±x, √3y±z, √3z±y, x±y±z span $p$. The orbits x±z and y±z are not needed. The verifier checks this with exact linear algebra. A linear program shows that the smallest $\sum|W_i|$ is 47 with the 21 axes, and that this value is reached with weight zero on x±z and y±z.

**13 settings.** The solutions have the mirror symmetry $x\to-x$: four mirror pairs, four axes in the mirror plane and the x axis. The 16 even-in-x equations have 12 axis parameters and 9 weights. This leaves a 5-parameter family. I fixed five parameters to the $Y$ values 0.6, 0.3, 0, −0.9 and −0.4 and solved for the others:

| Axis (not normalized) | Weight for this axis | Weight for the unit axis |
|---|---|---|
| (±0.718513532615, 0.6, 1) | −4.596861106392 each | −30.363 |
| (±0.471174701599, 0.3, 1) | 13.347107110837 each | 30.144 |
| (±0.993870469453, 0.886631349891, 1) | 0.628355024117 each | 13.411 |
| (±0.616174978867, 0.016845798836, 1) | −2.398453768155 each | −6.303 |
| (0, 0, 1) | −26.636825945982 | −26.637 |
| (0, −0.9, 1) | −2.814562867246 | −16.690 |
| (0, −0.4, 1) | 14.238678741240 | 22.225 |
| (0, −1.438488271683, 1) | 0.252415551174 | 7.298 |
| (1, 0, 0) | 1.024285809765 | 1.024 |

**Certificate.** The 28 coefficient equations are polynomials $f$ in the 52 axis and weight components. The program selects 28 unknowns and fixes the others. Let $A$ be an approximate inverse of the Jacobian $J$ at the refined point $x_0$. For the maximum norm and $r=10^{-12}$ the program shows with rational numbers

$$\lVert Af(x_0)\rVert+Z r\le r,\qquad Z=\lVert I-AJ(x_0)\rVert+r\max_i\sum_q|A_{iq}|H_q<1 ,$$

where $H_q$ bounds the sum of the absolute second derivatives of $f_q$ on the ball. Then $x\mapsto x-Af(x)$ maps the ball into itself and is a contraction. Its fixed point is an exact real solution.

**Search for smaller weights.** The smallest $\sum|W_i|$ that I found for 13 settings is about 200. I did not optimize this fully.

## 5. Numerical search

The table in the proposal adds the runs of two versions of the program below. They differ only in small details. Each start draws random axes for each qubit and minimizes the squared error with a small ridge term that decreases to $10^{-12}$. One run at $k=12$ used a final ridge of $10^{-10}$. "Reach zero" means a squared error below $10^{-18}$.

The ridge keeps the axes finite. So the listed minima for $k\le12$ are values at finite axes. The factors grow slowly along these runs. I did not prove a positive lower limit of the error.

```python
import sys, itertools, time, numpy as np
from math import comb
k, seconds, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
N, rng = 6, np.random.default_rng(seed)
c6 = {0: -1, 2: 9, 4: -9, 6: 1}                         # r^6 - 9 r^4 z^2 + 9 r^2 z^4 - z^6
def corr(ix):
    a, b, c = (ix.count(j) for j in range(3))
    if a % 2 or b % 2 or c % 2: return 0.0
    return c6[a+b] * comb((a+b)//2, a//2) / (comb(6, a) * comb(6-a, b))
t = np.array([corr(ix) for ix in itertools.product(range(3), repeat=N)])
def fj(V):                                              # V[qubit, setting, xyz]
    pre, suf = [np.ones((k, 1))], [np.ones((k, 1))]
    for i in range(N): pre.append((pre[-1][:, :, None] * V[i][:, None]).reshape(k, -1))
    for i in reversed(range(N)): suf.append((V[i][:, :, None] * suf[-1][:, None]).reshape(k, -1))
    J = np.zeros((k, N, 3, 3**N))
    for i in range(N):
        for c in range(3):
            D = np.zeros((k, 3**i, 3, 3**(N-1-i)))
            D[:, :, c] = pre[i][:, :, None] * suf[N-1-i][:, None]
            J[:, i, c] = D.reshape(k, -1)
    return pre[-1].sum(0) - t, J.reshape(3*k*N, -1)
best, solved, starts, t0 = [], 0, 0, time.time()
while time.time() - t0 < seconds:
    V, mu, reg = .6 * rng.normal(size=(N, k, 3)), 1.0, 1e-2
    r, J = fj(V)
    for it in range(400):                               # Levenberg-Marquardt, ridge reg -> 1e-12
        x = V.transpose(1, 0, 2).ravel(); cost = r @ r + reg * x @ x
        H, g, ok = J @ J.T, J @ r + reg * x, False
        while mu < 1e10 and not ok:
            y = x - np.linalg.solve(H + (reg + mu) * np.eye(x.size), g)
            V2 = y.reshape(k, N, 3).transpose(1, 0, 2); r2, J2 = fj(V2)
            c2 = r2 @ r2 + reg * y @ y; ok = c2 <= cost; mu = max(mu/4, 1e-13) if ok else 4*mu
        if not ok: break
        V, r, J = V2, r2, J2
        if cost - c2 < 1e-4 * cost:
            if reg <= 1.01e-12 and (cost - c2 < 1e-9 * cost or r @ r < 1e-24): break
            reg = max(reg/5, 1e-12)
        if r @ r > .02 and reg < 1e-6 and it > 150: break
    starts += 1; best.append(r @ r)
print(k, "settings:", starts, "starts,", sum(b < 1e-18 for b in best), "reach zero, smallest squared error %.2g" % min(best))
```

Run it with `python3 short.py 12 55 1`. In 55 seconds I got 94 starts, none at zero, smallest squared error 0.15. With `13 55 1` I got 107 starts and 31 of them reached zero.

A second program searched only equal axes. It eliminates the weights by linear least squares. It found no solution in about 1500 starts at $k=12$. At $k=13$ it found 7 solutions in 153 starts. In the mirror-symmetric class it found solutions with 13 axes and none with 12.

**Smaller Dicke states.** For $D(2,1)$ the minimum is 3 (rank argument, and x, y, z are enough). For $D(4,2)$ the same search finds solutions at 7 settings and none at 5 or 6. The numbers 3, 7, 13 agree with $m^2+m+1$ for $D(2m,m)$. This is only a numerical observation.

## 6. Solved neighbour: W states need exactly 2N−1 settings

I first considered the same question for W states. Zhou et al. list the bounds $N-1$ and $2N-1$, with equal axes on all qubits. I found a short proof that $2N-1$ is optimal for any axes. So this case was not proposed. I did not find the proof in the literature, but I did not search for it in depth.

**Proof.** The $N$-body part of the W state corresponds to $z^{N-2}[(N-1)r^2-z^2]$. After scaling this is $`q_N=z^{N-2}(r^2-z^2)`$. Let $R_N$ be the real tensor rank of the symmetric tensor of $`q_N`$. An invertible linear map applied to all slots does not change it.

1. $R_2=3$, because the form $x^2+y^2-z^2$ has rank 3.
2. Contract one slot of $`q_N`$ with a vector $w$ with $w_z\ne0$. The result is a multiple of $z^{N-3}(\alpha r^2+\beta xz+\gamma yz-\delta z^2)$ with $\alpha,\delta>0$. Shift $x$ and $y$ by multiples of $z$ and scale. This gives $`q_{N-1}`$. So the contracted tensor has rank $R_{N-1}$.
3. Take a decomposition of $`q_N`$ with $k$ terms. Let $`a_i`$ be the vectors in the first slot. Suppose that the $z$ axis is in the span of each pair $`a_i,a_j`$. Take one $`a_1`$ that is not parallel to $z$. Then all other $`a_j`$ are in the plane of $`a_1`$ and $z$. Contraction with the normal of this plane gives zero on the right but not on the left. This is a contradiction.
4. So there is a pair whose span does not contain $z$. Then a vector $w$ exists that is orthogonal to both and has $w_z\ne0$. Contraction with $w$ removes at least two terms. So $k-2\ge R_{N-1}$.
5. By induction $R_N\ge2N-1$. Gühne et al. show that $2N-1$ settings are enough. ∎

The same steps for $D(6,3)$ do not give an equally strong bound, because the contracted tensors are not all equivalent.

## 7. What the verifier does and does not do

- It computes the correlations from the state vector with exact numbers.
- It checks the lower bound 10, the published 21 settings, the reduction to 17 and the 13-setting certificate. The operator identity for 13 settings is also checked in floating point. This is only a cross-check.
- It does not repeat the numerical search, the linear program or the proof in Section 6.
- It does not decide $k=10,11,12$.
- The candidate mode was tested on the 13 settings (accepted by the certificate), on 28 rational settings with rescaled axes on two qubits (accepted exactly), and on two invalid inputs (rejected). No accepted example with $k\le12$ can be shown, because none is known.
