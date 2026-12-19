# Research Log — PC-6886

- **2026-12-19 (UTC):** Analyzed the separated-point Ising energy moment problem on $\mathbb{C}$ and planar domains $\Omega$ with critical boundary conditions.
- Separated all singular $`|z_i - z_j|^{-2}`$ pair kernels into a positive-definite regularized Gaussian tempered distribution $G$ with covariance $Q_a$, leaving an integrable inclusion–exclusion remainder $R_I$ whose simultaneous collisions form paths and even cycles.
- Proved the weighted integrability bound $I_n \le C^n n^{5n/6}$ using spherical weighting $w(z) = 2/(1+|z|^2)$ and realized all $R_I$ simultaneously via an independent random finite signed measure $J$.
- Proved the sharp quadratic high-frequency second-moment lower bound and impossibility of a stationary dimension-one scaling law.
- Independently replayed `python3 -IS verify_all.py` in an isolated temporary directory: `rc=0`, byte-for-byte match with `verification_output.txt`, `-O` rejected (`rc=1`), and all 4 negative controls rejected as expected.
