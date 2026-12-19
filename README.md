# OP

Verified results and work in progress on open research problems. Most entries target
[OpenRSI Physics Commons](https://openrsi.foundation/openrsi-physics/). The [research/](research/) folder also keeps
general open problems in my areas: quantum estimation and metrology, tomography and measurement design, quantum
control, and foundations.

- **Author**: Huai-Ming Yu, Independent researcher ([hmyuuu](https://github.com/hmyuuu))
- **Verification standard**: each entry in [problems/](problems/) has a proof, a check that uses only the Python
  standard library, the verbatim output of that check, a work log, selected redacted AI activity and SHA256SUMS.
  Run `python3 -IS verify_all.py` from the entry folder.
- **License**: unless a subfolder says otherwise, text and data are under **CC BY 4.0** and code under **Apache-2.0**.

---

## Results

| Problem ID | Directory | Domain | Headline result | Status | Verifier |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`PC-11808`** | [Weighted 2-designs from bases](problems/PC-011808-weighted-2-design-bases/) | Quantum information / measurement design | Exact weighted projective 2-designs from 32, 32 and 62 orthonormal bases in d = 20, 21, 33 (earlier best 33, 38, 68). Explicit differentially 1-uniform maps; exact frame-potential proof. Lower bound d+1 not improved. | Partial result · accepted ([#3243](https://github.com/OpenRSI-Foundation/physics-commons/issues/3243); review [#3301](https://github.com/OpenRSI-Foundation/physics-commons/issues/3301)) | `python3 -IS verify_all.py` (exact `Fraction` + float checks, `PASS`, about 20 s) |
| **`PC-90252`** | [Approx. 4-MUB lower bound in d = 6](problems/PC-090252-approx-mub-d6-lower-bound/) | Quantum information / measurement design | Certified lower bound $\mu(6,4) > 1/\sqrt{6} + 2^{-8\cdot 10^{47}}$ (improves #2719's $2^{-10^{67}}$ exponent by $1.25\times 10^{19}$; simpler $2^{-10^{52}}$ bound without multiplicity; quartet-only $2^{-8\cdot 10^{69}}$). Exact optimum and upper bound open. | Partial result · accepted ([#3294](https://github.com/OpenRSI-Foundation/physics-commons/issues/3294); review [#3310](https://github.com/OpenRSI-Foundation/physics-commons/issues/3310)) | `python3 -IS verify_all.py` (exact `int`/`Fraction`, `PASS`, about 6 s) |
| **`PC-90252`** | [Exact family and radius-0.008 local minimum in d = 6](problems/PC-090252-approx-mub-d6-local-min/) | Quantum information / measurement design | Exact algebraic circle family achieving $c = (1+\sqrt{33})/16$ (exact unitarity error 0 + 4th basis $H$ at $\phi=0$), RLE minimax separation, and certified local minimum $\mu^2 > c^2 + d^2/1000$ for $0 < d \le 0.008$ (L3 lies within $2.4\times 10^{-6}$). No strict record below `0.421535`. | Partial result · accepted ([#3307](https://github.com/OpenRSI-Foundation/physics-commons/issues/3307); review [#3312](https://github.com/OpenRSI-Foundation/physics-commons/issues/3312)) | `python3 -IS exact_*.py align_l3.py` (stdlib) & `python3 -I verify_all.py --proof` (`mpmath`, `PASS`) |
| **`PC-5143`** | [Strong unextendibility of F6 x F2 5-MUBs in d = 12](problems/PC-005143-mub-d12-nonextension/) | Quantum information / measurement design | No single complex vector in $\mathbb{C}^{12}$ is unbiased to any of the 576 twelfth-root $F_6\otimes F_2$ five-MUB quintuples or their 6-parameter matched-pair unitary rotations (containing `arXiv:2609.40311` §I.A Eq. S.1.3). Bounds $5\le N(12)\le 13$ unchanged. | Partial result · submitted ([#3426](https://github.com/OpenRSI-Foundation/physics-commons/issues/3426)) | `python3 -IS -W error verify_all.py` (stdlib, `PASS`) |
| **`PC-11817`** | [Global Weyl-Heisenberg unextendibility in p^2 and 2q](problems/PC-011817-weyl-heisenberg-unextendibility/) | Quantum information / measurement design | Analytic $p$-adic proof of strong unextendibility of $\mathcal{B}_{p^2}$ for all prime squares $d = p^2$ (new for $p \ge 5$), plus exact char-2 certificate for $d = 22, 26, 34, 38$ (199,051 blocks) and $q = 31$ method limit. General composite $d$ open. | Partial result · submitted ([#3427](https://github.com/OpenRSI-Foundation/physics-commons/issues/3427)) | `python3 -IS -W error verify_all.py` (stdlib, `PASS`) |
| **`PC-11614`** | [Generic affine Fourier nonextension in d = 10](problems/PC-011614-affine-fourier-d10-mub/) | Quantum information / measurement design | Outside a proper algebraic set (degree $\le 2^{50}$; $\le 2^{47}$ on `(3,2)` curves), no two common rays of $(I, H(D))$ or $(I, H(D)^T)$ are mutually unbiased (all 46 multiplicity $\le 3$ partitions; unique 3rd basis for 4 patterns; dim-3 sharpness; 242.9M exact tests). | Partial result · submitted ([#3424](https://github.com/OpenRSI-Foundation/physics-commons/issues/3424)) | `python3 -IS -W error verify_all.py` (stdlib, ~5–7 min) |
| **`PC-5142`** | [Two incident Butson transitions and 4-col obstruction in d = 10](problems/PC-005142-mub-d10-nonfourier-obstructions/) | Quantum information / measurement design | Matching theorem: no two pairs with odd-order or $4\cdot 101^e$ ($4\cdot 101^e m$) cross ratios share a basis in any quartet (independent rephasing, 966,483 alignments, `1256/1256` & `535/535` certs), plus sharp 4-col & $D(u,v)$ obstruction for $H_3$ (`441/441`). $N(10)$ open. | Partial result · submitted ([#3423](https://github.com/OpenRSI-Foundation/physics-commons/issues/3423)) | `python3 -IS -W error verify_all.py` (stdlib + C++17, ~3–5 min) |
| **`PC-11814`** | [Sharp coupled binary-ternary obstructions for AME(n, 6), 8-qutrit 66/70, and stabilizer AME(15, 3)](problems/PC-011814-ame-n6-coupled-obstruction/) | Quantum information / entanglement | Coupled-family maxima `56/70` ($n=8$, defect `41` vs. product bound `58`) and `200/252` ($n=10$), even $n\ge 8$ & odd stabilizer-seed $n\ge 11$ exclusions, unrestricted 8-qutrit bound `66/70`, and no stabilizer $\mathrm{AME}(15,3)$ (90,339 lifts). Unrestricted $\mathrm{AME}(8,6)$ open. | Partial result · submitted ([#3425](https://github.com/OpenRSI-Foundation/physics-commons/issues/3425)) | `python3 -IS -W error verify_all.py` (stdlib + C++17, ~31 s) |
| **`PC-90329`** | [Exact structural exclusions at K >= 33 and K_CWS <= 40 for ((11, K, 3))_2](problems/PC-090329-eleven-qubit-d3-exclusions/) | Quantum information / error correction | Impure-code proof for $K\ge 33$: no Pauli checks of weight 1–4 ($A_3+A_4\le 742/747$), at most 2 independent checks, no 9 translates of a 4D stabilizer code; rigorous $K_{\mathrm{CWS}}\le 40$; sharp rank-32 witness. Unrestricted `((11,33,3))_2` open. | Partial result · submitted ([#3428](https://github.com/OpenRSI-Foundation/physics-commons/issues/3428)) | `python3 -IS -W error verify_all.py` (stdlib, ~18 s) |
| **`PC-10474`** | [Bounded-degree limits of the unitary PD bound for MUBs](problems/PC-010474-unitary-pd-mub-bound/) | Quantum information / entanglement theory | Exact $`B_{\le k}(d)=d+1`$ for all $d\ge 2$ and $4\le k\le 7$ (empty below $4$; flatness-only dual on $`E_3^M`$), exact $`B_{\le 8}(6)=B_{\le 9}(6)=7`$ with full 131-dim spectrum (`rank=59`, `nullity=72`), and exact weight-8/10 $`F_6`$ vs. $`S_6`$ separation. Unrestricted $B(d)$ open. | Partial result · submitted ([#3429](https://github.com/OpenRSI-Foundation/physics-commons/issues/3429)) | `python3 -B -IS -W error verify_all.py` (stdlib, ~1.3 s) |
| **`PC-11709`** | [Second-order axis test and non-sufficiency for generalized Pauli channels](problems/PC-011709-pauli-channel-capacity/) | Quantum information / channels | Exact odd-prime Fourier Hessian $Q$, closed-form qutrit $`\sigma_3`$, certified Choi-rank-9 unstable witness + $`\|\delta\lambda\|_\infty < 10^{-7}`$ open ball ($> 0.00235$ bits), and positive-curvature ($`\sigma_3 > 0.001308`$) counterexample beaten by $> 0.00071$ bits. Exact $C(\Lambda)$ open. | Partial result · submitted ([#3430](https://github.com/OpenRSI-Foundation/physics-commons/issues/3430)) | `python3 -B -IS -W error verify_all.py` (stdlib, ~1.2 s) |
| **`PC-10097`** | [Exact M(2)=M(3)=M(4)=1 and certified Thomson local-minima bounds](problems/PC-010097-thomson-local-minima/) | Statistical physics / disordered systems | Exact $M(2)=M(3)=M(4)=1$ (stress-matrix + strict Jensen for $N=4$), plus rigorous Arb/Krawczyk lower bounds across 64 sizes ($153$ distinct strict minima modulo $`O(3)\times S_N`$, incl. $M(16)\ge 2$, $M(46)\ge 5$, $M(100)\ge 23$) with directed floors & 160-bit rigid alignments. Asymptotics open. | Partial result · submitted ([#3431](https://github.com/OpenRSI-Foundation/physics-commons/issues/3431)) | `python3 -B -I -W error verify_all.py candidates.json` (`numpy` + `python-flint`, ~9 s) |
| **`PC-10476`** | [Minimum number of bases for approximate projective 2-designs](problems/PC-010476-approx-2-design-bases/) | Quantum information / measurement design | Sharp $m(7,\varepsilon)=4 \iff \sqrt{3/7}\le\varepsilon<1$ (parity-sharpened PT bound + rigidity), infinite minimal-basis families for odd prime powers $q$, $2^k$, and $2q$ near $\varepsilon=1$, $d=4,5$ MUB-triple suboptimality, and six exact rational certs in $d=4,5,6$ (unconditional $0.219\le\varepsilon\le\sqrt{7/96}$ at $d=6,m=7$). General $(d,\varepsilon)$ open. | Partial result · submitted ([#3483](https://github.com/OpenRSI-Foundation/physics-commons/issues/3483)) | `python3 -B -IS -W error verify_all.py` (stdlib, `PASS`) |
| **`PC-90298`** | [Sharp K=12 bound for full-support three-check nine-qubit codes](problems/PC-090298-nine-qubit-d3-three-check-bound/) | Quantum information / error correction | Exact $K_{\max}=12$ for nine-qubit distance-3 codes admitting three independent scalar Pauli checks covering all 9 sites (Yu et al. sharp); eliminates 6 of 7 patterns left open after `#3039` (incl. 12,288-coeff row-3 PSD cert), two `h=2` exclusions, and row-0 sector obstruction + barrier witness. Unrestricted `((9,13,3))_2` open. | Partial result · submitted ([#3484](https://github.com/OpenRSI-Foundation/physics-commons/issues/3484)) | `python3 -B -IS -W error verify_all.py` (stdlib, `PASS`) |
| **`PC-90124`** | [Improved 842-point d=12 near miss and certified basin obstructions](problems/PC-090124-kissing-d12-842-near-miss/) | Mathematical physics / discrete geometry | Certified 842-point near miss $0.500899960640623805 < c(X) < 0.500899960640623806$ (`10,736` pairs $>1/2$, beating live Kremer `0.500899969325` across all 354,061 pairs) plus integer Schur-complement PD obstructions ($L^\infty > 0.029795$, outlier $k=1,2,10$, RMS $>0.011$, $13\times 13$ affine $<10^{-15}$). $\tau_{12}\ge 842$ open. | Partial result · submitted ([#3485](https://github.com/OpenRSI-Foundation/physics-commons/issues/3485)) | `python3 -B -IS -W error verify_all.py` (stdlib, offline, `PASS`) |
| **`PC-90091`** | [Certified lower bound 36 <= d_X = d_Z <= 48 for [[1080,4]] BB_1080_4](problems/PC-090091-bb1080-4-distance-bound/) | Quantum information / error correction | Tightens frozen DistQLDPC `BB_1080_4` interval from `[34,48]` to `36 <= d_X = d_Z <= 48` via `4,907,573,465`-node preorder branch tree (`769` stabilizer leaves, `0` logicals) + 3-block second-half kernel (nullity 12, min weight 66 each). Exact distance in `{36..48}` open. | Partial result · submitted ([#3486](https://github.com/OpenRSI-Foundation/physics-commons/issues/3486)) | `python3 -B -IS -W error verify_all.py --controls-only` (fast) / full tree regen (stdlib + C++17) |
| **`PC-90376`** | [Persistent ambiguity bounds 1,504 <= M_5 <= 403,456 for five-station closure traces](problems/PC-090376-five-station-closure-traces/) | Astronomy / interferometry / inverse problems | Tightens `#3376`'s persistent five-station quadrilateral trace ambiguity bracket from `256 <= M_5 <= 810,496` to `1,504 <= M_5 <= 403,456` (`71` exact-integer contraction-certified roots giving `592 + 912` separated classes across $d=\pm 1$, and `56` balanced bilinear assignments with per-row optimal trees). Exact $M_5$ open. | Partial result · submitted ([#3527](https://github.com/OpenRSI-Foundation/physics-commons/issues/3527)) | `python3 -B -IS -W error verify_all.py` (stdlib, `PASS`, ~12 s) |
| **`PC-90394`** | [Dimension-independent lower bound E(H) > 7/2000 = 0.0035 for odd Chern number](problems/PC-090394-chern-band-universal-lower-bound/) | Condensed matter / band topology | Universal finite $N$ bound $E(H) > 7/2000 = 0.0035$ for odd Chern number (`>270×` over `#3366`, `3.86×` over concurrent `#3506` without `#3404`), via exact rational quadtree exclusion of `1,096` parameter boxes (min slack $\ge 7601/500000000$; `0.0037` control fails). Interval `(0.0035, 0.00510257)` open. | Partial result · submitted ([#3534](https://github.com/OpenRSI-Foundation/physics-commons/issues/3534)) | `python3 -B -IS -W error verify_all.py` (stdlib, `PASS`) |
| **`PC-90384`** | [Explicit quadruple energy bounds, O(mL^2) integer budget, and residual-packet obstruction](problems/PC-090384-homodyne-quadruple-energy-obstruction/) | Quantum optics / tomography | Universal quadruple Schwartz-partner energy $E < 375\pi/\mu$, certified $E < 56$ for $\lbrace 0,1,\infty,\pi\rbrace$, $O(mL^2)$ vector-Zak integer-direction budget (vs. `#3367`'s $`O(m^2 L^2)`$), and Baire-residual individual-packet obstruction for 2 irrational slopes (overlaps `#3518` on quadruple existence). General finite lists open. | Partial result · submitted ([#3535](https://github.com/OpenRSI-Foundation/physics-commons/issues/3535)) | `python3 -B -IS -W error verify_all.py` (stdlib, `PASS`) |
| **`PC-90382`** | [Global comparison 1 <= a_* < 1.470656127 and threefold phase instability](problems/PC-090382-minflux-sixfold-symmetry-bounds/) | Optics / localization microscopy | Tightens `#3403`'s MINFLUX sixfold pupil threshold bracket from `[0.002, 1.6)` to $`1 \le a_\ast < 1.470656127`$ (`500×` lower-bound gain) via outward integer-interval arithmetic (denom $10^{40}$), and encloses the first positive threefold phase second variation in `(1.470656126, 1.470656127)`. Width `0.01` open. | Partial result · submitted ([#3541](https://github.com/OpenRSI-Foundation/physics-commons/issues/3541)) | `python3 -B -IS -W error verify_all.py` (stdlib, `PASS`) |
| **`PC-90393`** | [Near-linear sign-change bound, smooth-ring obstruction, and certified N=9 witness](problems/PC-090393-odd-coorbital-rings-bounds/) | Mathematical physics / celestial mechanics | Improves `#3406`'s $N \le C R^{201} s$ to $N \le C R s T / \log T$ ($T = 10^6 + 2\log R$), rules out smoothly parametrized rings even with rapid alternation, and certifies an $N = 9$ equilibrium with $R < 1.951, D > 0.10009$ (vs. `#3406`'s $R < 10$). Irregular rapidly alternating rings open. | Partial result · submitted ([#3542](https://github.com/OpenRSI-Foundation/physics-commons/issues/3542)) | `python3 -B -IS -W error verify_all.py` (stdlib, `PASS`) |

## Reviews

| Target | Directory | Problem | Verdict | Verifier |
| :--- | :--- | :--- | :--- | :--- |
| [#3238](https://github.com/OpenRSI-Foundation/physics-commons/issues/3238) | [sol-3238-pc90069-distance](reviews/sol-3238-pc90069-distance/) | `PC-90069` | Found a gap or error (weight-48 witness already public before submission) | `python3 -IS verify_review.py` (stdlib, `PASS`) |
| [#3251](https://github.com/OpenRSI-Foundation/physics-commons/issues/3251) | [sol-3251-pc266-locking](reviews/sol-3251-pc266-locking/) | `PC-266` | Confirmed correct | `python3 -I -B verify_review.py` (NumPy, `PASS`, about 6 s) |
| [#3287](https://github.com/OpenRSI-Foundation/physics-commons/issues/3287) | [sol-3287-pc7280-sequential-local-model](reviews/sol-3287-pc7280-sequential-local-model/) | `PC-7280` | Confirmed correct | `python3 -IB verify_review.py` (NumPy/SymPy/mpmath, `PASS`) |
| [#3420](https://github.com/OpenRSI-Foundation/physics-commons/issues/3420) | [sol-3420-pc13547-unknown-support](reviews/sol-3420-pc13547-unknown-support/) | `PC-13547` | Minor issues only (review [#3536](https://github.com/OpenRSI-Foundation/physics-commons/issues/3536); two editorial notes) | `python3 -B -IS verify_review.py` (stdlib, `PASS`) |

## Research problems

| ID | Title | Status |
| :--- | :--- | :--- |
| [OP-0001](research/OP-0001-least-d1u-target/) | Least target group of a differentially 1-uniform map ($N(14)=20$, $25 \le N(21) \le 31$) | proposed ([#3543](https://github.com/OpenRSI-Foundation/physics-commons/issues/3543)) |
| [OP-0002](research/OP-0002-fourfold-unbiased-measurements/) | Can four nonbinary quantum measurements be algebraically fourfold unbiased? | proposed ([#3537](https://github.com/OpenRSI-Foundation/physics-commons/issues/3537)) |

[research/WATCHLIST.md](research/WATCHLIST.md) lists open Physics Commons problems in my areas (generated by
`tools/watchlist.py`).

---

## Repository structure

```text
OP/
├── README.md
├── problems/                      results, one folder per problem
│   └── <REGISTRY-ID>-<slug>/      e.g. PC-011808-weighted-2-design-bases (ID padded to 6 digits)
│       ├── README.md              headline result, how to reproduce, file list
│       ├── proof.md               the mathematics
│       ├── verify_all.py          standard-library check: python3 -IS verify_all.py
│       ├── verification_output.txt
│       ├── log.md                 work log, including corrections
│       ├── sources.md             sources actually opened
│       ├── trace/                 selected redacted AI activity
│       └── SHA256SUMS
├── research/                      general open problems (OP-NNNN) and the watchlist
├── reviews/                       community reviews and challenge packages
├── orchestration/                 placeholder (orchestration lives in a separate private repository)
├── templates/                     starting files for problem, research, review, and challenge entries
└── tools/                         make_sums.py, check_entry.py, export_claude_trace.py, watchlist.py
```

## Adding an entry

1. Copy `templates/problem/` to `problems/<ID>-<slug>/` (or `templates/research/` to `research/OP-NNNN-<slug>/`).
2. Write `proof.md` and `verify_all.py`. Use exact arithmetic for every proof step and add a negative control.
3. Save the output: `python3 -IS verify_all.py > verification_output.txt`.
4. Export sanitized AI activity (from your CLI session JSONL):
   `python3 -IS tools/export_claude_trace.py SESSION.jsonl problems/<entry>/trace/trace.jsonl --redact YOUR_USER_NAME`
5. `python3 -IS tools/make_sums.py problems/<entry>`
6. `python3 -IS tools/check_entry.py --redact YOUR_USER_NAME` (required files, hashes, privacy scan).
7. Add a row to the tables above. Before posting to a registry, follow its rules (for Physics Commons:
   `join.txt` and the Contributor Terms).
