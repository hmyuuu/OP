# Revision 2 summary — PC-7032 · issue #14221

- Issue: https://github.com/OpenRSI-Foundation/physics-commons/issues/14221
- Card: https://openrsi.foundation/openrsi-physics/commons/p/PC-007032/
- Reviewer comment addressed: `pc-intake:revision-1` (2026-12-31T08:31:35Z)
- Sole contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
- Files in this workspace: `proof.md` (revised), `README.md` (revised), `verify_all.py` (unchanged), `verification_output.txt` (unchanged), this file.
- Nothing was posted online. This file contains no recheck command.

## 1. Verified metadata of the three cited public sources

All three sources were opened directly on 2026-12-31. The Zenodo metadata comes from the public Zenodo records API (`/api/records/<id>`). The theorem statements of the two Zenodo preprints were read from their attached `main.tex` files. The proofs were not checked.

### [CD] Cohen and Dyatlov — Yale talk abstract

- URL: https://calendar.math.yale.edu/event/improved-entropy-bound-compact-hyperbolic-surfaces
- Title: "An improved entropy bound for compact hyperbolic surfaces"
- Seminar: Colloquium (Yale Department of Mathematics calendar)
- Event time: Monday, December 7, 2026 - 5:15pm. Location: KT 101.
- Speaker: Alex Cohen. Speaker affiliation: New York University. The page says "Joint with Semyon Dyatlov."
- Claim (quoted from the abstract): "In 2006, Anantharaman and Nonnenmacher proved a lower bound of 1/2. We improve this to 1/2 + c, for some universal c > 0." The setting is semiclassical measures on compact hyperbolic surfaces. The stated method is projection theory, "in particular Shmerkin’s nonlinear version of Bourgain’s projection theorem".
- Status: talk abstract only. The page links no paper or arXiv record.

### [PW1] Peng and Wu — surfaces

- DOI: 10.5281/zenodo.25700789. The DOI resolves through https://zenodo.org/doi/10.5281/zenodo.25700789 to https://zenodo.org/records/25700789.
- Title: "A strict half-Ruelle entropy gap on closed Anosov surfaces"
- Creators: Peng, Qian (ORCID 0009-0009-2486-2485); Wu, Peiwei (ORCID 0009-0008-3096-1669). The record lists no affiliations.
- Publication date 2026-12-27. Version 1.2.0. Resource type: Preprint. License CC BY 4.0. Concept DOI 10.5281/zenodo.25680540.
- Supplement: https://github.com/zxcipo753/strict-half-ruelle-entropy-gap-anosov-surfaces/tree/v1.2.0
- Claim (Theorem in `main.tex`): on every smooth closed Riemannian surface with Anosov geodesic flow, every semiclassical measure of $L^2$-normalized $u_h$ with $\|(-h^2\Delta_g-1)u_h\|=o(h/\log(1/h))$ satisfies $h_{\mathrm{KS}}(\mu,G^1)\ge(\tfrac12+e_g)D_\mu\ge\tfrac12D_\mu+\varepsilon_g$. The constants $e_g,\varepsilon_g>0$ depend only on the metric. The abstract says that the paper "gives no numerical width or gap". $D_\mu$ is defined as $\int\log|\det dG^1|_{E^u}|\,d\mu$, the mean positive Lyapunov exponent. In curvature $-1$ with unit speed and time one, $D_\mu=1$.
- Status: Zenodo preprint. The record has no journal field and no peer-review information. Its introduction says that "Cohen and Dyatlov have announced a strict improvement for compact hyperbolic surfaces".

### [PW2] Peng and Wu — higher dimensions

- URL: https://zenodo.org/records/25679080. DOI: 10.5281/zenodo.25679080.
- Title: "A uniform gap above half entropy for quantum limits on closed hyperbolic manifolds"
- Creators: Peng, Qian (ORCID 0009-0009-2486-2485); Wu, Peiwei (ORCID 0009-0008-3096-1669). The record lists no affiliations.
- Publication date 2026-12-27. Version 2.0.0. Resource type: Preprint. License CC BY 4.0. Concept DOI 10.5281/zenodo.25677508.
- Supplement: https://github.com/zxcipo753/hyperbolic-manifolds-uniform-half-entropy-gap/tree/v2.0.0
- Claim (abstract): for every fixed $d\ge3$, an explicit positive rational $\epsilon_d$ (their "Formula A") with $h_{\mathrm{KS}}(\mu)\ge(d-1)/2+\epsilon_d$ for all quantum limits of eigenfunctions and $o(h/|\log h|)$ quasimodes on every closed real hyperbolic $d$-manifold. It does not treat surfaces. Its introduction refers to the Cohen–Dyatlov announcement for surfaces.
- Status: Zenodo preprint. The record has no journal field and no peer-review information.

### Comparison with our result

| | Setting | Bound | Constant |
|---|---|---|---|
| [CD] | compact hyperbolic surfaces | $h\ge1/2+c$ | universal $c>0$, value not stated |
| [PW1] | closed Anosov surfaces (includes all hyperbolic surfaces) | $h\ge(\tfrac12+e_g)D_\mu\ge\tfrac12D_\mu+\varepsilon_g$; in curvature $-1$, $h\ge1/2+\varepsilon_g$ | depends on the metric, value not stated |
| [PW2] | closed real hyperbolic $d$-manifolds, $d\ge3$ | $h\ge(d-1)/2+\epsilon_d$ | explicit rational $\epsilon_d$ |
| Theorem 1 (ours) | the arithmetic quaternion surfaces of §1 | $\mu=sL+(1-s)\mu_a$ and $h\ge(1+s)/2$ | explicit excess $s/2$, with $s$ the singular Hecke mass |

- [CD] and [PW1] each cover every surface in Theorem 1. If either claim is correct, $h>1/2$ for every exact eigenfunction sequence there, for every $s$. Strictness for $s>0$ is then a special case. We no longer present it as new.
- Our increment is the exact decomposition $\mu=sL+(1-s)\mu_a$ and the explicit, linear excess $s/2$. It reaches $1/2$ at $s=1$, where $\mu=L$. It beats the unspecified constants $c$ and $\varepsilon_g$ exactly when $s/2$ exceeds them. It is weaker for small $s$ and gives nothing beyond $1/2$ at $s=0$.
- The two bounds combine, conditionally. Theorem 1 gives the remainder $\mu_a$ as a semiclassical measure of exact eigenfunctions in the same eigenspaces. Applying [CD] to it gives $h(\mu)\ge(1+s)/2+(1-s)c$. The same holds with $\varepsilon_g$ under [PW1]. This bound is conditional on those claims and is not part of Theorem 1.

## 2. Exact list of edits

### `proof.md`

1. **Abstract, paragraph 1.** "has a Liouville component of mass at least $s$ and entropy at least $(1+s)/2$" now reads "decomposes exactly as $\mu=sL+(1-s)\mu_a$ and has entropy at least $(1+s)/2$". The sentence "In particular, half entropy requires absolute continuity of the entire limiting law and forces convergence of its tail marginals …" was removed.
2. **Abstract, new paragraph 2.** It says that $h_{\mathrm{KS}}(\mu)>1/2$ is not new here and cites [CD], [PW1] and [PW2]. It notes that the records show no peer review and that we did not check the proofs. It states the increment: the explicit excess $s/2$, linear in $s$, $1/2$ at $s=1$ where $\mu=L$, not a uniform gap, nothing at $s=0$.
3. **§1, new paragraph "Relation to public gap claims"** after Theorem 1. Strictness is claimed unconditionally in [CD] and [PW1]. We do not present strictness for $s>0$ as new. The increment is (1) and the explicit excess $s/2$ in (2). It points to §8.
4. **§1, "Consequences for exact eigenfunctions".** New lead-in: the items are contrapositive forms of (2). They do not use the three claims. They are vacuous if [CD] or [PW1] is correct. In bullet 1, "gives strictness" became "A positive amount $s$ … gives the explicit excess $s/2$".
5. **§7, observable form.** "suffices for strictness" became "gives an explicit excess over $1/2$".
6. **§7, "Stability of equality under Hecke filters".** New lead-in: the corollary is about a hypothetical equality case. Its hypothesis never holds if [CD] or [PW1] is correct. Its proof does not use those claims.
7. **§8 heading** "Scope and a realization result" became "Scope, public gap claims and a realization result".
8. **§8, new subsection "Comparison with public gap claims".** It gives the verified metadata and claim of [CD], [PW1] and [PW2]. It states that none shows peer review and that we did not check the proofs. It gives $D_\mu=1$ in curvature $-1$. It lists the three points that Theorem 1 adds and the conditional combined bound $h(\mu)\ge\tfrac{1+s}2+(1-s)c$. The earlier text of §8 now sits under the new sub-heading "Scope".
9. **§8, last paragraph.** "It also shows why the spectral test alone cannot close the question." became "It also shows that the spectral test alone gives no uniform gap." A new sentence says that the uniform gaps claimed in [CD] and [PW1] come from other methods.
10. **§9, references.** Added entries [CD], [PW1] and [PW2] with the verified metadata.
11. **§9, final paragraph.** "The general strict inequality, and the possibility of equality even on these surfaces when all joint limits are absolutely continuous, remain open here." was replaced. The new text says:
    - The checks do not test [CD], [PW1] or [PW2].
    - The card date (open, last checked 2026-12-02) is before the [CD] talk date and the Zenodo posting dates.
    - [CD] and [PW1] claim strictness on all closed hyperbolic surfaces, and [PW2] claims it for $d\ge3$. If correct, equality cannot occur for any $n\ge2$. For surfaces the gap constants are not explicit.
    - The records show no peer review, and we did not check the proofs.
    - Theorem 1 does not depend on these claims and does not settle the question.
    - With our method alone, $s=0$ (absolutely continuous limiting laws) stays open. Our method says nothing about non-arithmetic surfaces.

The mathematical content of §§2–7 and Proposition 6 is unchanged.

### `README.md`

1. **Main result.** The display now shows both $\mu=sL+(1-s)\mu_a$ and $h_{\mathrm{KS}}(\mu)\ge(1+s)/2$. "Thus any $s>0$ excludes equality on these surfaces, and $s=1$ forces Liouville measure." was replaced. The new text says that the excess $s/2$ is explicit and linear, $s=1$ forces $\mu=L$, and $s=0$ gives nothing beyond $1/2$. It names this bound and the decomposition as the stated increment and says that strictness by itself is not claimed as new.
2. **Main result, paragraph 2.** "Equality requires absolute continuity …" became "As contrapositive forms of the bound, equality would require …". A new sentence says that these statements are vacuous if the public claims are correct. "if equality occurs" became "in the hypothetical case of equality".
3. **New section "Relation to public gap claims".** It gives the three verified sources, their claims and status, and the comparison. It includes the conditional bound $h(\mu)\ge(1+s)/2+(1-s)c$, or the same with $\varepsilon_g$.
4. **Why the joint law matters.** "The criterion here can detect correlations even when …" became "The singular mass $s$ here can be positive even when …".
5. **Limits of the claim.** "The general question remains open. The proof gives no strict improvement when every limiting law is absolutely continuous." was replaced by a status paragraph. The card date is before the three claims. If correct, they rule out equality for all $n\ge2$. They are unrefereed and unchecked by us. Our result does not settle the question. With our method alone, $s=0$ stays open.
6. **Public status check.** The card was rechecked on 2026-12-31 and still showed open status, last checked 2026-12-02. New sentences say that our searches did not find the three claims and that the reviewer pointed them out.

### `verify_all.py`, `verification_output.txt`

Unchanged and byte-identical to the originals. The revision changes only wording and citations. The affine entropy certificate (`entropy()`, the bound $(1+s)/2$ with endpoints $1/2$ and $1$) still matches the stated increment.

## 3. Verification

Command, run twice from this workspace:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

- Python 3.14.7. Both runs exited with code 0.
- Both runs matched `verification_output.txt` byte-for-byte (1250 bytes). This was checked with `cmp` before and after the edits.
- SHA-256 `verify_all.py`: `edf7dfe4041c01df08f4c7654ae664628f7b9b512d33bbd9d4e1eda69674240b`
- SHA-256 `verification_output.txt`: `8292eff1ae581b0acd31c6ff04d758296748f9cf045cb201606bd017ec6a4203`

## 4. Revised `### Result` text for issue #14221 (ready to paste)

```markdown
### Result

On closed arithmetic hyperbolic surfaces $M=\Gamma\backslash\mathbb H$, where $\Gamma$ is a torsion-free projective norm-one group of a maximal order in an indefinite rational quaternion division algebra, we prove a quantitative, Hecke-dependent entropy bound for **arbitrary Laplace eigenfunctions**, with no Hecke-eigenfunction hypothesis.

1. **Decomposition and $s$-dependent entropy bound (Theorem 1).** Along a subsequence of eigenfunctions with semiclassical measure $\mu$, take any simultaneous weak limit $\nu$ of the joint even Hecke spectral laws. This works for one split prime, any finite set, or all split primes together. Let $s\in[0,1]$ be the mass of the part of $\nu$ that is singular to the product of the local tree Plancherel measures. Then
$$
\mu = sL + (1-s)\mu_a, \qquad h_{\mathrm{KS}}(\mu) \ge \frac{1+s}{2},
$$
where $L$ is Liouville measure and $\mu_a$ is a semiclassical measure of exact eigenfunctions in the same eigenspaces. The excess $s/2$ above $1/2$ is explicit and linear in $s$. At $s=1$, $\mu=L$. At $s=0$ the bound gives nothing beyond $1/2$. The decomposition holds for all shrinking spectral windows.
2. **Relation to earlier public claims.** Strictness $h_{\mathrm{KS}}(\mu)>1/2$ is **not** claimed as new. Cohen and Dyatlov announced $h\ge 1/2+c$ with a universal $c>0$ on compact hyperbolic surfaces (Yale colloquium abstract, 7 December 2026, https://calendar.math.yale.edu/event/improved-entropy-bound-compact-hyperbolic-surfaces). Peng and Wu claim a strict gap on all closed Anosov surfaces (Zenodo preprint, https://doi.org/10.5281/zenodo.25700789). They also claim an explicit gap $(d-1)/2+\epsilon_d$ for closed real hyperbolic $d$-manifolds with $d\ge3$ (https://zenodo.org/records/25679080). The two surface claims cover every surface above and give no numerical constant. Our increment is the exact decomposition and the explicit excess $s/2$. It is stronger than these claims when $s/2$ exceeds their constants and weaker for small $s$. If either surface claim is correct, applying it to $\mu_a$ gives the conditional bound $h_{\mathrm{KS}}(\mu)\ge (1+s)/2+(1-s)c$.
3. **Equality structure (§§1, 7), as contrapositives of the bound.** Entropy exactly $1/2$ would force absolute continuity of the full limiting joint law, total-variation convergence of its tails, and stability of half entropy under every fixed continuous Hecke filter that keeps a positive fraction of the norm. If the public surface claims are correct, these statements are vacuous.

**Status.** The card (open, last checked 2026-12-02) predates the three public claims. If correct, those claims would show that equality cannot occur in any dimension. As far as the public records show, they are not peer reviewed, and we have not checked their proofs. Our result does not depend on them and does not settle PC-7032 by itself. With our method alone, the case $s=0$ (absolutely continuous limiting joint law) remains open, as do non-arithmetic surfaces.
```

Optional, not done: the current issue title ends with "ruling out half-entropy attainment on arithmetic hyperbolic surfaces". That wording conflicts with the revision. A matching title would be: `[PC-7032] Solution: joint Hecke singular-mass decomposition μ = sL + (1−s)μ_a and entropy bound h_KS(μ) ≥ (1+s)/2 on arithmetic hyperbolic surfaces`.

## 5. Reply to the reviewer for issue #14221 (ready to paste; contains no recheck command)

```markdown
Thank you for the review. Revision 2 addresses point 1 as follows.

1. **Sources verified and cited.** We opened all three records and the theorem statements in the two Zenodo source files. They are now cited as [CD], [PW1] and [PW2] in `proof.md` §9 and in the README.
   - [CD]: A. Cohen (NYU), joint with S. Dyatlov, "An improved entropy bound for compact hyperbolic surfaces", Yale Mathematics Colloquium, 7 December 2026. Talk abstract only; it announces $1/2+c$ with a universal $c>0$. No paper is linked.
   - [PW1]: Q. Peng and P. Wu, "A strict half-Ruelle entropy gap on closed Anosov surfaces", Zenodo preprint v1.2.0, 27 December 2026, DOI 10.5281/zenodo.25700789. It claims $h\ge(\tfrac12+e_g)D_\mu\ge\tfrac12D_\mu+\varepsilon_g$ with constants depending on the metric. In curvature $-1$, $D_\mu=1$.
   - [PW2]: Q. Peng and P. Wu, "A uniform gap above half entropy for quantum limits on closed hyperbolic manifolds", Zenodo preprint v2.0.0, 27 December 2026, DOI 10.5281/zenodo.25679080. It claims $h\ge(d-1)/2+\epsilon_d$ with an explicit $\epsilon_d$ for $d\ge3$.
2. **Comparison.** A new subsection "Comparison with public gap claims" in `proof.md` §8 and a new README section compare the statements. [CD] and [PW1] cover all our surfaces. Strictness for $s>0$ is therefore no longer presented as new.
3. **Restated increment.** The Result, abstract, §1, §8 and the README now name only the decomposition $\mu=sL+(1-s)\mu_a$ and the explicit bound $h_{\mathrm{KS}}(\mu)\ge(1+s)/2$ as new. This bound is linear in the singular Hecke mass, equals 1 at $s=1$, and gives nothing at $s=0$. We also note the conditional combination $h\ge(1+s)/2+(1-s)c$ under the public claims.
4. **Open status.** §9 and the README now say the following. The public claims would rule out equality in all dimensions. They show no peer review, and we did not check them. Our result does not depend on them or settle the problem. With our method alone, $s=0$ stays open. The equality statements in §§1 and 7 are marked as contrapositives that are vacuous if the claims hold.
5. **Checks.** `verify_all.py` and `verification_output.txt` are unchanged. `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py` exits 0 and matches the recorded output byte-for-byte (1250 bytes).
```
