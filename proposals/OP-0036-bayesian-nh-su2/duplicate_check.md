# Duplicate check for the fixed two-Bell Bayesian rotation problem

**Result on 2026-12-28 (Asia/Taipei) — zero matching problems found.** The target is exact Bayesian NH attainment for two parallel noisy rotations of two fixed Bell pairs. Both outputs encode one common vector uniformly distributed in the radius- $\pi/4$ ball, with depolarization probability $1/2$ and equal quadratic weights. A broader theorem deciding this instance would also count as overlap.

## Live Physics Commons catalogs

Both files were downloaded from the live website. Each count below is per problem, including the statement, metadata and sources. The two collections overlap and the counts should not be added.

| Export | Records searched | SHA-256 of response bytes |
|---|---:|---|
| [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 11,261 | `471883be58ae48c7329a4d5dea15717b94dc34294d2078cd4a5839d886ae473f` |
| [commons_contributions.json](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 1,187 | `672a5a54855c630932cce01ac2f3d4b8c71b08431d276e3ae6a688ce3d566e7f` |

The founding export reports `generated=2026-12-24T09:56:37Z`. The contributions export has no top-level generation timestamp. For each JSON object take `data["problems"]`, using its values when it is a dictionary. For each entry `x` apply `re.search(pattern, json.dumps(x, ensure_ascii=False).lower())` in Python 3. The following lines give exact regular expressions with the founding and contributions hit counts, respectively.

```text
 F   C   pattern
 0   0   10\.1103/p7vp-vyxf
 0   0   2607\.15398
 0   0   \bbia\b
 1   1   \bgagatsos\b
 0   0   10\.1587/transfun\.2023tap0014
 0   0   2302\.14223
14   4   \bsuzuki\b
 0   0   bayesian (nagaoka|nh)
 1   1   nagaoka.hayashi
 0   0   tensored bell
 0   0   rotation estimation
 0   0   depolari[sz]\w*.*su\(2\)|su\(2\).*depolari[sz]\w*
 6   0   bayes.*bell|bell.*bayes
14   1   bayes.*rotat|rotat.*bayes
 9   0   bayes.*(metrology|povm|channel estimation)|(metrology|povm|channel estimation).*bayes
```

The Gagatsos hits are both PC-090038 on Wigner–Husimi entropy. The Suzuki hits are unrelated topics including product formulas and condensed matter. The NH match in each catalog is PC-090531, a local unbiased estimation problem. The broad Bayesian matches cover topics such as illumination, optical loss, localization, phase estimation and astrophysical inference. The single contributions hit for the rotation combination is PC-090382 on MINFLUX pupil symmetry.

## GitHub issues in both states

The [repository issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) were searched with the GitHub connector. The unauthenticated REST request `GET https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=100&page=1` returned HTTP 403 for rate limiting. The check therefore used authenticated issue search covering `state=all` by querying without a state restriction and then separately for open and closed issues. No first-page sample was used as evidence of absence.

For every literal suffix `S` below the exact queries were `repo:OpenRSI-Foundation/physics-commons is:issue S`, `repo:OpenRSI-Foundation/physics-commons is:issue S is:open` and `repo:OpenRSI-Foundation/physics-commons is:issue S is:closed`. The connector limit was 100 per query. The largest result was 33. For each suffix the sorted issue numbers from the unrestricted query equaled the union of the two explicit states. In each row open hits appear first.

| Suffix S | Open | Closed | Issue numbers |
|---|---:|---:|---|
| `"Gagatsos"` | 0 | 4 | #826, #2086, #1209, #2194 |
| `"2607.15398"` | 0 | 0 | — |
| `"Bayesian Nagaoka"` | 0 | 0 | — |
| `"p7vp-vyxf"` | 0 | 0 | — |
| `"10.1103/p7vp-vyxf"` | 0 | 0 | — |
| `"Bia"` | 0 | 21 | #8717, #7497, #7000, #8331, #9562, #9485, #1719, #1921, #7001, #8418, #8649, #8607, #7109, #2781, #8858, #8510, #8057, #8857, #2789, #2078, #4061 |
| `"Nagaoka-Hayashi"` | 2 | 5 | #10787, #10748, #3778, #5344, #4722, #4341, #3523 |
| `"depolarization" "rotation"` | 1 | 2 | #10090, #4444, #9625 |
| `"depolarizing" "Bell"` | 0 | 8 | #3647, #4836, #1994, #2942, #3591, #3014, #1662, #3530 |
| `"SU(2)" "Bayesian"` | 0 | 2 | #8873, #4866 |
| `"Bayesian NH"` | 0 | 0 | — |
| `"2302.14223"` | 0 | 0 | — |
| `"10.1587/transfun.2023TAP0014"` | 0 | 0 | — |
| `"Suzuki" "Nagaoka"` | 1 | 1 | #10787, #3778 |
| `"Suzuki"` | 3 | 30 | #9514, #9824, #10787, #1456, #4285, #1660, #579, #5230, #3778, #1770, #6710, #4335, #9, #9204, #2967, #5449, #5393, #832, #3072, #3285, #1924, #8366, #3047, #3822, #3097, #6085, #3219, #6165, #2046, #3069, #3023, #6444, #4866 |
| `"rotation estimation"` | 0 | 0 | — |
| `"tensored Bell"` | 0 | 0 | — |

### Closest results reviewed

- [#10787](https://github.com/OpenRSI-Foundation/physics-commons/issues/10787) asks for an extremal ratio of NH to Holevo bounds for four local qutrit parameters. The proposal concerns a single prior-averaged three-parameter experiment on a 16-dimensional state. There is no Holevo ratio.
- [#3778](https://github.com/OpenRSI-Foundation/physics-commons/issues/3778) (PC-090531), [#10748](https://github.com/OpenRSI-Foundation/physics-commons/issues/10748), [#5344](https://github.com/OpenRSI-Foundation/physics-commons/issues/5344) and [#4722](https://github.com/OpenRSI-Foundation/physics-commons/issues/4722) concern persistence of a local unbiased MI–NH gap under tensor powers. Their constraints involve tangents at a point. Here arbitrary estimators are allowed with an integrated loss, and the two copies share a continuous prior.
- [#3523](https://github.com/OpenRSI-Foundation/physics-commons/issues/3523) and [#4341](https://github.com/OpenRSI-Foundation/physics-commons/issues/4341) concern HSW decoding. The four Gagatsos matches concern PC-090038. The Bia matches are billiards and geometry. The depolarization, Bell and SU(2) searches returned unrelated channel, transport, physics and computation problems.

No matching issue or catalog statement was found. Indexing and new submissions may change results after the search. The separate literature check and its coverage limits are recorded in `sources.md`.

## Draft format

The requested legacy path `.github/ISSUE_TEMPLATE/new-problem.yml` returned 404. The repository README points to [submit-problem.yml](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml), retrieved with blob SHA `a53bbbec0db3f14e4cda497fbd47214b9852b8d1`. Its twelve labels match the brief. The draft uses their order and retains the four unchecked confirmations for the human proposer.
