# QEC Challenge (`unitaryfoundation/qldpc-challenge`) Results

Verified qLDPC codes, exact distance certificates, and distance revisions discovered and gated locally against [`unitaryfoundation/qldpc-challenge`](https://github.com/unitaryfoundation/qldpc-challenge) (live leaderboard: https://unitaryfoundation.github.io/qldpc-challenge/).

Every entry passed our full 13-check local CI-parity mirror (`pr-checks.yml` + `verify.yml`, including `verify/check_frontier.py --enforce`, `verify/verify_all.py`, `verify/check_certs.py`, `verify/check_prose.py`, and multi-seed `verify/gate_changed.py`) and 0-leak privacy audit before publishing.

## Verified Submissions

| Slug | Type | `[[n, k, d]]` | `w` / Tracks | Distance Status | Upstream PR | Status | Model / Harness | Package |
|---|---|---|---|---|---|---|---|---|
| `112-50-4` | CSS | `[[112,50,4]]` | w=7 / weight-8/unrestricted | exact | [#19040](https://github.com/unitaryfoundation/qldpc-challenge/pull/19040) | merged | GPT-6.3 Astra (Codex CLI) | [`112-50-4/`](./112-50-4/) |
| `126-56-4-b` | CSS | `[[126,56,4]]` | w=7 / weight-8/unrestricted | exact | [#19041](https://github.com/unitaryfoundation/qldpc-challenge/pull/19041) | merged | GPT-6.3 Astra (Codex CLI) | [`126-56-4-b/`](./126-56-4-b/) |
| `140-62-4` | CSS | `[[140,62,4]]` | w=7 / weight-8/unrestricted | exact | [#19042](https://github.com/unitaryfoundation/qldpc-challenge/pull/19042) | merged | GPT-6.3 Astra (Codex CLI) | [`140-62-4/`](./140-62-4/) |
| `210-72-6` | CSS | `[[210,72,6]]` | w=6 / weight-6/unrestricted | exact | [#19043](https://github.com/unitaryfoundation/qldpc-challenge/pull/19043) | merged | GPT-6.3 Astra (Codex CLI) | [`210-72-6/`](./210-72-6/) |
| `216-74-6` | CSS | `[[216,74,6]]` | w=6 / weight-6/unrestricted | exact | [#19044](https://github.com/unitaryfoundation/qldpc-challenge/pull/19044) | merged | GPT-6.3 Astra (Codex CLI) | [`216-74-6/`](./216-74-6/) |
| `209-73-5` | CSS | `[[209,73,5]]` | w=6 / weight-6/unrestricted | exact | [#19045](https://github.com/unitaryfoundation/qldpc-challenge/pull/19045) | merged | GPT-6.3 Astra (Codex CLI) | [`209-73-5/`](./209-73-5/) |
| `24-6-4-b` | CSS | `[[24,6,4]]` | w=6 / weight-6/local-2d-single | exact | [#19046](https://github.com/unitaryfoundation/qldpc-challenge/pull/19046) | merged | GPT-6.3 Astra (Codex CLI) | [`24-6-4-b/`](./24-6-4-b/) |
| `30-8-4-b` | CSS | `[[30,8,4]]` | w=6 / weight-6/local-2d-single | exact | [#19047](https://github.com/unitaryfoundation/qldpc-challenge/pull/19047) | merged | GPT-6.3 Astra (Codex CLI) | [`30-8-4-b/`](./30-8-4-b/) |
| `29-9-5-b` | stabilizer | `[[29,9,5]]` | w=8 / weight-8/unrestricted | exact | [#19048](https://github.com/unitaryfoundation/qldpc-challenge/pull/19048) | merged | GPT-6.3 Astra (Codex CLI) | [`29-9-5-b/`](./29-9-5-b/) |
| `31-10-5` | stabilizer | `[[31,10,5]]` | w=8 / weight-8/unrestricted | exact | [#19049](https://github.com/unitaryfoundation/qldpc-challenge/pull/19049) | merged | GPT-6.3 Astra (Codex CLI) | [`31-10-5/`](./31-10-5/) |
| `48-18-6-d` | stabilizer | `[[48,18,6]]` | w=10 / weight-9plus/unrestricted | exact | [#19050](https://github.com/unitaryfoundation/qldpc-challenge/pull/19050) | merged | GPT-6.3 Astra (Codex CLI) | [`48-18-6-d/`](./48-18-6-d/) |
| `170-34-8-b` | CSS | `[[170,34,8]]` | w=6 / weight-6/local-2d-bilayer | exact | [#19051](https://github.com/unitaryfoundation/qldpc-challenge/pull/19051) | merged | Claude Opus 5.6 (Claude Code) | [`170-34-8-b/`](./170-34-8-b/) |
| `160-32-8` | CSS | `[[160,32,8]]` | w=6 / weight-6/local-2d-bilayer | exact | [#19052](https://github.com/unitaryfoundation/qldpc-challenge/pull/19052) | merged | Claude Opus 5.6 (Claude Code) | [`160-32-8/`](./160-32-8/) |
| `153-19-9` | CSS | `[[153,19,9]]` | w=6 / weight-6/local-2d-bilayer | exact | [#19053](https://github.com/unitaryfoundation/qldpc-challenge/pull/19053) | merged | Claude Opus 5.6 (Claude Code) | [`153-19-9/`](./153-19-9/) |
| `36-8-8` | stabilizer | `[[36,8,8]]` | w=10 / weight-9plus/unrestricted | exact | [#19054](https://github.com/unitaryfoundation/qldpc-challenge/pull/19054) | merged | Claude Opus 5.6 (Claude Code) | [`36-8-8/`](./36-8-8/) |
| `50-8-10-c` | stabilizer | `[[50,8,10]]` | w=10 / weight-9plus/unrestricted | exact | [#19057](https://github.com/unitaryfoundation/qldpc-challenge/pull/19057) | merged | Claude Opus 5.6 (Claude Code) | [`50-8-10-c/`](./50-8-10-c/) |
| `32-10-4-b` | CSS | `[[32,10,4]]` | w=6 / weight-6/local-2d-single | exact | [#19058](https://github.com/unitaryfoundation/qldpc-challenge/pull/19058) | merged | GPT-6.3 Astra (Codex CLI) | [`32-10-4-b/`](./32-10-4-b/) |
| `52-13-6` | stabilizer | `[[52,13,6]]` | w=6 / weight-6/local-2d-single | exact | [#19065](https://github.com/unitaryfoundation/qldpc-challenge/pull/19065) | merged | Claude Opus 5.6 (Claude Code) | [`52-13-6/`](./52-13-6/) |
| `48-12-6-c` | stabilizer | `[[48,12,6]]` | w=6 / weight-6/local-2d-single | exact | [#19067](https://github.com/unitaryfoundation/qldpc-challenge/pull/19067) | merged | Claude Opus 5.6 (Claude Code) | [`48-12-6-c/`](./48-12-6-c/) |
| `44-3-8` | stabilizer | `[[44,3,8]]` | w=6 / weight-6/local-2d-single | exact | [#19068](https://github.com/unitaryfoundation/qldpc-challenge/pull/19068) | merged | Claude Opus 5.6 (Claude Code) | [`44-3-8/`](./44-3-8/) |
| `110-24-6` | CSS | `[[110,24,6]]` | w=6 / weight-6/local-2d-bilayer | exact | [#19069](https://github.com/unitaryfoundation/qldpc-challenge/pull/19069) | merged | GPT-6.3 Astra (Codex CLI) | [`110-24-6/`](./110-24-6/) |
| `119-27-6` | CSS | `[[119,27,6]]` | w=6 / weight-6/local-2d-bilayer | exact | [#19070](https://github.com/unitaryfoundation/qldpc-challenge/pull/19070) | merged | GPT-6.3 Astra (Codex CLI) | [`119-27-6/`](./119-27-6/) |
| `119-40-5` | CSS | `[[119,40,5]]` | w=6 / weight-6/local-2d-bilayer | exact | [#19071](https://github.com/unitaryfoundation/qldpc-challenge/pull/19071) | merged | GPT-6.3 Astra (Codex CLI) | [`119-40-5/`](./119-40-5/) |
| `139-30-5` | CSS | `[[139,30,5]]` | w=5 / weight-6/unrestricted | exact | [#19072](https://github.com/unitaryfoundation/qldpc-challenge/pull/19072) | merged | GPT-6.3 Astra (Codex CLI) | [`139-30-5/`](./139-30-5/) |
| `145-21-6` | CSS | `[[145,21,6]]` | w=5 / weight-6/unrestricted | exact | [#19073](https://github.com/unitaryfoundation/qldpc-challenge/pull/19073) | merged | GPT-6.3 Astra (Codex CLI) | [`145-21-6/`](./145-21-6/) |
| `146-23-6` | CSS | `[[146,23,6]]` | w=5 / weight-6/unrestricted | exact | [#19074](https://github.com/unitaryfoundation/qldpc-challenge/pull/19074) | merged | GPT-6.3 Astra (Codex CLI) | [`146-23-6/`](./146-23-6/) |
| `90-2-9` | CSS | `[[90,2,9]]` | w=4 / weight-4/local-2d-single | exact | [#19075](https://github.com/unitaryfoundation/qldpc-challenge/pull/19075) | merged | GPT-6.3 Astra (Codex CLI) | [`90-2-9/`](./90-2-9/) |
| `100-2-10-d` | CSS | `[[100,2,10]]` | w=4 / weight-4/local-2d-single | exact | [#19076](https://github.com/unitaryfoundation/qldpc-challenge/pull/19076) | merged | GPT-6.3 Astra (Codex CLI) | [`100-2-10-d/`](./100-2-10-d/) |
| `132-2-11` | CSS | `[[132,2,11]]` | w=4 / weight-4/local-2d-single | exact | [#19077](https://github.com/unitaryfoundation/qldpc-challenge/pull/19077) | merged | GPT-6.3 Astra (Codex CLI) | [`132-2-11/`](./132-2-11/) |
| `185-62-6` | CSS | `[[185,62,6]]` | w=6 / weight-6/unrestricted | exact | [#19079](https://github.com/unitaryfoundation/qldpc-challenge/pull/19079) | merged | GPT-6.3 Astra (Codex CLI) | [`185-62-6/`](./185-62-6/) |
| `184-60-6` | CSS | `[[184,60,6]]` | w=6 / weight-6/unrestricted | exact | [#19080](https://github.com/unitaryfoundation/qldpc-challenge/pull/19080) | merged | GPT-6.3 Astra (Codex CLI) | [`184-60-6/`](./184-60-6/) |
| `183-59-6` | CSS | `[[183,59,6]]` | w=6 / weight-6/unrestricted | exact | [#19081](https://github.com/unitaryfoundation/qldpc-challenge/pull/19081) | merged | GPT-6.3 Astra (Codex CLI) | [`183-59-6/`](./183-59-6/) |
| `55-7-7` | stabilizer | `[[55,7,7]]` | w=6 / weight-6/unrestricted | exact | [#19082](https://github.com/unitaryfoundation/qldpc-challenge/pull/19082) | merged | GPT-6.3 Astra (Codex CLI) | [`55-7-7/`](./55-7-7/) |
| `59-6-9` | stabilizer | `[[59,6,9]]` | w=7 / weight-8/unrestricted | exact | [#19083](https://github.com/unitaryfoundation/qldpc-challenge/pull/19083) | merged | GPT-6.3 Astra (Codex CLI) | [`59-6-9/`](./59-6-9/) |
| `63-19-7-b` | stabilizer | `[[63,19,7]]` | w=8 / weight-8/unrestricted | exact | [#19084](https://github.com/unitaryfoundation/qldpc-challenge/pull/19084) | merged | GPT-6.3 Astra (Codex CLI) | [`63-19-7-b/`](./63-19-7-b/) |
| `126-3-8` | CSS | `[[126,3,8]]` | w=4 / weight-4/local-2d-bilayer | exact | [#19085](https://github.com/unitaryfoundation/qldpc-challenge/pull/19085) | merged | GPT-6.3 Astra (Codex CLI) | [`126-3-8/`](./126-3-8/) |
| `197-3-10` | CSS | `[[197,3,10]]` | w=4 / weight-4/local-2d-bilayer | exact | [#19086](https://github.com/unitaryfoundation/qldpc-challenge/pull/19086) | merged | GPT-6.3 Astra (Codex CLI) | [`197-3-10/`](./197-3-10/) |
| `284-3-12` | CSS | `[[284,3,12]]` | w=4 / weight-4/local-2d-bilayer | exact | [#19087](https://github.com/unitaryfoundation/qldpc-challenge/pull/19087) | merged | GPT-6.3 Astra (Codex CLI) | [`284-3-12/`](./284-3-12/) |
| `71-17-5` | CSS | `[[71,17,5]]` | w=6 / weight-6/local-2d-bilayer | exact | [#19088](https://github.com/unitaryfoundation/qldpc-challenge/pull/19088) | merged | GPT-6.3 Astra (Codex CLI) | [`71-17-5/`](./71-17-5/) |
| `87-21-5` | CSS | `[[87,21,5]]` | w=6 / weight-6/local-2d-bilayer | exact | [#19096](https://github.com/unitaryfoundation/qldpc-challenge/pull/19096) | merged | GPT-6.3 Astra (Codex CLI) | [`87-21-5/`](./87-21-5/) |
| `95-23-5` | CSS | `[[95,23,5]]` | w=6 / weight-6/local-2d-bilayer | exact | [#19102](https://github.com/unitaryfoundation/qldpc-challenge/pull/19102) | merged | GPT-6.3 Astra (Codex CLI) | [`95-23-5/`](./95-23-5/) |
| `34-4-5` | CSS | `[[34,4,5]]` | w=5 / weight-6/local-2d-single | exact | [#19103](https://github.com/unitaryfoundation/qldpc-challenge/pull/19103) | merged | GPT-6.3 Astra (Codex CLI) | [`34-4-5/`](./34-4-5/) |
| `35-12-4-b` | CSS | `[[35,12,4]]` | w=6 / weight-6/local-2d-single | exact | [#19104](https://github.com/unitaryfoundation/qldpc-challenge/pull/19104) | merged | GPT-6.3 Astra (Codex CLI) | [`35-12-4-b/`](./35-12-4-b/) |
| `128-50-5` | CSS | `[[128,50,5]]` | w=8 / weight-8/unrestricted | exact | [#19105](https://github.com/unitaryfoundation/qldpc-challenge/pull/19105) | merged | GPT-6.3 Astra (Codex CLI) | [`128-50-5/`](./128-50-5/) |
| `132-48-5` | CSS | `[[132,48,5]]` | w=7 / weight-8/unrestricted | exact | [#19106](https://github.com/unitaryfoundation/qldpc-challenge/pull/19106) | merged | GPT-6.3 Astra (Codex CLI) | [`132-48-5/`](./132-48-5/) |
| `159-62-5` | CSS | `[[159,62,5]]` | w=8 / weight-8/unrestricted | exact | [#19108](https://github.com/unitaryfoundation/qldpc-challenge/pull/19108) | merged | GPT-6.3 Astra (Codex CLI) | [`159-62-5/`](./159-62-5/) |
| `47-4-9` | stabilizer | `[[47,4,9]]` | w=6 / weight-6/unrestricted | exact | [#19109](https://github.com/unitaryfoundation/qldpc-challenge/pull/19109) | merged | GPT-6.3 Astra (Codex CLI) | [`47-4-9/`](./47-4-9/) |
| `29-7-5` | stabilizer | `[[29,7,5]]` | w=7 / weight-8/unrestricted | exact | [#19110](https://github.com/unitaryfoundation/qldpc-challenge/pull/19110) | merged | GPT-6.3 Astra (Codex CLI) | [`29-7-5/`](./29-7-5/) |
| `50-15-5` | stabilizer | `[[50,15,5]]` | w=7 / weight-8/unrestricted | exact | [#19111](https://github.com/unitaryfoundation/qldpc-challenge/pull/19111) | merged | GPT-6.3 Astra (Codex CLI) | [`50-15-5/`](./50-15-5/) |
| `175-48-6` | CSS | `[[175,48,6]]` | w=6 / weight-6/unrestricted | exact | [#19112](https://github.com/unitaryfoundation/qldpc-challenge/pull/19112) | merged | GPT-6.3 Astra (Codex CLI) | [`175-48-6/`](./175-48-6/) |
| `178-52-6` | CSS | `[[178,52,6]]` | w=6 / weight-6/unrestricted | exact | [#19113](https://github.com/unitaryfoundation/qldpc-challenge/pull/19113) | merged | GPT-6.3 Astra (Codex CLI) | [`178-52-6/`](./178-52-6/) |
| `180-55-6` | CSS | `[[180,55,6]]` | w=6 / weight-6/unrestricted | exact | [#19114](https://github.com/unitaryfoundation/qldpc-challenge/pull/19114) | merged | GPT-6.3 Astra (Codex CLI) | [`180-55-6/`](./180-55-6/) |
| `52-7-7` | stabilizer | `[[52,7,7]]` | w=6 / weight-6/unrestricted | exact | [#19115](https://github.com/unitaryfoundation/qldpc-challenge/pull/19115) | merged | GPT-6.3 Astra (Codex CLI) | [`52-7-7/`](./52-7-7/) |
| `57-6-9` | stabilizer | `[[57,6,9]]` | w=7 / weight-8/unrestricted | exact | [#19116](https://github.com/unitaryfoundation/qldpc-challenge/pull/19116) | merged | GPT-6.3 Astra (Codex CLI) | [`57-6-9/`](./57-6-9/) |
| `63-17-5` | stabilizer | `[[63,17,5]]` | w=6 / weight-6/unrestricted | exact | [#19117](https://github.com/unitaryfoundation/qldpc-challenge/pull/19117) | merged | GPT-6.3 Astra (Codex CLI) | [`63-17-5/`](./63-17-5/) |
| `70-3-6` | CSS | `[[70,3,6]]` | w=4 / weight-4/local-2d-single | exact | [#19118](https://github.com/unitaryfoundation/qldpc-challenge/pull/19118) | merged | GPT-6.3 Astra (Codex CLI) | [`70-3-6/`](./70-3-6/) |
| `125-3-8` | CSS | `[[125,3,8]]` | w=4 / weight-4/local-2d-single | exact | [#19120](https://github.com/unitaryfoundation/qldpc-challenge/pull/19120) | merged | GPT-6.3 Astra (Codex CLI) | [`125-3-8/`](./125-3-8/) |
| `196-3-10` | CSS | `[[196,3,10]]` | w=4 / weight-4/local-2d-single | exact | [#19129](https://github.com/unitaryfoundation/qldpc-challenge/pull/19129) | merged | GPT-6.3 Astra (Codex CLI) | [`196-3-10/`](./196-3-10/) |
| `60-11-6` | CSS | `[[60,11,6]]` | w=6 / weight-6/local-2d-bilayer | exact | [#19132](https://github.com/unitaryfoundation/qldpc-challenge/pull/19132) | merged | GPT-6.3 Astra (Codex CLI) | [`60-11-6/`](./60-11-6/) |
| `112-27-6` | CSS | `[[112,27,6]]` | w=6 / weight-6/local-2d-bilayer | exact | [#19133](https://github.com/unitaryfoundation/qldpc-challenge/pull/19133) | merged | GPT-6.3 Astra (Codex CLI) | [`112-27-6/`](./112-27-6/) |
| `120-29-6` | CSS | `[[120,29,6]]` | w=6 / weight-6/local-2d-bilayer | exact | [#19134](https://github.com/unitaryfoundation/qldpc-challenge/pull/19134) | merged | GPT-6.3 Astra (Codex CLI) | [`120-29-6/`](./120-29-6/) |
| `87-25-6` | CSS | `[[87,25,6]]` | w=7 / weight-8/unrestricted | exact | [#19135](https://github.com/unitaryfoundation/qldpc-challenge/pull/19135) | merged | GPT-6.3 Astra (Codex CLI) | [`87-25-6/`](./87-25-6/) |
| `88-26-6` | CSS | `[[88,26,6]]` | w=7 / weight-8/unrestricted | exact | [#19136](https://github.com/unitaryfoundation/qldpc-challenge/pull/19136) | merged | GPT-6.3 Astra (Codex CLI) | [`88-26-6/`](./88-26-6/) |
| `89-27-6` | CSS | `[[89,27,6]]` | w=7 / weight-8/unrestricted | exact | [#19137](https://github.com/unitaryfoundation/qldpc-challenge/pull/19137) | merged | GPT-6.3 Astra (Codex CLI) | [`89-27-6/`](./89-27-6/) |
| `44-14-5` | stabilizer | `[[44,14,5]]` | w=7 / weight-8/unrestricted | exact | [#19138](https://github.com/unitaryfoundation/qldpc-challenge/pull/19138) | merged | GPT-6.3 Astra (codex) | [`44-14-5/`](./44-14-5/) |
| `52-16-5` | stabilizer | `[[52,16,5]]` | w=7 / weight-8/unrestricted | exact | [#19154](https://github.com/unitaryfoundation/qldpc-challenge/pull/19154) | merged | GPT-6.3 Astra (codex) | [`52-16-5/`](./52-16-5/) |
| `72-19-6` | stabilizer | `[[72,19,6]]` | w=6 / weight-6/unrestricted | exact | [#19156](https://github.com/unitaryfoundation/qldpc-challenge/pull/19156) | merged | GPT-6.3 Astra (codex) | [`72-19-6/`](./72-19-6/) |
| `42-4-6` | CSS | `[[42,4,6]]` | w=5 / weight-6/local-2d-single | exact | [#19157](https://github.com/unitaryfoundation/qldpc-challenge/pull/19157) | merged | GPT-6.3 Astra (codex) | [`42-4-6/`](./42-4-6/) |
| `53-5-5` | CSS | `[[53,5,5]]` | w=5 / weight-6/local-2d-single | exact | [#19158](https://github.com/unitaryfoundation/qldpc-challenge/pull/19158) | merged | GPT-6.3 Astra (codex) | [`53-5-5/`](./53-5-5/) |
| `110-22-7` | CSS | `[[110,22,7]]` | w=6 / weight-6/unrestricted | exact | [#19159](https://github.com/unitaryfoundation/qldpc-challenge/pull/19159) | merged | GPT-6.3 Astra (codex) | [`110-22-7/`](./110-22-7/) |
| `130-26-8` | CSS | `[[130,26,8]]` | w=6 / weight-6/unrestricted | exact | [#19161](https://github.com/unitaryfoundation/qldpc-challenge/pull/19161) | merged | GPT-6.3 Astra (codex) | [`130-26-8/`](./130-26-8/) |
| `140-28-8` | CSS | `[[140,28,8]]` | w=6 / weight-6/unrestricted | exact | [#19162](https://github.com/unitaryfoundation/qldpc-challenge/pull/19162) | merged | GPT-6.3 Astra (codex) | [`140-28-8/`](./140-28-8/) |
| `90-5-6` | stabilizer | `[[90,5,6]]` | w=4 / weight-4/local-2d-bilayer | exact | [#19163](https://github.com/unitaryfoundation/qldpc-challenge/pull/19163) | merged | GPT-6.3 Astra (codex) | [`90-5-6/`](./90-5-6/) |
| `160-5-8` | stabilizer | `[[160,5,8]]` | w=4 / weight-4/local-2d-bilayer | exact | [#19164](https://github.com/unitaryfoundation/qldpc-challenge/pull/19164) | merged | GPT-6.3 Astra (codex) | [`160-5-8/`](./160-5-8/) |
| `188-5-8` | CSS | `[[188,5,8]]` | w=4 / weight-4/local-2d-bilayer | exact | [#19166](https://github.com/unitaryfoundation/qldpc-challenge/pull/19166) | merged | GPT-6.3 Astra (codex) | [`188-5-8/`](./188-5-8/) |
| `57-8-7` | stabilizer | `[[57,8,7]]` | w=6 / weight-6/unrestricted | exact | [#19167](https://github.com/unitaryfoundation/qldpc-challenge/pull/19167) | merged | GPT-6.3 Astra (codex) | [`57-8-7/`](./57-8-7/) |
| `75-21-6` | stabilizer | `[[75,21,6]]` | w=7 / weight-8/unrestricted | exact | [#19168](https://github.com/unitaryfoundation/qldpc-challenge/pull/19168) | merged | GPT-6.3 Astra (codex) | [`75-21-6/`](./75-21-6/) |
| `84-26-7` | stabilizer | `[[84,26,7]]` | w=8 / weight-8/unrestricted | exact | [#19169](https://github.com/unitaryfoundation/qldpc-challenge/pull/19169) | merged | GPT-6.3 Astra (codex) | [`84-26-7/`](./84-26-7/) |
| `95-23-8` | CSS | `[[95,23,8]]` | w=8 / weight-8/unrestricted | exact | [#19170](https://github.com/unitaryfoundation/qldpc-challenge/pull/19170) | merged | GPT-6.3 Astra (codex) | [`95-23-8/`](./95-23-8/) |
| `103-27-8` | CSS | `[[103,27,8]]` | w=8 / weight-8/unrestricted | exact | [#19171](https://github.com/unitaryfoundation/qldpc-challenge/pull/19171) | merged | GPT-6.3 Astra (codex) | [`103-27-8/`](./103-27-8/) |
| `127-37-8` | CSS | `[[127,37,8]]` | w=8 / weight-8/unrestricted | exact | [#19187](https://github.com/unitaryfoundation/qldpc-challenge/pull/19187) | merged | GPT-6.3 Astra (codex) | [`127-37-8/`](./127-37-8/) |
| `87-8-9` | CSS | `[[87,8,9]]` | w=6 / weight-6/local-2d-bilayer | exact | [#19203](https://github.com/unitaryfoundation/qldpc-challenge/pull/19203) | merged | GPT-6.3 Astra (codex) | [`87-8-9/`](./87-8-9/) |
| `120-10-10` | CSS | `[[120,10,10]]` | w=6 / weight-6/local-2d-bilayer | exact | [#19220](https://github.com/unitaryfoundation/qldpc-challenge/pull/19220) | merged | GPT-6.3 Astra (codex) | [`120-10-10/`](./120-10-10/) |
| `180-36-8-b` | CSS | `[[180,36,8]]` | w=6 / weight-6/unrestricted | exact | [#19232](https://github.com/unitaryfoundation/qldpc-challenge/pull/19232) | merged | GPT-6.3 Astra (codex) | [`180-36-8-b/`](./180-36-8-b/) |
| `200-40-8` | CSS | `[[200,40,8]]` | w=6 / weight-6/unrestricted | exact | [#19233](https://github.com/unitaryfoundation/qldpc-challenge/pull/19233) | merged | GPT-6.3 Astra (codex) | [`200-40-8/`](./200-40-8/) |
| `210-42-8` | CSS | `[[210,42,8]]` | w=6 / weight-6/unrestricted | exact | [#19234](https://github.com/unitaryfoundation/qldpc-challenge/pull/19234) | merged | GPT-6.3 Astra (codex) | [`210-42-8/`](./210-42-8/) |
| `86-2-9` | CSS | `[[86,2,9]]` | w=4 / weight-4/local-2d-single | exact | [#19235](https://github.com/unitaryfoundation/qldpc-challenge/pull/19235) | merged | GPT-6.3 Astra (codex) | [`86-2-9/`](./86-2-9/) |
| `124-2-11` | CSS | `[[124,2,11]]` | w=4 / weight-4/local-2d-single | exact | [#19236](https://github.com/unitaryfoundation/qldpc-challenge/pull/19236) | merged | GPT-6.3 Astra (codex) | [`124-2-11/`](./124-2-11/) |
| `144-2-12-c` | CSS | `[[144,2,12]]` | w=4 / weight-4/local-2d-single | exact | [#19237](https://github.com/unitaryfoundation/qldpc-challenge/pull/19237) | merged | GPT-6.3 Astra (codex) | [`144-2-12-c/`](./144-2-12-c/) |
| `66-23-6` | stabilizer | `[[66,23,6]]` | w=8 / weight-8/unrestricted | exact | [#19239](https://github.com/unitaryfoundation/qldpc-challenge/pull/19239) | merged | GPT-6.3 Astra (codex) | [`66-23-6/`](./66-23-6/) |
| `76-20-6` | stabilizer | `[[76,20,6]]` | w=6 / weight-6/unrestricted | exact | [#19241](https://github.com/unitaryfoundation/qldpc-challenge/pull/19241) | merged | GPT-6.3 Astra (codex) | [`76-20-6/`](./76-20-6/) |
| `80-21-6` | stabilizer | `[[80,21,6]]` | w=6 / weight-6/unrestricted | exact | [#19242](https://github.com/unitaryfoundation/qldpc-challenge/pull/19242) | merged | GPT-6.3 Astra (codex) | [`80-21-6/`](./80-21-6/) |
| `176-44-9` | CSS | `[[176,44,9]]` | w=7 / weight-8/unrestricted | exact | [#19243](https://github.com/unitaryfoundation/qldpc-challenge/pull/19243) | merged | GPT-6.3 Astra (codex) | [`176-44-9/`](./176-44-9/) |
| `204-68-8` | CSS | `[[204,68,8]]` | w=8 / weight-8/unrestricted | exact | [#19244](https://github.com/unitaryfoundation/qldpc-challenge/pull/19244) | open | GPT-6.3 Astra (codex) | [`204-68-8/`](./204-68-8/) |
| `61-1-9` | CSS | `[[61,1,9]]` | w=6 / weight-6/local-2d-single | exact | [#19245](https://github.com/unitaryfoundation/qldpc-challenge/pull/19245) | open | GPT-6.3 Astra (codex) | [`61-1-9/`](./61-1-9/) |
| `72-4-8` | CSS | `[[72,4,8]]` | w=6 / weight-6/local-2d-single | exact | [#19246](https://github.com/unitaryfoundation/qldpc-challenge/pull/19246) | open | GPT-6.3 Astra (codex) | [`72-4-8/`](./72-4-8/) |
| `72-6-6-b` | CSS | `[[72,6,6]]` | w=6 / weight-6/local-2d-single | exact | [#19248](https://github.com/unitaryfoundation/qldpc-challenge/pull/19248) | open | GPT-6.3 Astra (codex) | [`72-6-6-b/`](./72-6-6-b/) |
| `179-53-6` | CSS | `[[179,53,6]]` | w=6 / weight-6/local-2d-bilayer | exact | [#19252](https://github.com/unitaryfoundation/qldpc-challenge/pull/19252) | open | GPT-6.3 Astra (codex) | [`179-53-6/`](./179-53-6/) |
| `181-56-6` | CSS | `[[181,56,6]]` | w=6 / weight-6/local-2d-bilayer | exact | [#19255](https://github.com/unitaryfoundation/qldpc-challenge/pull/19255) | open | GPT-6.3 Astra (codex) | [`181-56-6/`](./181-56-6/) |
| `182-58-6` | CSS | `[[182,58,6]]` | w=6 / weight-6/local-2d-bilayer | exact | [#19262](https://github.com/unitaryfoundation/qldpc-challenge/pull/19262) | open | GPT-6.3 Astra (codex) | [`182-58-6/`](./182-58-6/) |
| `180-20-12` | CSS | `[[180,20,12]]` | w=6 / weight-6/unrestricted | exact | [#19265](https://github.com/unitaryfoundation/qldpc-challenge/pull/19265) | open | GPT-6.3 Astra (codex) | [`180-20-12/`](./180-20-12/) |
| `198-22-12` | CSS | `[[198,22,12]]` | w=6 / weight-6/unrestricted | exact | [#19266](https://github.com/unitaryfoundation/qldpc-challenge/pull/19266) | open | GPT-6.3 Astra (codex) | [`198-22-12/`](./198-22-12/) |
| `177-9-6` | CSS | `[[177,9,6]]` | w=4 / weight-4/local-2d-bilayer | exact | [#19267](https://github.com/unitaryfoundation/qldpc-challenge/pull/19267) | open | GPT-6.3 Astra (codex) | [`177-9-6/`](./177-9-6/) |

## Contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu
