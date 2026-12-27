# Evidence for PC-6218

The challenged text is in the public catalogue. The shorter [standalone problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-006218/) gives the experiment and its status but omits the `settled` array. All documents below were opened during the audit on 28 December 2026 in Taipei.

## Record and dates

- [Physics Commons catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) (`founding.json`). The downloaded object has `generated = 2026-12-24T09:56:37Z` and 11,261 problems. Filter `problems` by `no == 6218` or `id == "PC-006218"`. The first `settled` item describes a nanodumbbell, gives `~4 x 10^-28 N m / sqrt(Hz)` and compares it to a static torque. The card reports `checked = 2026-12-01`. It lists no separate freeze date. All scientific sources used for the correction appeared by January 2020.
- [Ahn et al., submission history](https://arxiv.org/abs/1908.03453) and [preprint PDF](https://arxiv.org/pdf/1908.03453) (`ahn-preprint.pdf`). The sole version was submitted 9 August 2019. Read the paragraph spanning the bottom right of p. 2 and the left column under Fig. 2 on p. 3. The 100 s resolution is about $`6\times10^{-28}\,\mathrm{N\,m}`$ and the spectral sensitivity is $`6\times10^{-27}\,\mathrm{N\,m\,Hz^{-1/2}}`$. Fig. 3c labels the nanosphere.
- [Ahn et al., journal PDF hosted by Purdue](https://engineering.purdue.edu/dpmanage/uploads/files/1.16.20%20Tongcang%20Li%20-%20Ultrasensitive%20torque%20detection%20with%20an%20optically%20levitated%20nanorotor.pdf#page=3) (`ahn-published.pdf`), *Ultrasensitive torque detection with an optically levitated nanorotor*, *Nature Nanotechnology* **15**, 89–93. [Crossref metadata](https://api.crossref.org/works/10.1038/s41565-019-0605-9) (`ahn-metadata.json`) gives 13 January 2020 online and February 2020 in print. PDF p. 3 below Eq. (3) gives the conversion for the authors' convention. The next paragraph identifies the silica nanosphere and 200 mHz drive. The right column reports a 100 s standard deviation of $`(4.2\pm1.2)\times10^{-28}\,\mathrm{N\,m}`$ and its corresponding sensitivity of $`(4.2\pm1.2)\times10^{-27}\,\mathrm{N\,m\,Hz^{-1/2}}`$. Fig. 3e gives a spectral average of $`4.3\times10^{-27}\,\mathrm{N\,m\,Hz^{-1/2}}`$. Fig. 2 compares two particle geometries.
- [Stickler et al., journal PDF](https://iopscience.iop.org/article/10.1088/1367-2630/aaece4/pdf), *Probing macroscopic quantum superpositions with nanorotors*, *New Journal of Physics* **20**, 122001, published 5 December 2018. See also the [version history](https://arxiv.org/abs/1803.01778) and [preprint PDF](https://arxiv.org/pdf/1803.01778#page=8) (`revival.pdf`), v2 dated 12 December 2018. Fig. 3 and the discussion on pp. 8–9 of the preprint express the perturbation in torque units. A calibrated comparison of sensitivities would require a bandwidth or a common observation protocol.

## Duplicate and form checks

The [issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/challenge-problem.yml) supplies the ten headings and dropdown text. The selected category covers a misquoted published experimental result. The evidence concerns the magnitude and dimensions of that result, with no claim of a later discovery.

Searched `OpenRSI-Foundation/physics-commons` across open and closed issues. The exact [problem number](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-6218%22), [number plus challenge tag](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-6218%22%20%22%5BChallenge%5D%22), padded ID and preprint ID returned no matching report. [Issue 2225](https://github.com/OpenRSI-Foundation/physics-commons/issues/2225) concerns librational cooling on PC-1208. Its maintainer correction covers different data and a different paper.

## Optional source replay

Save the five public files under the names above in one directory. `python3 -I -B verify_challenge.py --sources DIR` checks the record, publication metadata and PDF text using Poppler's `pdftotext`. Use the Purdue version for page numbering. Some mathematical symbols on p. 3 have damaged text extraction. The 100 s torque was read from the rendered page and checked in reverse from the spectral value. The verifier uses the intact spectral text. Source files are external to this six-file package.

| Input | SHA-256 of audited bytes |
| --- | --- |
| `founding.json` | `4009342c5b0915be77fddf209069291ded6169006e39839b1520ae0ee296f35e` |
| `ahn-preprint.pdf` | `276b5fd18c9b2be8f3a219a75096d5dc3efff8ea4a5597a8eb01ecdf47aac1ab` |
| `ahn-published.pdf` | `130123e84ccf64aeabca0d59c3b039733cef39377f7a1cb53e61408f520cfa0e` |
| `revival.pdf` | `56f5d1fe38b1ea6ae633f06f9a6d378bb7b334ffabc7fc67af28f4d1d309e7af` |

For later catalogue snapshots the verifier checks the exact UTF-8 text of the disputed entry and its URL, so unrelated additions to the collection do not affect the check.
