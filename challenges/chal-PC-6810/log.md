# CHAL-0008 activity record

28 December 2026, Asia/Taipei. This is a redacted summary of public lookups and local computations, prepared for the draft. The session itself was not exported.

## Source checks

1. Read the supplied brief first. Restricted screening to quantum metrology, estimation and control. Excluded the six specified cards and the separate measurement and tomography topics. All computations used single-thread settings.
2. Used the GitHub connector to read the public challenge template, the index and the catalogue instructions. Screened titles, summaries and full statements for sensing, phase and channel estimation, thermometry, bounded coherent control, cooling, state preparation, pulse design and routing. The GitHub index and the site had different coverage, so the statement check used the site.
3. A public catalogue transfer timed out. The compressed retry ended early. Retrieved the remaining ranges, checked both overlaps byte for byte, and parsed the 60,999,640-byte document in memory. It contained 11,261 problems. No gated package or hidden test was used.
4. Checked candidate statements against the literature and issue histories. For example, the [PC-3840 correction](https://github.com/OpenRSI-Foundation/physics-commons/issues/7668) was already reflected on the card. For PC-6178, the [earlier outlook](https://arxiv.org/pdf/2402.07990) concerns routing broadly and the [bottleneck paper](https://arxiv.org/pdf/2505.16948) discusses the star case. That source distinction alone did not warrant a report. The [PC-90549 challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/5146) was already on file.
5. For PC-6810, read the statement, both cited PDFs, [solution #6984](https://github.com/OpenRSI-Foundation/physics-commons/issues/6984), its fixed-version proof, its numerical check and both issue comments. The solution distinguishes two control spaces. The statement still does not choose one. The published examples motivate both geometries. See [sources.md](sources.md) for the specific passages and dates.

## Quantitative checks

- Fixed the same contrast, damage convention, independent electrons, ideal unitaries, local operating point and loss model throughout. Varied only the availability of one empty spatial mode. The number of incident electrons is free under the specified damage-only budget.
- For equal transmission, conditional survival in the restricted model is phase-independent. The spectral width bound gives an upper bound on information per expected loss for every pass count. A uniform input attains it. The exact finite comparison picked 15 passes at transmission 9/10. A decreasing tail covers every larger count beyond the finite search.
- Designed the second protocol with real rotations that put an increasing fraction of the surviving amplitude into the symmetric pixel mode. The antisymmetric phase derivative then adds coherently. Two independent probes spend the same two damage budgets as one uniform probe. This construction avoids taking a long-storage limit.
- Ran `python3 -I -B verify_challenge.py`. Rational arithmetic gave an optimum of 46.325504721296 in the restricted model and an achieved value of 56.754800467733 with storage. A second calculation propagated complex amplitudes with the rotations fixed while varying the contrast and the common phase by steps of $10^{-5}$ and $10^{-6}$. Probability conservation, equal pixel damage, opposite port scores, zero common-phase slopes and both information values passed. The full output is in [verification_output.txt](verification_output.txt).
- Repeated the duplicate checks for open and closed issues. The only exact card hit was the accepted solution. No related challenge or statement fix appeared. This finding concerns the card's resource specification and leaves the credited result intact.

## Delivery

Prepared a local challenge draft and offline reproduction. The log omits private paths, credentials and unrelated search results. No issue, message or material was posted online. Contributor licensing and credit choices were left open.
