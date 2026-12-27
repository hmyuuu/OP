# Sources and open-status review

Checked on 28 December 2026, Asia/Taipei. I found the conjecture stated explicitly in a refereed article and found no subsequent proof or counterexample for all diagonal two-body spin Hamiltonians with a unique ground state.

## Published conjecture

Paolo Abiuso, Paolo Andrea Erdman, Michael Ronen, Frank Noé, Géraldine Haack and Martí Perarnau-Llobet, [Optimal thermometers with spin networks](https://doi.org/10.1088/2058-9565/ad37d3), *Quantum Science and Technology* **9**(3), 035008 (12 April 2024). The canonical published DOI is `10.1088/2058-9565/ad37d3`.

The [IOP article](https://iopscience.iop.org/article/10.1088/2058-9565/ad37d3), [Crossref record](https://api.crossref.org/works/10.1088/2058-9565/ad37d3) and journal PDF agree on the title, journal, article number and DOI. Crossref identifies the work as a journal article. IOP describes the journal’s [peer review process](https://publishingsupport.iopscience.iop.org/journals/quantum-science-technology/about-quantum-science-technology/). The journal PDF gives 26 March 2024 as the acceptance date. [arXiv:2211.01934v2](https://arxiv.org/abs/2211.01934v2) links to this published DOI.

### Evidence from the published PDF

I opened the [IOP PDF](https://iopscience.iop.org/article/10.1088/2058-9565/ad37d3/pdf#page=8) and the [journal copy at Freie Universität Berlin](https://refubium.fu-berlin.de/bitstream/handle/fub188/45379/Abiuso_2024_Quantum_Sci._Technol._9_035008.pdf?isAllowed=y&sequence=1#page=7). Pages below use the printed pagination.

> “We conjecture that $2^{N-1}+N-1$ is the maximal achievable degeneracy of the first excited level”

— Abiuso et al., printed p. 7, footnote 10, excerpt with mathematical typesetting normalized. The rest of that footnote restricts the claim to Eq. (3) with a unique ground state. This is a conjecture in a footnote. The separate heat-capacity conjecture at the start of Sec. 3.2 is outside the proposal.

| Printed location | What it establishes |
| --- | --- |
| p. 2, Eq. (3) | Diagonal fields and pairwise $`Z_iZ_j`$ terms on binary spins. The paper discusses off-diagonal terms separately in footnote 9. |
| p. 3, Eqs. (4)–(7) | The equilibrium Gibbs state has heat capacity $\beta^2\mathrm{Var}_\beta(H)$, and an energy measurement is optimal. |
| p. 6, Sec. 3.1, Eqs. (13)–(14) | The star has a central field $a$ and leaf contributions $`b(1+s_1)s_i`$. The central-up energies have a binomial multiplicity. |
| p. 7, Eqs. (15)–(17) and the paragraph following Eq. (17) | The central-down sector has energy $-a$. Choosing $a=b(N-3)$ with $`b>0`$ puts it exactly at the one-leaf excitation, while the ground state stays unique. |
| p. 7, footnote 10 | The upper bound is posed explicitly. Eqs. (18)–(19) concern heat capacity and do not supply this proof. |

## Thermometric significance

Youssef Aiache, Simone Cavazzoni, Abderrahim El Allati, Paolo Bordone and Matteo G. A. Paris, [From Spectral Structure to Sensing Limits in Quantum Thermometry](https://doi.org/10.3390/e28121377), *Entropy* **28**(12), 1377 (11 December 2026). The [published text, Eq. (113)](https://www.mdpi.com/1099-4300/28/12/1377) and the [arXiv record](https://arxiv.org/abs/2606.25933v2) identify the same article. The published equation relates low-temperature Fisher information to the first excited multiplicity for a fixed gapped probe with a unique ground state. The examples following it include a quantum walk with one state per network vertex. That construction does not furnish arbitrary diagonal two-body spectra on $N$ spins.

To see the limiting coefficient directly, shift the unique ground energy to zero. For a fixed finite spectrum the partition function is $1+g_1e^{-\Delta/T}+o(e^{-\Delta/T})$. The second energy moment is $g_1\Delta^2e^{-\Delta/T}+o(e^{-\Delta/T})$, and the squared mean is of lower order. The Gibbs probabilities have temperature score $(E-\langle E\rangle)/T^2$. Combining these facts yields the limit in the proposal. This is a per-probe limit with fixed gap, without an interchange of optimization and the limit in temperature.

## Forward citations and subsequent work

The [published DOI lookup](https://api.openalex.org/works/https://doi.org/10.1088/2058-9565/ad37d3?select=id,doi,title,cited_by_count) and the [preprint DOI lookup](https://api.openalex.org/works/https://doi.org/10.48550/arxiv.2211.01934?select=id,doi,title,cited_by_count) both resolved to OpenAlex `W4393200880`. The record displayed 38 citations. Its [citing-work query](https://api.openalex.org/works?filter=cites:W4393200880&per_page=100&select=id,doi,title,publication_date) returned 36 records in one page. I screened all 36 titles, including 8 dated 2024, 11 dated 2025 and 14 dated 2026. The other three were earlier. The count discrepancy and indexing lag limit any claim of completeness. The following are the closest checks by topic, in addition to Aiache et al.

- Mei Yu, H. Chau Nguyen and Stefan Nimmrichter, [Criticality-enhanced precision in phase thermometry](https://doi.org/10.1103/PhysRevResearch.6.043094), *Physical Review Research* **6**, 043094 (2024). The [abstract](https://arxiv.org/abs/2311.14578) studies a probe’s dephasing due to a two-dimensional spin lattice near criticality. Its sensitivity calculation does not bound the number of first excitations over pair Hamiltonians.
- Paolo Abiuso, Pavel Sekatski, John Calsamiglia and Martí Perarnau-Llobet, [Fundamental Limits of Metrology at Thermal Equilibrium](https://doi.org/10.1103/PhysRevLett.134.010801), *Physical Review Letters* **134**, 010801 (2025). The [abstract](https://arxiv.org/abs/2402.06582) optimizes information for a Hamiltonian-encoded parameter with free control terms. This leaves the diagonal multiplicity question untouched.
- Asghar Ullah, Özgür E. Müsteçaplıoğlu and Matteo G. A. Paris, [Configuration-dependent precision in magnetometry and thermometry using multiqubit quantum sensors](https://doi.org/10.1103/zn5v-rcgd), *Physical Review A* **113**, 012408 (2026). The [PDF, p. 1](https://sites.unimi.it/mgaparis/wp-content/PDF/ullah_configuration.pdf#page=1) specifies four qubits in selected transverse-field geometries. The discussion includes ground-state degeneracy.
- Jorge López González, Mohammad Mehboudi, Anna Sanpera and María García Díaz, [Quantum thermometry with k-local Hamiltonians](https://arxiv.org/abs/2611.18327v1), preprint submitted 13 November 2026. The [PDF, p. 6, Eqs. (22)–(24)](https://arxiv.org/pdf/2611.18327#page=6) gives a sector with multiplicity $2^n-2^{n-k+1}$ and a binomial ladder for the authors’ star family. At $k=2$ these recover the two sectors used here. Varying locality or optimizing heat capacity within these families does not bound coincidences in every two-body spectrum.

I also searched the web and full-text literature separately, including the following strings.

- `"maximal achievable degeneracy" "first excited level" Abiuso`
- `"first excited" "star model" thermometry Ising degeneracy thermometers spin networks two-body bound`
- `"first excited" "Abiuso" degeneracy spin networks conjecture 2026 star model thermal`
- `"degeneracy of the first excited" Ising "maximal" 2-local bound ground state thermometry conjecture -Abiuso`
- `"Quantum thermometry with k-local Hamiltonians" first excited thermometers 2026 proof optimality degeneracy new paper`
- `quadratic boolean polynomial one negative value number zeros at vertices hypercube nonnegative except origin`
- `"minimum cuts" negative edges "exponential" signed edge weights positive minimum cut graph how many maximum number`

The last two searches check alternative formulations. Subtracting the first excited energy leaves a quadratic function negative at exactly one vertex. Equivalently, after orienting spins toward the ground state, each field can be represented as a bond to a fixed reference spin. The excitation cost is then a cut weight with possibly signed edges. Bounds requiring every edge to be nonnegative cannot simply be applied.

## Research and verification log

Redacted record of the AI-assisted work on 28 December 2026. This log records actions and results, with local paths omitted.

1. Read the assigned brief and compared its headings with the repository’s [current submission form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml). The earlier template name in the brief returned 404. Both the requested title prefix and the twelve headings are retained.
2. Located the explicit conjecture, read both copies of the journal PDF, matched the publication metadata and checked citing work. Compared the closest catalog and GitHub records as documented in `duplicate_check.md`.
3. Derived the four-energy upper estimate and the triple constraint in the draft. These checks and the finite-size results are local work. The paper supplies the star construction and conjecture.
4. Used Python 3 standard library integer and rational arithmetic to enumerate stars and test boundary cases. For $2\le N\le6$ the triple constraints give an upper bound valid for arbitrary real coefficients. The search branches on including or excluding a flip set. Disjoint triples give a lower bound on the number of choices still required. Testing whether a cover of size $2^{N-1}-N$ exists and whether one fewer set suffices establishes the exact minimum at each of these sizes. The star attains each resulting bound on $g_1$.
5. Reproduce the recorded output with `python3 verify_proposal.py`. To test a proposed counterexample, run `python3 verify_proposal.py --witness` and supply one JSON object on standard input. For example, `{"h":[0,1,1],"J":[[1,2,1],[1,3,1]]}` gives a tie at six and was rejected with exit status 1. Use one-based pairs and exact integers or quoted fractions. The cost grows exponentially with spin count.
6. Kept the materials local. The proposed text includes the sole designated contributor and leaves personal licensing and credit choices for that contributor.
