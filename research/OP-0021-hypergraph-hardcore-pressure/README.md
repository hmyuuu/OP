# Hard-core pressure on regular hypergraphs

[Read the proposal](proposal.md) · [Check the sources](sources.md) · [Review the search and duplicate checks](log.md)

**Question.** Does the marked-site construction maximize the log partition function per site at every nonnegative fugacity? [Sarantis, Tetali and Zheng](https://arxiv.org/pdf/2609.17468#page=3) pose exactly this as Conjecture 1.2(ii). Fully occupying an edge is forbidden. Every proper subset of that edge is permitted by that constraint.

The [November 2026 theorem](https://arxiv.org/pdf/2611.15486#page=2) settles fugacity one. Away from one, the number of allowed configurations at each particle count affects the pressure. The question remains whether the same construction wins across the full range. A disproof can be certified by one finite hypergraph and one rational activity.

## Reproduce the checks

Use Python 3.10 or later from this directory. All checks run offline in a single process with the standard library. The recorded run used Python 3.14.7.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_all.py --package
```

[Recorded stdout](verification_output.txt) is the unedited output of that command. For a byte comparison, run the same command with `| diff - verification_output.txt`. The [verifier](verify_all.py) also runs by itself without `--package` or any other files. When the draft is beside the script, the verifier checks its headings, links, baseline expression, strict inequality and consent boxes. The extra option makes the draft required.

- Subset enumeration and an independent branching recurrence test 13 reference hypergraphs at six activities, including zero and nonintegral values.
- Exhaustion of the 75 labelled two-regular triple systems on six sites gives 45 equalities and 30 strict inequalities for all positive activities. The two possible coefficient lists differ only in the number of four-particle configurations, five versus three.
- Two disjoint copies test normalization. The complete triple system on four sites tests a size indivisible by the reference size. A 30-site example reverses the occupancy ordering while satisfying the pressure bound.
- Each negative control must fail for the stated reason. An unexpected acceptance or a rejection for the wrong reason makes the suite exit nonzero.

The finite checks validate the arithmetic and the witness test. A universal proof still requires expert review. The literature audit and live uniqueness searches are recorded separately in [the log](log.md).

## Test a proposed counterexample

Pass exactly one JSON object on standard input. The integer fields `n,r,d,a,b` specify site count, edge size, degree and the positive fugacity `a/b`. The array `edges` lists distinct, unordered sets of distinct integer site labels from 0 through `n-1`. No extra keys or supplied counts are accepted.

The example is the equality case $H_{3,2}$ at fugacity one. It should exit **1** with `REJECT: no strict pressure violation`.

```sh
python3 -I -B -S verify_all.py --witness <<'JSON'
{"n":6,"r":3,"d":2,"a":1,"b":1,"edges":[[0,2,3],[0,4,5],[1,2,3],[1,4,5]]}
JSON
```

Exit **0** in witness mode requires a strict violation. Exit **1** indicates invalid input or a failed claim. Exit **2** with `UNDECIDED` means the local computation exceeded a limit. The demonstration checker allows up to 36 sites, 1,024 edges, 1,000,000 input bytes, numerator and denominator at most $10^9$ each and 2,000,000 recursive calls. These implementation limits do not restrict the conjecture or what a larger independent certificate can show.

## Review before any public use

Nothing was posted. The issue text follows the [Physics Commons form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml). The contributor line is a placeholder. The proposer must supply their own identity and decide on publication, licensing and credit. All four boxes remain unchecked. The local log is a redacted work record, with no public materials link.
