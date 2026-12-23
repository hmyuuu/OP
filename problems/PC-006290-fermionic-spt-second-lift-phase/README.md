# PC-6290 · Second differences of four-dimensional fermionic responses

[Physics Commons PC-6290](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6290) · Submission #4458 · Revision 1 · **Partial result**

## What is proved

For a **normalized twisted bordism character with prescribed cellular coefficients**, [proof.md](proof.md) computes the sign over a two-complex, the square over a three-complex and the second difference under lift changes on any closed four-manifold. Normalization means the value on constant backgrounds is one. The two-cell coefficient must be $[n_2]$. Comparisons at equal $n_2$ additionally prescribe the relative three-cell functional by $[n'_3+n_3]$.

For lift shifts $x,y$ the second difference is $Z_{x+y}Z_0/(Z_xZ_y)=(-1)^{\int_M A^*[n_2]xy}$. The square on the third filtration pairs $Sq^1[n_2]+s_1[n_2]$ with the cycle of spin-circle parities. Section 3 constructs the defect over faces of arbitrary valence and extends its normal data and induced lift across bordisms.

**The lattice interpretation is conditional.** The microscopic lift, trace and gluing comparison remains open, including the antiunitary Klein-bottle product in §5. The results leave an absolute microscopic calibration and the full equivalence proof open.

## Prior results and independent checks

The introduction and §6 compare the established time-reversal and extra-involution examples with [Kapustin et al., §5.2](https://arxiv.org/pdf/1406.7329v2#page=10) and [Guo et al., Theorem 14 and (7.11)–(7.12)](https://arxiv.org/pdf/1812.11959v1#page=43). The introduction derives the ordinary-spin specializations from [Brumfiel and Morgan, §§3 and 6.1](https://arxiv.org/pdf/1803.08147v1#page=15). The general argument allows simultaneous orientation and fermionic extension twists.

In the common Majorana basis, [Ning et al., Fig. 8](https://arxiv.org/pdf/2512.25069v1#page=16) already put $124B$ before $024A$ on $0124$, reversing the relabeled final pair of [Eq. (37)](https://arxiv.org/pdf/2512.25069v1#page=13). The independent audit finds 24 mismatches among 64 untwisted decorations for the literal table. With the vacuum and four-face rule fixed, the loop test uniquely selects the example's order among the 64 reversal choices. It passes all 256 local symmetry and decoration inputs.

## Reproduction

Use Python 3.10 or later. The [verifier](verify_all.py) uses integer arithmetic and the standard library, runs on one thread and reads no data files. Run these commands in this directory. Each comparison should succeed silently.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -B -IS -W error verify_all.py | cmp - verification_output.txt
python3 -B -IS -W error verify_all.py | cmp - verification_output.txt
~~~

Each of these commands should exit nonzero.

~~~sh
python3 -B -IS -W error verify_all.py --negative-control
python3 -B -IS -W error verify_all.py --split-control
python3 -B -IS -O verify_all.py
python3 -B -IS -OO verify_all.py
~~~

The [transcript](verification_output.txt) includes both expected failures. The checks cover finite examples and identities. The relative construction and the character theorems are proved in the text. See the [verification log](log.md) and [issue and reply drafts](REVISION_NOTES.md).
