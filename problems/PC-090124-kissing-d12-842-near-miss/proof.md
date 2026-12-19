# PC-90124 — A closer 842-point code in dimension 12

## Result

Let $X$ consist of the 842 rows of [candidate842.txt](candidate842.txt) divided by their Euclidean norms. Interpret each coordinate in the file as an exact decimal rational. For a list $Z$ of unit vectors write $c(Z)=\max_{i<j} z_i^Tz_j$. Then

$$
0.500899960640623805<c(X)<0.500899960640623806.
$$

This improves the near miss specified in PC-90124. It also improves the newer code $K$ credited to Chance Kremer in the live table checked on 19 December 2026. The decrease from $K$ is **greater than 0.000000008683423517**. The remaining gap above $1/2$ is about $0.000899961$. This leaves the existence of an 842-point kissing arrangement unresolved.

| Unit directions | Maximum cosine, strict upper bound | Pairs above $1/2$ | One maximizing pair, rows numbered from 1 |
|---|---:|---:|---:|
| $K$ from [kremer842.txt](kremer842.txt) | 0.500899969324047324 | 10,920 | 249 and 570 |
| $X$ from [candidate842.txt](candidate842.txt) | 0.500899960640623806 | 10,736 | 213 and 485 |

Two additional restrictions on improving these codes admit exact certificates.

* **Common affine maps.** Apply any one real affine map to all the unit vectors and normalize each nonzero image, requiring that all 842 images be nonzero. Starting from $K$, the resulting maximum cosine is always greater than $0.500899969324$. Starting from $X$, it is always greater than $0.500899960640623$. Thus even the best possible affine improvement of $X$ is less than $10^{-15}$.
* **Independent movements.** Match any hypothetical 842-point kissing arrangement of unit vectors to either reference code in any order and orientation. The root-mean-square Euclidean distance of matched pairs must exceed $0.011$. The maximum distance must exceed $0.029795$ for $X$ and $0.02969$ for $K$. For either reference, at least 2 distances must exceed $0.0168$, at least 3 must exceed $0.0109$, and at least 11 must exceed $0.00246$.

These are restrictions around two explicit codes. They leave open configurations elsewhere on the sphere.

## 1. Construction and direct verification

The input for the search was Kremer's [842-point coordinate file](https://spherical-codes.org/coordinates/12/842) from the [dimension 12 table](https://spherical-codes.org/#12-842) maintained by Henry Cohn. The dataset is archived as [Table of spherical codes, MIT](https://dspace.mit.edu/handle/1721.1/153543). The online entry can change. The supplied copy has SHA-256 digest `19492d1fe46c62f694ed719ed386d05e47c1623138aae0d659ab04ecd7e89ccf`. The attached problem listed Martin Lanter's earlier $0.500899969704$ benchmark. The original 841-point construction and an earlier 842-point attempt are described by [Takhanov, Assylbekov and Yun, §III and §III-A](https://arxiv.org/html/2606.18984v2#S3).

The coordinate file specifies the entire construction. For the numerical search, write $g_{ij}=x_i^T x_j$. The numerical search used the first-order model

$$
g_{ij}+(x_j-g_{ij}x_i)^T h_i+(x_i-g_{ij}x_j)^T h_j
$$

for the cosine after normalizing $x_i+h_i$ and $x_j+h_j$. It minimized a common bound on these expressions with a quadratic penalty on the steps. Many nearly tight pairs were treated as equalities. The search added violated constraints, adjusted step costs according to the weights on incident pairs, and corrected the linearization after normalization. Some runs used momentum and extrapolation from earlier configurations. A final correction equalized the heavily constrained pairs numerically. A separate search adjusted the 33 points outside the support of `stress.txt` to reduce the number of violations of $1/2$. The certificate below verifies the resulting file independently of these numerical choices.

**Proof of the score.** Clear denominators in each row by a positive multiplier and divide the integer entries by their positive gcd. This gives primitive integer vectors $v_i$. The verifier checks the dimensions, excludes zero vectors and checks that these representatives are distinct. Put $n_i=v_i^Tv_i$ and $d_{ij}=v_i^Tv_j$. For $t=a/b>0$ with $b>0$ the violation test is exactly

$$
d_{ij}>0 \quad\text{and}\quad b^2d_{ij}^2>a^2 n_i n_j.
$$

The sign test prevents negative inner products from becoming false violations. Among all positive inner products, cross multiplication compares the fractions $d_{ij}^2/(n_i n_j)$. Scanning all 354,061 unordered pairs of $X$ gives the reduced maximum

$$
c(X)^2=
\frac{1568129816061116046559985739574876268632337641120203828001798545601}
{6250000000000002236874665753050261576438906591208237622851598647910}.
$$

For a maximum $P/Q$ and $S=10^{18}$ the verifier computes $m=\lfloor\sqrt{\lfloor PS^2/Q\rfloor}\rfloor$ and checks $m^2Q<PS^2<(m+1)^2Q$. This proves the displayed interval for $X$. Repeating the scan for $K$ gives

$$
0.500899969324047323<c(K)<0.500899969324047324.
$$

Subtracting opposite endpoints proves the claimed strict improvement. This completes the direct proof of partial progress independently of the remaining certificates.

## 2. A sharp restriction on common affine maps

Fix either reference list $Z$ and put $a_i=(z_i,1)\in\mathbb R^{13}$. Every real affine image of $z_i$ can be written as $T a_i$ for one matrix $T$. For a positive target $\gamma$ and positive integer pair weights $w_{ij}$ define

$$
M=\sum_{i<j} w_{ij}\big[a_i a_j^T+a_j a_i^T
-\gamma(a_i a_i^T+a_j a_j^T)\big],
$$

with unlisted weights zero. If all normalized images had cosine at most $\gamma$, then, writing $b_i=T a_i$,

$$
2 b_i^T b_j\le 2\gamma\|b_i\|\|b_j\|
\le \gamma(\|b_i\|^2+\|b_j\|^2).
$$

Consequently $\mathrm{tr}(TMT^T)\le0$. But $M\succ0$ makes this trace strictly positive for every $T\ne0$. This contradiction also covers singular maps with all images nonzero.

| Reference | $\gamma$ | File of 90 triples $(i,j,w_{ij})$ |
|---|---:|---|
| $K$ | 0.500899969324 | [affine_source.txt](affine_source.txt) |
| $X$ | 0.500899960640623 | [affine_candidate.txt](affine_candidate.txt) |

To certify positive definiteness despite the square roots in $z_i$, take $D=10^{30}$ and truncate each unit coordinate toward zero on the $1/D$ grid. For coordinate $v_{ik}$ the signed grid integer has magnitude $\mathrm{isqrt}(\lfloor D^2 v_{ik}^2/n_i\rfloor)$. Keep the last coordinate of $a_i$ equal to 1. Every entry changes by at most $1/D$, so every product changes by at most $2/D$. Since $0<\gamma<1$, the entrywise error in $M$ is bounded by $8\sum w_{ij}/D$. The symmetric error has operator norm at most 13 times that bound by the maximum absolute row sum. The verifier subtracts this last bound times the identity from the grid matrix, clears denominators, and proves the remainder positive definite by §4. The claim for the exact $M$ follows.

## 3. How far a kissing arrangement would have to move

Let $Z$ be either reference code and $Y$ any ordered list of 842 unit vectors. Write $e_i=y_i-z_i$. We use a symmetric matrix $W=(w_{ij})$ of nonnegative weights with zero diagonal, $s=\sum_{i<j}w_{ij}>0$, and $d_i=\sum_j w_{ij}$. Each of the two certificates supplies a positive diagonal $u$ for which $W+\mathrm{diag}(u)\succ0$. Choose nonnegative numbers $\lambda_i$ and set

$$
B=\frac{1}{s}\sum_{i<j} w_{ij}z_i^Tz_j,\qquad
r_i=\sum_j w_{ij}z_j-\lambda_i z_i.
$$

Unit lengths imply $z_i^T e_i=-\|e_i\|^2/2$. Positive definiteness, applied one coordinate at a time, gives $2\sum_{i<j}w_{ij}e_i^Te_j\ge-\sum_i u_i\|e_i\|^2$. Expanding the weighted average therefore gives

$$
c(Y)\ \ge\ \frac1s\sum_{i<j}w_{ij}y_i^Ty_j
\ \ge\ B+\frac1s\sum_i r_i^T e_i
-\frac1{2s}\sum_i(u_i+\lambda_i)\|e_i\|^2. \tag{1}
$$

**Maximum movement.** In [stress.txt](stress.txt) the first line contains $u$ and the rest give the nonzero upper triangle of $W$ as one-based triples. Set $\lambda_i=\lfloor0.50089996\,d_i\rfloor$. When $\max_i\|e_i\|\le t$, the weighted average in (1) is at least

$$
B-Lt-Ct^2,\qquad
L=\frac{\sum_i\|r_i\|}{s},\quad C=\frac{\sum_i(u_i+\lambda_i)}{2s}.
$$

At $t=0.029795$ for $X$, the lower bound is at least $0.500000020266703389$. At $t=0.02969$ for $K$, it is at least $0.500000215859434970$.

**Allowing exceptions.** Suppose at most $k$ rows move farther than $t$. Temporarily reset those rows to their original $z_i$. The preceding bound now applies. Delete all weighted pairs incident to the reset rows. Each deleted pair had at most one moved endpoint, so its cosine was at most $0.5009+t$, using §1 and Cauchy–Schwarz. Let $D_k$ be the sum of the $k$ largest $d_i$ divided by $s$. The sum of $w_{ij}(y_i^T y_j-1/2)$ over the remaining pairs, divided by the original $s$, is at least

$$
B-\tfrac12-Lt-Ct^2-D_k(0.0009+t).
$$

For both references the verifier finds this positive for $(k,t)=(1,0.0168),(2,0.0109),(10,0.00246)$. Some remaining pair thus violates $1/2$ in the actual $Y$.

**Combined movement.** In [rms.txt](rms.txt) the first line gives an integer $H$, followed by $u$ and the triples as before. Now $\lambda_i=H-u_i$. For $t=(\sum_i\|e_i\|^2)^{1/2}$, Cauchy–Schwarz gives the same bound $B-Lt-Ct^2$ with

$$
L=\frac{(\sum_i\|r_i\|^2)^{1/2}}{s},\qquad C=\frac{H}{2s}.
$$

At $t=0.32$ the lower bounds are at least $0.500004605973250827$ for $X$ and $0.500002914141119028$ for $K$. Thus a kissing arrangement must have root-mean-square movement greater than $0.32/\sqrt{842}>0.011$. All these arguments apply to every ordering and orthogonal image of $Y$ since neither operation changes its maximum cosine.

**Rounding bounds.** The §2 grid vectors have norm at most 1 and vector error less than $4/D$. Thus the grid value of $B$ minus $8/D$ is a safe lower bound. The error in each $r_i$ has norm at most $4(d_i+\lambda_i)/D$. The verifier adds this allowance to the grid residual norm, using integer square root plus one for an upper bound after scaling. It uses the same outward rounding for the combined norm.

## 4. Integer proof of positive definiteness

The function `positive` uses conservative Schur complements. At a positive pivot $p$ write the remaining block as $A$ and the off-diagonal column as $v$. The exact Schur complement is $A-vv^T/p$. The verifier subtracts $\lfloor v_i v_j/p\rfloor$ entrywise from $A$, then subtracts $m$ from the diagonal on the support of $v$, where $m$ is the size of that support.

Before the diagonal subtraction, the difference from the exact complement is a symmetric matrix supported on those $m$ indices, with entries in $[0,1)$. Its largest eigenvalue is at most $m$ by the row-sum bound. The integer matrix passed to the next step is therefore a lower bound in positive semidefinite order. Positive pivots through the last step prove the original matrix positive definite by backward induction. The code stores the updated upper triangle only. All four matrices pass. The indefinite matrix with diagonal 1 and off-diagonal 2 fails as expected.

## Reproduction and limits

Keep the six data files beside [verify_all.py](verify_all.py). The verifier needs only Python 3.9 or newer and its standard library. Run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 verify_all.py
```

The full output is in [verification_output.txt](verification_output.txt). As a failing control, the same target test at $0.500899960640624$ rejects $K$ with 8,096 violations. The new code fails the actual kissing test with 10,736 violations. Nothing in the weight certificates rules out an unrelated 842-point code, and no upper bound of 841 follows.

**STATUS: PARTIAL**
