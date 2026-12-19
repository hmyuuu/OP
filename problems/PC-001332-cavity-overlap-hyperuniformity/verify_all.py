"""Exact auxiliary checks for PC-1332. Python 3 standard library only."""
import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"

from collections import defaultdict
from fractions import Fraction as F
from itertools import product


def require(condition, label):
    if not condition:
        raise ValueError(label)


def reject_bad_test(test, label):
    try:
        test()
    except ValueError as error:
        require(str(error) == label, "unexpected negative-control failure")
        print("Negative control rejected:", label)
        return
    raise RuntimeError("negative control passed: " + label)


def cavity_table(n, weights):
    # Boundary spins at 0 and n+1. The initial spin has weight 1 each.
    # Interior transitions and one closing transition are all counted.
    state = {(s, s, 0, -1): 1 for s in range(2)}
    for step in range(1, n + 2):
        nxt = defaultdict(int)
        for (left, prev, k, center), mass in state.items():
            for s in (0, 1):
                j = k + (s if step <= n else 0)
                x = s if step == (n + 1) // 2 else center
                nxt[left, s, j, x] += mass * weights[prev][s]
        state = nxt
    return state


def enumerate_table(n, weights):
    result = defaultdict(int)
    for path in product(range(2), repeat=n + 2):
        w = 1
        for a, b in zip(path, path[1:]):
            w *= weights[a][b]
        result[path[0], path[-1], sum(path[1:-1]), path[(n + 1) // 2]] += w
    return dict(result)


def cavity_metrics(n, weights):
    rows = cavity_table(n, weights)
    if n <= 7:
        require(rows == enumerate_table(n, weights), "direct path enumeration")
    norm = sum(rows.values())
    require(norm == 2 * sum(weights[0]) ** (n + 1), "path normalization")
    groups = [defaultdict(lambda: [0, 0]) for _ in range(2)]
    nn = xx = nx = n2 = 0
    for (a, b, k, x), w in rows.items():
        for group, key in zip(groups, [(a, b), (a, b, k)]):
            group[key][0] += w
            group[key][1] += w * x
        nn += w * k
        xx += w * x
        nx += w * k * x
        n2 += w * k * k
    p, mean_n = F(xx, norm), F(nn, norm)
    require(p == F(1, 2) and mean_n == n * p, "stationarity")
    cov = F(nx, norm) - p * mean_n
    var = F(n2, norm) - mean_n**2
    slope = cov / var
    linear = cov**2 / (p * var)
    qo, qn = (
        (sum(F(s * s, w) for w, s in table.values()) / norm - p**2) / p
        for table in groups
    )
    # Two independent replicas via their conditional means.
    residual = sum(
        F(w, norm) * (F(s, w) - p - slope * (k - mean_n)) ** 2
        for (_, _, k), (w, s) in groups[1].items()
    ) / p
    difference = sum(
        F(w, norm) * (F(s, w) - F(groups[0][a, b][1], groups[0][a, b][0])) ** 2
        for (a, b, k), (w, s) in groups[1].items()
    ) / p
    require(qn == linear + residual, "linear projection residual")
    require(qn == qo + difference, "open versus fixed count")
    # Independent two-point calculation using the second eigenvalue.
    lam = F(weights[0][0] - weights[0][1], sum(weights[0]))
    sigma2 = p * (1 - p)
    require(cov == sigma2 * (1 + 2 * sum(lam**h for h in range(1, n // 2 + 1))),
            "cell-count covariance")
    require(var == sigma2 * (n + 2 * sum((n - h) * lam**h for h in range(1, n))),
            "cavity variance")
    s0 = (1 - p) * (1 + lam) / (1 - lam)
    return s0, qo, qn, linear


def check_cavities():
    # Lattice analogues with unit cell volume. Only displays use floats.
    for n in (1, 3, 5, 7, 15, 31):
        s0, qo, qn, linear = cavity_metrics(n, ((1, 1), (1, 1)))
        require(s0 == F(1, 2) and qo == 0 and qn == linear == s0 / n,
                "independent Bernoulli exact equality")
    print("Independent Bernoulli: n Q_N = S(0) = 1/2, Q_open = 0 (six sizes).")
    print("Repulsive Markov chain: S(0) = 1/6; decimal displays only")
    print("  n       n Q_N        n P        n residual       n Q_open")
    for n in (3, 7, 15, 31, 63, 127, 255):
        s0, qo, qn, linear = cavity_metrics(n, ((1, 3), (3, 1)))
        require(s0 == F(1, 6) and qn > linear and qn > qo, "Markov bounds")
        print(f"{n:3}   {float(n*qn):.9f}  {float(n*linear):.9f}"
              f"  {float(n*(qn-linear)):.7e}  {float(n*qo):.7e}")
    require(abs(n * qn - s0) < F(1, 500), "finite-size tail check")
    reject_bad_test(lambda: require(qo >= linear, "assign count bound to open cavity"),
                    "assign count bound to open cavity")
    reject_bad_test(lambda: require(qn == linear, "erase all finite-size residuals"),
                    "erase all finite-size residuals")


def check_geometry():
    # All lengths are rational. Volumes in units of the d-dimensional unit ball.
    a, r = F(1, 4), F(2)
    lo, hi = F(9, 2), F(19, 4)
    center, probe = F(15, 8), F(1, 16)
    shift, cap = F(63, 32), F(1, 32)
    low_t, high_t = lo - center - probe, hi - center + probe
    require(2 * r < lo < hi < 2 * r + 1 < 6, "shell separation")
    require(a < center - probe and center + probe < r, "inside misses cell")
    require(lo - r > max(r, 1 + a) and lo - (r+1) > a, "outside misses cell")
    require(low_t > shift and high_t == F(47, 16), "exterior distance range")

    def contains(radius):
        require(shift + radius <= r and high_t - shift + radius <= 1,
                "oversized cap ball")

    contains(cap)
    print("Hard-sphere shell checks. Volumes are divided by omega_d.")
    for d in (1, 2, 3, 4):
        v, vol = a**d, r**d
        inner, outer = hi**d - lo**d, F(7)**d - F(6)**d
        u = (cap / r)**d
        jmin = 2 * probe**d * (v / vol)**2 * u
        jexact_bound = probe**d * (v / vol)**2 * ((1 - u)**(-2) - 1)
        require(jexact_bound >= jmin > 0, "negative interaction of two patterns")
        qmin = inner * jmin / (2 * v)
        require(outer - inner > 0 and inner > 0 and qmin > 0, "cooling signs")
        print(f"d={d}  H' leading / omega_d (-,+) = ({outer-inner}, {inner});"
              f"  |Q'| leading / (rho omega_d) >= {qmin}")
    reject_bad_test(lambda: contains(2 * cap), "oversized cap ball")


def determinant(matrix):
    rows = [list(row) for row in matrix]
    value = F(1)
    for j in range(len(rows)):
        pivot = next((i for i in range(j, len(rows)) if rows[i][j]), None)
        if pivot is None:
            return F(0)
        if pivot != j:
            rows[j], rows[pivot] = rows[pivot], rows[j]
            value *= -1
        value *= rows[j][j]
        for i in range(j + 1, len(rows)):
            q = rows[i][j] / rows[j][j]
            for k in range(j, len(rows)):
                rows[i][k] -= q * rows[j][k]
    return value


def check_pair_grid():
    # Exact one-dimensional limiting example in (20), with the row factors
    # beta_i divided out. The two orientations contribute equal integrals.
    radii = [F(2), F(17, 8)]
    separations = [F(19, 4), F(41, 8), F(6)]
    volume = F(1, 2)

    def entry(r, s):
        length = 2*r
        b = length + 1 - s
        if b <= 0:
            return F(0)
        require(s > length and r - b > volume/2 and s - r > 1 + volume/2,
                "one-dimensional cap hypotheses")
        j = 2 * volume**2 * (b/length**2 - (1/(length-b) - 1/length))
        require(j == -2 * volume**2 * b**2 / (length**2 * (length-b)) < 0,
                "one-dimensional cap integral")
        return -j/(2*volume)

    geom = [[entry(r, s) for s in separations] for r in radii] + [[F(1)]*3]
    dg = determinant(geom)
    require(dg == geom[0][0] * geom[1][1] > 0, "triangular geometry")
    rates = [F(1, 2), F(1, 3), F(1, 5)]  # exp(-beta_i)
    vand = [[x**power for power in (1, 2, 3)] for x in rates]
    dv = determinant(vand)
    x, y, z = rates
    require(dv == x*y*z*(y-x)*(z-x)*(z-y) != 0, "Boltzmann matrix")
    full = [[g*w for g in row for w in powers] for row in geom for powers in vand]
    require(determinant(full) == dg**3 * dv**3 != 0, "pair-only grid determinant")
    print("Pair grid: 1D, two radii, three temperatures, 9 x 9 limit full rank.")
    print("  det G =", dg, "and det(boltzmann powers) =", dv)
    duplicated = [row[:] for row in vand]
    duplicated[-1] = duplicated[0][:]
    reject_bad_test(lambda: require(determinant(duplicated) != 0,
                                    "duplicate temperature retains full rank"),
                    "duplicate temperature retains full rank")


def check_separated_products():
    # Independent-site limit of (14). D is a Bernoulli probe, M is a second
    # observable at the same site. Its mean distinguishes the three laws.
    means = (F(1, 4), F(1, 2), F(3, 4))
    p, chi = F(1, 2), F(1, 4)

    def law(i):
        result = []
        for x, m in product((0, 1), repeat=2):
            cond = means[i] + (x - p) / 4
            result.append((x, m, (cond if m else 1 - cond) / 2))
        return result

    def score(i, x, m):
        sub = [(d, w) for d, mark, w in law(i) if mark == m]
        mu = sum(d*w for d, w in sub) / sum(w for _, w in sub)
        return 2 * x * mu - mu**2

    def avg(i, fn):
        return sum(w * fn(x, m) for x, m, w in law(i))

    def column(i, target, last, copies):
        beta = F(i + 1)
        calc = lambda x, m: score(i, x, m)
        center = avg(i, calc)
        slope = avg(i, lambda x, m: calc(x, m)*(x-p)) / chi
        obs = lambda x, m: calc(x, m) - center - slope*(x-p)
        if last:
            factors = [lambda x, m: x-p, lambda x, m: (x-p)/2]
        else:
            fixed = avg(target, lambda x, m: score(target, x, m))
            factors = [lambda x, m: score(target, x, m) - fixed]
        for j in range(len(means)):
            if j != target:
                factors += [lambda x, m, j=j: (m-means[j]) /
                            (means[target]-means[j])] * copies
        # Sum the independent product law, retaining the two additive probes.
        # No use of (14) in this recursion. At the end the covariance and
        # third cumulant are computed from the additive probes directly.
        states = {(F(0), F(0)): F(1)}
        for fn in factors:
            new = defaultdict(F)
            for (d, b), weight in states.items():
                for x, m, prob in law(i):
                    new[d+x-p, b+obs(x, m)] += weight * prob * fn(x, m)
            states = new
        db = sum(b*w for (_, b), w in states.items())
        dk = sum((d*d - len(factors)*chi)*w for (d, _), w in states.items())
        answer = -beta * db / p, beta * dk / chi**2
        if copies == 3:
            if target != i:
                require(answer == (0, 0), "off-temperature cancellation")
            elif last:
                require(answer == (0, beta), "factor two in K and OZ response")
            else:
                expected = -beta * avg(i, lambda x, m: obs(x, m)**2) / p
                require(answer[0] == expected < 0, "fixed-density score response")
        return answer

    cols = []
    for j, last in product(range(3), (False, True)):
        cols.append([v for i in range(3) for v in column(i, j, last, 3)])
    det = determinant(cols)
    require(det != 0, "singular separated-factor Jacobian")
    print("Separated-product identity: 3 laws, 6 x 6 response determinant =", det)
    reject_bad_test(lambda: require(column(0, 1, False, 1) == (0, 0),
                                    "single selector cancels every response"),
                    "single selector cancels every response")


if __name__ == "__main__":
    check_cavities()
    check_geometry()
    check_separated_products()
    check_pair_grid()
    print("PASS: exact auxiliary checks and all negative controls.")
