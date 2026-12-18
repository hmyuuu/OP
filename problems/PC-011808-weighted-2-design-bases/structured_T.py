"""|T| for f = inclusion of the order-d subgroup H of F_q^* into (F_q, +), q prime (or q = p^2 via F_p[i]-type).
T = {(a-1)(u-x) : a in H, a != 1, u != x in H}. Prints |T| and |B|-1."""
import sys
def prime_case(d, q):
    g = next(g for g in range(2, q) if all(pow(g, (q - 1) // r, q) != 1 for r in set(fac(q - 1))))
    h = pow(g, (q - 1) // d, q)
    H = [pow(h, k, q) for k in range(d)]
    T = {((a - 1) * (u - x)) % q for a in H if a != 1 for u in H for x in H if u != x}
    return len(T), q - 1
def fac(n):
    out, p = [], 2
    while p * p <= n:
        while n % p == 0: out.append(p); n //= p
        p += 1
    if n > 1: out.append(n)
    return out
for d in [14, 20, 21]:
    for q in range(d + 1, 400):
        if len(fac(q)) == 1 and (q - 1) % d == 0:
            print(d, q, prime_case(d, q))
