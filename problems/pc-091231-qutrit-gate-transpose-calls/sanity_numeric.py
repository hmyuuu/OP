"""Floating-point cross-check (NOT part of the proof): builds the actual U(d) irreps and
intertwiners, compares the swap matrices with Lemma 3, and tests the Gram identities of
Theorem 3 for the exact (n)-call transposition weights at random unitaries.  Needs numpy, scipy."""
import json, sys, numpy as np
from fractions import Fraction as Q
from scipy.linalg import expm
import verify_all as v
def main(d, n, nm):
    rng = np.random.default_rng(1); I = np.eye
    Eij = lambda i, j: np.outer(I(d)[i], I(d)[j])
    vec = [[Eij(i, j) for j in range(d)] for i in range(d)]
    REP, CG = {}, {}
    def tens(l): g = rep(l); return [[np.kron(vec[i][j], I(len(g[0][0]))) + np.kron(I(d), g[i][j]) for j in range(d)] for i in range(d)]
    def hw(T, w):          # highest weight vector of weight w
        N = len(T[0][0]); A = np.vstack([T[i][i] - w[i] * I(N) for i in range(d)] + [T[i][i + 1] for i in range(d - 1)])
        s = np.linalg.eigh(A.T @ A); assert s[0][0] < 1e-9 and (N == 1 or s[0][1] > 1e-6); return s[1][:, 0]
    def span(Ts, xs, D):   # Gram-Schmidt on the first module, carrying the same combinations in the others
        B, q = [xs], [xs]
        while len(B) < D:
            ys = q.pop(0)
            for i in range(d - 1):
                z = [T[i + 1][i] @ y for T, y in zip(Ts, ys)]
                for _ in range(2):
                    for b in B:
                        c = b[0] @ z[0]; z = [u - c * w for u, w in zip(z, b)]
                nz = np.linalg.norm(z[0])
                if nz > 1e-6: z = [u / nz for u in z]; B.append(z); q.append(z)
                if len(B) == D: break
        return [np.array([b[k] for b in B]).T for k in range(len(Ts))]
    def rep(l):
        if l in REP: return REP[l]
        k = l[-1]
        if all(x == k for x in l): REP[l] = [[np.array([[k * (i == j)]], float) for j in range(d)] for i in range(d)]; return REP[l]
        if k != 0: g = rep(tuple(x - k for x in l)); REP[l] = [[g[i][j] + k * (i == j) * I(len(g[0][0])) for j in range(d)] for i in range(d)]; return REP[l]
        i = max(i for i in range(d) if l[i] > 0); p = tuple(x - (j == i) for j, x in enumerate(l)); T = tens(p)
        C, = span([T], [hw(T, l)], v.wdim(l)); REP[l] = [[C.T @ T[a][b] @ C for b in range(d)] for a in range(d)]; return REP[l]
    def cg(m, l):          # isometric intertwiner W_m -> V (x) W_l
        if (m, l) not in CG:
            g, T = rep(m), tens(l); K, K2 = span([g, T], [hw(g, m), hw(T, m)], v.wdim(m))
            C = K2 @ K.T; assert np.allclose(C.T @ C, I(len(K)), atol=1e-7); CG[m, l] = C
        return CG[m, l]
    def hop(l, r, ms):     # e_m as tensors [P, I, lam, rho], unit norm
        o = []
        for m in ms:
            a = cg(m, l).reshape(d, v.wdim(l), -1); b = cg(r, m).reshape(d, v.wdim(m), -1)
            o.append(np.einsum('plm,imr->pilr', a, b) / np.sqrt(v.wdim(r)))
        return o
    L, B = v.structure(d, n); cert = json.load(open('certificates.json'))[nm]
    U1, U2 = (np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))[0] for _ in range(2)); V = U1.conj().T @ U2
    e, X = np.linalg.eig(V); H = X @ np.diag(np.log(e)) @ np.linalg.inv(X)
    grp = lambda l: expm(sum(H[i, j] * rep(l)[i][j] for i in range(d) for j in range(d)))
    prev = np.eye(d); worst = 0; serr = 0
    for j in range(n):
        pre = np.zeros((d, d), complex); post = pre.copy()
        for (l, r), ms in B[j].items():
            es = hop(l, r, ms); S = np.array([[np.vdot(a, b.transpose(1, 0, 2, 3)) for b in es] for a in es])
            x = [float(Q(t)) for t in cert[j].get(v.key(l, r), ["0"] * (2 * len(ms) - 1))]
            if len(ms) == 2:
                a = [float(t) for t in v.s11_s22(l, ms)]; serr = max(serr, abs(S[0, 0] - a[0]), abs(S[1, 1] - a[1]), abs(S[0, 1] ** 2 - 1 + a[0] ** 2), abs(S[0, 1] - S[1, 0]))
                G = np.array([[x[0], 0], [0, x[1]]]); G[0, 1] = G[1, 0] = x[2] / (2 * S[0, 0] * S[0, 1])
            else: serr = max(serr, abs(abs(S[0, 0]) - 1)); G = np.array([[x[0]]])
            R = grp(l)
            for a in range(len(ms)):
                for b in range(len(ms)):
                    if G[a, b]:
                        y = np.einsum('kl,qilr->qikr', R, es[b]) * d * G[a, b]
                        pre += np.einsum('pikr,qikr->pq', es[a], y); post += np.einsum('pikr,ih,qhkr->pq', es[a], V, y)
        gram = lambda Z: U1.conj() @ Z @ U2.T
        worst = max(worst, abs(gram(pre) - prev).max()); prev = gram(post)
    a = v.run_primal(d, n, cert); c = 0
    for l in {p[0] for p in a}: c += float(sum(a.get((l, m), 0) for m in v.plus(l))) * np.trace(grp(l)) / v.wdim(l)
    fin = abs(prev - U1.conj() @ U2.T * c).max()
    print(f"d={d} n={n}: swap-matrix error {serr:.1e}; Gram mismatch between calls {worst:.1e}; final Gram vs U^T (x) c(U) {fin:.1e}")
    return max(serr, worst, fin) < 1e-8
if __name__ == "__main__":
    ok = main(3, 7, "primal_d3_n7"); print("OK" if ok else "MISMATCH"); sys.exit(not ok)
