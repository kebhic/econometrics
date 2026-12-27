# Modèles VAR, équations (1.1) à (1.13) : deux séries fabriquées, puis pétrole, monnaie et prix en Algérie par trimestre, et deux simulations, NumPy
import math
import numpy as np

g0 = 20270501
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n): v = np.array([[u01(), u01()] for _ in range((n + 1) // 2)]); a = np.sqrt(-2 * np.log(v[:, 0])); return np.concatenate([a * np.cos(2 * math.pi * v[:, 1]), a * np.sin(2 * math.pi * v[:, 1])])[:n]
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")
def empiler(Y, D, p, P): return np.column_stack([D[P:]] + [Y[P - i:len(Y) - i] for i in range(1, p + 1)])      # (1.7) : une ligne par date, à partir de P
def var(Y, D, p, P=None):                                            # moindres carrés, toutes les équations d'un coup (1.8)
    P = p if P is None else P; Z = empiler(Y, D, p, P); y = Y[P:]; I = np.linalg.inv(Z.T @ Z); B = I @ Z.T @ y; U = y - Z @ B; T, k = y.shape; d = D.shape[1]; S = U.T @ U / T; V = U.T @ U / (T - Z.shape[1])
    return dict(B=B, U=U, S=S, V=V, se=np.sqrt(np.outer(np.diag(I), np.diag(V))), A=[B[d + k * i:d + k * (i + 1)].T for i in range(p)], T=T, k=k, p=p, Z=Z)
def compagne(A): k, p = A[0].shape[0], len(A); F = np.zeros((k * p, k * p)); F[:k] = np.hstack(A); F[k:, :-k] = np.eye(k * (p - 1)); return F      # (1.3)
def rayon(A): return abs(np.linalg.eigvals(compagne(A))).max()
def reponses(A, H):                                                  # (1.6)
    k = A[0].shape[0]; R = [np.eye(k)]
    for h in range(1, H + 1): R.append(sum(A[i] @ R[h - 1 - i] for i in range(min(h, len(A)))))
    return R
def criteres(Y, D, P):                                               # (1.10) : même échantillon pour tous les ordres
    L = []
    for p in range(P + 1): m = var(Y, D, p, P); q = m["k"] * m["Z"].shape[1]; l = math.log(np.linalg.det(m["S"])); L.append((l + 2 * q / m["T"], l + math.log(m["T"]) * q / m["T"]))
    return np.array(L)
def hosking(m, H):                                                   # (1.11) : reste-t-il de la mémoire ?
    U, T = m["U"], m["T"]; C0 = np.linalg.inv(U.T @ U / T); return T * T * sum(np.trace(C.T @ C0 @ C @ C0) / (T - h) for h in range(1, H + 1) for C in [U[h:].T @ U[:-h] / T])
def prevoir(m, Y, D, H):                                             # (1.12) ; D contient les lignes futures
    d = D.shape[1]; Y = [*Y]
    for h in range(H): Y.append(np.concatenate([D[h]] + [Y[-1 - i] for i in range(m["p"])]) @ m["B"])
    return np.array(Y[-H:])

A = np.array([[0.5, 0.2], [0.1, 0.4]]); y = np.array([1.0, 0]); l = np.sort(np.linalg.eigvals(A).real); G = np.linalg.inv(np.eye(2) - A); sortir("main", dict(valeur_1=l[1], valeur_2=l[0]))      # deux séries fabriquées
for h in (1, 2, 3): y = A @ y; sortir(f"main_date{h}", dict(x=y[0], y=y[1]))
sortir("main_total", dict(xx=G[0, 0], xy=G[0, 1], yx=G[1, 0], yy=G[1, 1])); sortir("main", dict(instable=rayon([np.array([[0.9, 0.2], [0.2, 0.9]])])))

d = np.genfromtxt("../donnees/algerie_petrole.csv", delimiter=",", names=True); q = lambda x: x.reshape(-1, 3)
N = 100 * np.log(np.column_stack([q(d["brent"]).mean(axis=1), q(d["m2"])[:, 2], q(d["ipc"]).mean(axis=1)])); Y = np.diff(N, axis=0); n = len(Y); S = np.array([[(t + 1) % 4 == j for j in range(4)] for t in range(n + 8)], float); S = S[:, 1:] - 0.25; D = np.column_stack([np.ones(n + 8), S]); nom = ("petrole", "monnaie", "prix")      # hausses trimestrielles en %, saisons centrées
for j, v in enumerate(nom): sortir("serie_" + v, dict(moyenne=Y[:, j].mean(), ecart_type=Y[:, j].std(ddof=1)))
C = criteres(Y, D[:n], 4)
for p in range(5): sortir(f"ordre_{p}", dict(aic=C[p, 0], bic=C[p, 1]))
m = var(Y, D[:n], 2); sortir("var", dict(T=m["T"], coefficients=m["B"].size, rayon=rayon(m["A"]), hosking_8=hosking(m, 8), hosking_4=hosking(m, 4)))
for i, a in enumerate(nom):
    for r in (0, 1):
        for j, b in enumerate(nom): z = 4 + 3 * r + j; sortir(f"eq_{a}_{b}_{r + 1}", dict(b=m["B"][z, i], ecart=m["se"][z, i]))
    sortir("eq_" + a, dict(r2=1 - (m["U"][:, i]**2).sum() / ((Y[2:, i] - Y[2:, i].mean())**2).sum(), sigma=math.sqrt(m["V"][i, i])))
c = m["V"] / np.sqrt(np.outer(np.diag(m["V"]), np.diag(m["V"]))); sortir("correlation", dict(petrole_monnaie=c[0, 1], petrole_prix=c[0, 2], monnaie_prix=c[1, 2]))
date = np.arange(2, n)                                               # le lien pétrole, monnaie tient-il si l'on retire la crise de 2008-2009, ou sur chaque moitié ?
for v, garde in (("sans_crise", (date < 26) | (date > 29)), ("avant_2014", date < 49), ("depuis_2014", date >= 49)):
    Z, y = m["Z"][garde], Y[2:][garde]; I = np.linalg.inv(Z.T @ Z); b = I @ Z.T @ y[:, 1]; u = y[:, 1] - Z @ b; sortir("robuste_" + v, dict(n=len(u), b=b[4], ecart=math.sqrt(u @ u / (len(u) - 10) * I[4, 4])))
R = np.array(reponses(m["A"], 40)); K = R.cumsum(axis=0)
for h in (1, 2, 4, 8, 40): sortir(f"surprise_{h}", dict(petrole=10 * K[h, 0, 0], monnaie=10 * K[h, 1, 0], prix=10 * K[h, 2, 0]))      # 10 % de surprise sur le pétrole, effet cumulé
P = prevoir(m, Y, D[n:], 4)
for h in range(4): M = sum(R[i] @ m["V"] @ R[i].T for i in range(h + 1)); sortir(f"prevision_{h + 1}", dict(monnaie=P[h, 1], ecart_monnaie=math.sqrt(M[1, 1]), prix=P[h, 2], ecart_prix=math.sqrt(M[2, 2])))      # (1.13)

E = {h: [] for h in (1, 4)}                                          # le VAR prévoit-il mieux ? on réestime à chaque date depuis 2014
for t in range(47, n):
    v = prevoir(var(Y[:t], D[:t], 2), Y[:t], D[t:], 4); s = np.column_stack([prevoir(var(Y[:t, [j]], D[:t], 2), Y[:t, [j]], D[t:], 4) for j in range(3)]); c = prevoir(var(Y[:t], D[:t], 0), Y[:t], D[t:], 4)
    for h in E:
        if t + h <= n: E[h].append([Y[t + h - 1] - f[h - 1] for f in (v, s, c)])
for h in E:
    e = np.sqrt((np.array(E[h])**2).mean(axis=0)); sortir(f"dehors_{h}", dict(n=len(E[h])))
    for i, a in enumerate(("var", "seul", "moyenne")): sortir(f"dehors_{h}_{a}", dict(zip(nom, e[i])))

L = np.linalg.cholesky(m["V"]); b = m["B"]                           # si notre VAR(2) était vrai, le retrouverait-on ? 500 histoires fabriquées
for T in (91, 400):
    X = np.column_stack([np.ones(T + 50), [[(t % 4 == j) - 0.25 for j in (1, 2, 3)] for t in range(T + 50)]]); F = np.zeros(12)
    for _ in range(500):
        e = normales(3 * (T + 50)).reshape(-1, 3) @ L.T; W = np.zeros((T + 50, 3))
        for t in range(2, T + 50): W[t] = np.concatenate([X[t], W[t - 1], W[t - 2]]) @ b + e[t]
        W, X_ = W[50:], X[50:]; C = criteres(W, X_, 4).argmin(axis=0); f = var(W, X_, 2); F += [*(C[0] == np.arange(3)), C[0] > 2, *(C[1] == np.arange(3)), C[1] > 2, rayon(f["A"]), abs(f["B"][4, 1] - b[4, 1]) < 1.96 * f["se"][4, 1], abs(f["B"][4, 1]) > 1.96 * f["se"][4, 1], f["B"][8, 1]]
    F /= 500; sortir(f"simulation_{T}", dict(aic_0=100 * F[0], aic_1=100 * F[1], aic_2=100 * F[2], aic_plus=100 * F[3], bic_0=100 * F[4], bic_1=100 * F[5], bic_2=100 * F[6], bic_plus=100 * F[7], rayon=F[8], couverture=100 * F[9], detecte=100 * F[10], monnaie_2=F[11]))
