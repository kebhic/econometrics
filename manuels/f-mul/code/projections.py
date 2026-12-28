# Projections locales, équations (4.1) à (4.10) : une série à la main, puis pétrole, monnaie et prix en Algérie, et deux simulations, NumPy
import math
import numpy as np

g0 = 20270504
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n): v = np.array([[u01(), u01()] for _ in range((n + 1) // 2)]); a = np.sqrt(-2 * np.log(v[:, 0])); return np.concatenate([a * np.cos(2 * math.pi * v[:, 1]), a * np.sin(2 * math.pi * v[:, 1])])[:n]
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")
def var(Y, D, p):                                                    # le VAR du chapitre 1
    Z = np.column_stack([D[p:]] + [Y[p - i:len(Y) - i] for i in range(1, p + 1)]); y = Y[p:]; B = np.linalg.inv(Z.T @ Z) @ (Z.T @ y); U = y - Z @ B; k, d = Y.shape[1], D.shape[1]
    return dict(B=B, U=U, V=U.T @ U / (len(y) - Z.shape[1]), A=[B[d + k * i:d + k * (i + 1)].T for i in range(p)])
def effet_var(m, H, cumul=True):                                     # le VAR structurel du chapitre 3 : une hausse de 1 de la série 1, qui passe d'abord
    A, b = m["A"], m["V"][:, 0] / m["V"][0, 0]; R = [np.eye(len(b))]
    for h in range(1, H + 1): R.append(sum(A[i] @ R[h - 1 - i] for i in range(min(h, len(A)))))
    T = np.array([M @ b for M in R]); return T.cumsum(axis=0) if cumul else T
def locale(Y, D, i, h, p, cumul=True, garde=None, signe=False):      # (4.2) : la série i, h dates plus tard, sur la série 1 d'aujourd'hui et p retards de toutes les séries
    n = len(Y); t = np.arange(p, n - h); t = t if garde is None else t[garde[t]]; C = np.vstack([np.zeros(Y.shape[1]), Y.cumsum(axis=0)]); y = C[t + h + 1, i] - C[t, i] if cumul else Y[t + h, i]      # (4.4)
    X = np.column_stack([Y[t, 0]] + ([np.minimum(Y[t, 0], 0)] if signe else []) + [D[t]] + [Y[t - r] for r in range(1, p + 1)]); I = np.linalg.inv(X.T @ X); b = I @ (X.T @ y); u = y - X @ b; N, m = X.shape
    w = X @ I[:, :2] * u[:, None]; r = w / (1 - (X @ I * X).sum(axis=1))[:, None]; s = w[:, 0]; L = h + 1; nw = s @ s + 2 * sum((1 - q / (L + 1)) * (s[q:] @ s[:-q]) for q in range(1, L + 1))      # (4.7), (4.8)
    return dict(b=b[0], ecart=math.sqrt(r[:, 0] @ r[:, 0]), simple=math.sqrt(u @ u / (N - m) * I[0, 0]), nw=math.sqrt(nw * N / (N - m)), n=N, d=b[1], ecart_d=math.sqrt(r[:, 1] @ r[:, 1]))

x = np.array([1, -1, 1, 1, 1, -1, -1, -1.0]); y = np.array([2, -1, 1, 3, 3, 0, -3, -3, -2, -1.0])      # à la main : huit chocs, puis dix dates
for h in range(3): z = y[h:h + 8]; sortir(f"main_{h}", dict(somme=x @ z, effet=x @ (z - z.mean()) / (x @ x)))
for h in (1, 4, 8): a, b = h * 0.5**(h - 1) * math.sqrt(0.75), math.sqrt((1 - 0.25**h) / 0.75); sortir(f"prudence_{h}", dict(var=a, locale=b, rapport=b / a))      # (4.9)

d = np.genfromtxt("../donnees/algerie_petrole.csv", delimiter=",", names=True); q3 = lambda v: v.reshape(-1, 3)
Y = np.diff(100 * np.log(np.column_stack([q3(d["brent"]).mean(axis=1), q3(d["m2"])[:, 2], q3(d["ipc"]).mean(axis=1)])), axis=0); n = len(Y)
def saisons(n): return np.column_stack([np.ones(n), [[(t + 1) % 4 == j for j in (1, 2, 3)] for t in range(n)]]).astype(float) - np.array([0, 0.25, 0.25, 0.25])
D = saisons(n); m = var(Y, D, 2); V = 10 * effet_var(m, 8)           # un choc de 10 % sur le pétrole
for i, a in ((1, "monnaie"), (2, "prix")):
    for h in range(9): r = locale(Y, D, i, h, 2); sortir(f"{a}_{h}", dict(var=V[h, i], locale=10 * r["b"], ecart=10 * r["ecart"], bas=10 * (r["b"] - 1.96 * r["ecart"]), haut=10 * (r["b"] + 1.96 * r["ecart"]), dates=r["n"]))
for h in (1, 4, 8): r = locale(Y, D, 1, h, 2); sortir(f"trois_ecarts_{h}", dict(simple=10 * r["simple"], robuste=10 * r["ecart"], newey_west=10 * r["nw"]))
for p in (1, 2, 3, 4): v = 10 * effet_var(var(Y, D, p), 8); sortir(f"retards_{p}", {f"{a}_{h}": q for h in (4, 8) for a, q in (("var", v[h, 1]), ("locale", 10 * locale(Y, D, 1, h, p)["b"]))})
t = np.arange(n)
for a, g in (("sans_crise", (t < 26) | (t > 29)), ("avant_2014", t < 49), ("depuis_2014", t >= 49)):
    for h in (1, 4): r = locale(Y, D, 1, h, 2, garde=g); sortir(f"periode_{a}_{h}", dict(effet=10 * r["b"], ecart=10 * r["ecart"], dates=r["n"]))
def signe(nom, r): sortir("signe_" + nom, dict(hausse=10 * r["b"], baisse=10 * (r["b"] + r["d"]), difference=10 * r["d"], ecart=10 * r["ecart_d"], z=r["d"] / r["ecart_d"]))      # (4.10)
for i, a in ((1, "monnaie"), (2, "prix")):
    for h in (1, 4, 8): signe(f"{a}_{h}", locale(Y, D, i, h, 2, signe=True))
for a, g in (("sans_crise", (t < 26) | (t > 29)), ("avant_2014", t < 49), ("depuis_2014", t >= 49)): signe("prix_4_" + a, locale(Y, D, 2, 4, 2, garde=g, signe=True))
for p in (1, 3, 4): signe(f"prix_4_retards_{p}", locale(Y, D, 2, 4, p, signe=True))

def resume(S, v, noms):                                              # moyenne, dispersion, erreur typique et couverture, à partir de 1 000 histoires
    S = np.array(S)
    for j, h in enumerate(noms):
        for k, a in enumerate(("var", "locale")): e = S[:, j, k]; sortir(f"{h}_{a}", dict(moyenne=e.mean(), dispersion=e.std(), erreur=math.sqrt(((e - v[j])**2).mean())))
        sortir(h, dict(vrai=v[j], couverture=100 * np.mean(np.abs(S[:, j, 1] - v[j]) < 1.96 * S[:, j, 2])))
L = np.linalg.cholesky(m["V"]); X = saisons(141); S = []             # premier monde : le VAR(2) estimé est vrai
for _ in range(1000):
    e = normales(3 * 141).reshape(-1, 3) @ L.T; W = np.zeros((141, 3))
    for s in range(2, 141): W[s] = np.concatenate([X[s], W[s - 1], W[s - 2]]) @ m["B"] + e[s]
    W = W[50:]; E = X[50:]; v = effet_var(var(W, E, 2), 8); S.append([[10 * v[h, 1], 10 * r["b"], 10 * r["ecart"]] for h in (1, 4, 8) for r in [locale(W, E, 1, h, 2)]])
resume(S, V[[1, 4, 8], 1], [f"juste_{h}" for h in (1, 4, 8)])
vrai = [0.2 * 0.5**(h - 1) * (h > 0) + 0.4 * 0.5**(h - 4) * (h > 3) for h in range(9)]      # second monde : un effet arrive quatre dates plus tard, et le VAR n'a que deux retards
for n_ in (91, 400):
    S = []
    for _ in range(1000):
        v = normales(2 * (n_ + 50)).reshape(-1, 2); W = v.copy()
        for s in range(4, n_ + 50): W[s, 1] = 0.5 * W[s - 1, 1] + 0.2 * v[s - 1, 0] + 0.4 * v[s - 4, 0] + v[s, 1]
        W = W[50:]; E = np.ones((n_, 1)); v = effet_var(var(W, E, 2), 8, False); S.append([[v[h, 1], r["b"], r["ecart"]] for h in (1, 4) for r in [locale(W, E, 1, h, 2, False)]])
    resume(S, [vrai[1], vrai[4]], [f"oubli_{n_}_{h}" for h in (1, 4)])
