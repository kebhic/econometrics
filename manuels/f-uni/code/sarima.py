# ARIMA et SARIMA, équations (4.1) à (4.12) : indice des prix à Alger, saison et mois de Ramadan, NumPy
import math
from datetime import date
import numpy as np

d = np.genfromtxt("../donnees/algerie_mensuel.csv", delimiter=",", names=True); an = d["annee"].astype(int); mois = d["mois"].astype(int); y = 100 * np.log(d["ipc"]); n = len(y)

def lune(a, m):                                                      # jour julien du 1er du mois lunaire m, calendrier musulman arithmétique (4.10)
    return 1 + (59 * (m - 1) + 1) // 2 + 354 * (a - 1) + (3 + 11 * a) // 30 + 1948439

def part(m):                                                         # part du mois lunaire m tombée dans chaque mois civil
    r = np.zeros(n)
    for t in range(n):
        a = date(an[t], mois[t], 1).toordinal() + 1721425; b = date(an[t] + mois[t] // 12, mois[t] % 12 + 1, 1).toordinal() + 1721425
        for h in range(1420, 1450):
            i = lune(h, m); j = lune(h + m // 12, m % 12 + 1); r[t] += max(0, min(b, j) - max(a, i)) / (j - i)
    return r

def poids(b, forme):                                                 # poids des chocs (1 + theta L)(1 + Theta L^12), et leurs dérivées
    r, s = "r" in forme, "s" in forme; t = b[0] if r else 0.0; T = b[-1] if s else 0.0; c = np.zeros(14); c[[0, 1, 12, 13]] = 1, t, T, t * T; D = []
    if r: g = np.zeros(14); g[[1, 13]] = 1, T; D.append(g)
    if s: g = np.zeros(14); g[[12, 13]] = 1, t; D.append(g)
    return c, D

def bande(g, m):                                                     # matrice des autocovariances d'un MA(13)
    G = np.zeros((m, m))
    for k in range(14):
        i = np.arange(m - k); G[i, i + k] = G[i + k, i] = g[k]
    return G

croise = lambda a, b: np.array([a[:14 - k] @ b[k:] for k in range(14)])
diff2 = lambda v: v[13:] - v[12:-1] - v[1:-12] + v[:-13]             # différence simple et saisonnière (4.4)

def niveau(b, forme, w, X):                                          # vraisemblance exacte (4.8), avec coefficient des régresseurs concentré
    m = len(w); c, D = poids(b, forme); G = bande(croise(c, c), m); C = np.linalg.cholesky(G); I = np.linalg.inv(G); k = X.shape[1]
    A = X.T @ I @ X; q = np.linalg.solve(A, X.T @ I @ w) if k else np.zeros(0); e = w - X @ q; u = I @ e; s2 = e @ u / m
    return dict(l=-m / 2 * (math.log(2 * math.pi * s2) + 1) - np.sum(np.log(np.diag(C))), s2=s2, u=u, I=I, C=C, e=e, q=q, sq=np.sqrt(s2 * np.diag(np.linalg.inv(A))) if k else q, c=c, D=D)

def sarima(w, forme, X=None):                                        # score de Fisher (4.9)
    m = len(w); X = np.zeros((m, 0)) if X is None else X; p = ("r" in forme) + ("s" in forme); b = np.full(p, -0.3); f = niveau(b, forme, w, X); H = np.zeros((p, p))
    for _ in range(200):
        if p == 0: break
        M = [f["I"] @ bande(croise(g, f["c"]) + croise(f["c"], g), m) for g in f["D"]]; tr = np.array([np.trace(a) for a in M])
        g = np.array([(f["e"] @ a @ f["u"]) / (2 * f["s2"]) for a in M]) - tr / 2; H = np.array([[np.sum(a * c.T) / 2 for c in M] for a in M]) - np.outer(tr, tr) / (2 * m)
        s = np.linalg.solve(H, g); pas = 1.0
        while np.max(np.abs(b + pas * s)) >= 1 or (v := niveau(b + pas * s, forme, w, X))["l"] < f["l"] - 1e-10: pas /= 2
        b = b + pas * s; f = v
        if np.max(np.abs(s)) < 1e-12: break
    k = 1 + p + X.shape[1]
    return f | dict(b=b, se=np.sqrt(np.diag(np.linalg.inv(H))) if p else b, aic=-2 * f["l"] + 2 * k, bic=-2 * f["l"] + k * math.log(m), forme=forme)

def prevoir(f, z, H, xf=None):                                       # prévision de y à 1, ..., H mois (4.5)
    m = len(f["u"]); g = croise(f["c"], f["c"]); z = list(z)
    for h in range(1, H + 1):
        i = np.arange(max(0, m + h - 14), m); w = g[m + h - 1 - i] @ f["u"][i] + (xf[h - 1] @ f["q"] if xf is not None else 0); z.append(z[-1] + z[-12] - z[-13] + w)
    return np.array(z[-H:])

def acf(v, m):
    c = v - v.mean(); return np.array([c[l:] @ c[:-l] for l in range(1, m + 1)]) / (c @ c)

def ljung(e, m, k):                                                  # test global des résidus, m - k degrés, m - k pair
    N = len(e); q = N * (N + 2) * np.sum(acf(e, m)**2 / (N - np.arange(1, m + 1))); return q, math.exp(-q / 2) * sum((q / 2)**i / math.factorial(i) for i in range((m - k) // 2))

R = {}; x = np.diff(y)
R["main"] = dict(copie=1.6, moyenne=(1.6 + 1.0 + 0.4) / 3, lisse=0.4 * 1.6 + 0.6 * (0.4 * 1.0 + 0.6 * 0.4), psi12=1.4, var12=12, var13=12 + 1.4**2)                 # calcul à la main
w = diff2(y); r = acf(w, 13); q = acf(x, 13); ram = part(9); X = diff2(ram)[:, None]
R["differences"] = dict(sd_y=y.std(ddof=1), sd_x=x.std(ddof=1), sd_w=w.std(ddof=1), n=len(w), r1=r[0], r12=r[11], r13=r[12], x12=q[11])
M = {"aucun": sarima(w, ""), "regulier": sarima(w, "r"), "saison": sarima(w, "s"), "deux": sarima(w, "rs"), "ramadan": sarima(w, "s", X)}
for nom, f in M.items():
    e = np.linalg.solve(f["C"], f["e"]); a = acf(e, 13); u, v = ljung(e, 13, 1), ljung(e, 25, 1)
    R[nom] = dict(aic=f["aic"], bic=f["bic"], sigma=math.sqrt(f["s2"]), q13=u[0], p13=u[1], q25=v[0], p25=v[1], r13=a[12]) | {f"b{i + 1}": c for i, c in enumerate(f["b"])} | {f"se{i + 1}": c for i, c in enumerate(f["se"])}
R["ramadan"] |= dict(effet=M["ramadan"]["q"][0], se_effet=M["ramadan"]["sq"][0])
T = []                                                               # placebo : le même calcul pour les douze mois lunaires
for k in range(1, 13):
    f = sarima(w, "s", diff2(part(k))[:, None]); T.append(f["q"][0] / f["sq"][0])
R["placebo"] = {f"t{k}": v for k, v in enumerate(T, 1)}
f = sarima(w[:251], "s", X[:251]); g = prevoir(f, y[:264], 12, X[251:263]); lam = -f["b"][0]                                                                                      # 2024 prévue fin 2023
s = np.sqrt(f["s2"] * np.arange(1, 13)); v = y[264:]
R["an2024"] = dict(prevu=math.exp(g[11] / 100), vrai=d["ipc"][275], bas=math.exp((g[11] - 1.96 * s[11]) / 100), haut=math.exp((g[11] + 1.96 * s[11]) / 100), infl_prevue=100 * (math.exp((g[11] - y[263]) / 100) - 1), infl_vraie=100 * (d["ipc"][275] / d["ipc"][263] - 1), dedans=np.sum(np.abs(v - g) < 1.96 * s))
E = {1: [], 3: [], 12: []}; A = {1: 0, 12: 0}                        # hors échantillon : 2019 à 2024, coefficients réestimés chaque année
for t in range(204, n):
    if (t - 204) % 12 == 0: fs = sarima(w[:t - 13], "s"); fr = sarima(w[:t - 13], "s", X[:t - 13])
    H = min(12, n - t); a = niveau(fs["b"], "s", w[:t - 13], np.zeros((t - 13, 0))); b = niveau(fr["b"], "s", w[:t - 13], X[:t - 13]); m = np.array([x[:t - 1][mois[1:t] == k].mean() for k in range(1, 13)])
    P = [prevoir(a, y[:t], H), prevoir(b, y[:t], H, X[t - 13:t - 13 + H]), y[t - 1] + np.cumsum(m[(mois[t - 1] + np.arange(H)) % 12]), y[t - 1] + x[:t - 1].mean() * np.arange(1, H + 1), y[t - 12:t - 12 + H] + y[t - 1] - y[t - 13]]
    for h in E:
        if h <= H:
            E[h].append([y[t + h - 1] - p[h - 1] for p in P])
            if h in A: A[h] += abs(E[h][-1][1]) < 1.96 * math.sqrt(b["s2"] * h)
for h in E: R[f"dehors{h}"] = dict(zip(("sarima", "ramadan", "mois", "derive", "copie"), np.sqrt(np.mean(np.square(E[h]), axis=0)))) | dict(n=len(E[h])) | ({"dedans": A[h] / len(E[h])} if h in A else {})
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<20} {val:.10g}")
