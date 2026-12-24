# Racines unitaires, équations (5.1) à (5.12) : tests ADF, PP et KPSS, lois simulées, NumPy
import math
import numpy as np

def base(n, k):                                                      # termes déterministes orthonormés : rien, constante, constante et tendance
    t = np.arange(n) - (n - 1) / 2; return np.column_stack([np.ones(n) / math.sqrt(n), t / math.sqrt(t @ t)])[:, :k]

def df(y, k, X=None):                                                # régression de la variation sur le niveau passé (5.2), (5.5)
    d = np.diff(y)[len(y) - 1 - len(X):] if X is not None else np.diff(y); n = len(d); z = y[len(y) - 1 - n:-1]; A = np.column_stack([z, base(n, k)] + ([X] if X is not None else []))
    V = np.linalg.inv(A.T @ A); b = V @ (A.T @ d); e = d - A @ b; m = A.shape[1]; s2 = e @ e / (n - m); return dict(rho=b[0], se=math.sqrt(s2 * V[0, 0]), t=b[0] / math.sqrt(s2 * V[0, 0]), e=e, s2=s2, bic=n * math.log(e @ e / n) + m * math.log(n))

def adf(y, k, p, m, S=None):                                         # p variations passées, à partir de la date m, saisons S éventuelles
    d = np.diff(y); n = len(d); C = [d[m - i:n - i] for i in range(1, p + 1)] + ([] if S is None else list(S[m + 1:].T)); return df(y, k, np.column_stack(C) if C else np.zeros((n - m, 0)))

def longue(e, L):                                                    # variance de long terme, poids de Bartlett (5.7)
    return (e @ e + 2 * sum((1 - l / (L + 1)) * (e[l:] @ e[:-l]) for l in range(1, L + 1))) / len(e)

def pp(y, k, L):                                                     # Phillips et Perron (5.8)
    r = df(y, k); n = len(r["e"]); g = r["e"] @ r["e"] / n; l = longue(r["e"], L); return math.sqrt(g / l) * r["t"] - (l - g) * n * r["se"] / (2 * math.sqrt(l * r["s2"]))

def kpss(y, k, L):                                                   # KPSS (5.10)
    Q = base(len(y), k); e = y - Q @ (Q.T @ y); S = np.cumsum(e); return S @ S / len(y)**2 / longue(e, L)

def dfvite(y, k):                                                    # même t que df, par projection, pour les simulations
    n = len(y) - 1; Q = B[n, k]; a = y[:-1] - Q @ (Q.T @ y[:-1]); d = np.diff(y); d = d - Q @ (Q.T @ d); r = a @ d / (a @ a); return r / math.sqrt((d @ d - r * (a @ d)) / (n - 1 - k) / (a @ a))

g0 = 20261231
def u():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n):
    return np.array([math.sqrt(-2 * math.log(u())) * math.cos(2 * math.pi * u()) for _ in range(n)])

R = {}; B = {}; y = np.array([4.0, 2, 2, 0]); r = df(y, 0); R["main"] = dict(rho=r["rho"], se=r["se"], t=r["t"], kpss=kpss(y, 1, 0))      # calcul à la main
d = np.genfromtxt("../donnees/algerie_mensuel.csv", delimiter=",", names=True); mois = d["mois"].astype(int); S = np.column_stack([(mois == j) - 1 / 12 for j in range(2, 13)])
p, m2 = 100 * np.log(d["ipc"]), 100 * np.log(d["m2"]); f = np.log(np.genfromtxt("../donnees/poisson.csv", delimiter=",", names=True)["prix"])
loi = {}                                                             # lois sous l'hypothèse nulle : 5 000 séries de 276 et de 97 dates
for n in (276, 97):
    L = int(4 * (n / 100)**0.25); T = {("df", k): np.zeros(5000) for k in range(3)} | {("kpss", k): np.zeros(5000) for k in (1, 2)}
    for k in range(3): B[n - 1, k] = base(n - 1, k)
    for i in range(5000):
        e = normales(n); w = np.cumsum(e)
        for k in range(3): T["df", k][i] = dfvite(w, k)
        for k in (1, 2): T["kpss", k][i] = kpss(e, k, L)
    loi[n] = T; q = lambda v, a: np.sort(v)[int(a * 5000) - 1]
    R[f"loi{n}"] = {f"df{k}_{a}": q(T["df", k], a / 100) for k in range(3) for a in (1, 5, 10)} | {f"kpss{k}_{a}": q(T["kpss", k], 1 - a / 100) for k in (1, 2) for a in (10, 5, 1)}
R["loi276"] |= dict(student5=np.mean(loi[276]["df", 1] < -1.645))
def sans(y, S):                                                      # série sans ses saisons, tendance conservée
    A = np.column_stack([S, base(len(y), 2)]); return y - S @ np.linalg.solve(A.T @ A, A.T @ y)[:S.shape[1]]
for nom, y, k, s, m in (("prix", p, 2, S, 12), ("hausse", np.diff(p), 1, S[1:], 12), ("monnaie", m2, 2, S, 12), ("croissance", np.diff(m2), 1, S[1:], 12), ("poisson", f, 1, None, 5)):
    C = [adf(y, k, j, m, s) for j in range(m + 1)]; j = int(np.argmin([c["bic"] for c in C])); a = adf(y, k, j, j, s); z = y if s is None else sans(y, s); n = 97 if nom == "poisson" else 276; L = int(4 * (n / 100)**0.25); T = loi[n]
    v = pp(z, k, L); w = kpss(z, k, L); R[nom] = dict(retards=j, rho=a["rho"], adf=a["t"], p_adf=np.mean(T["df", k] <= a["t"]), adfmax=C[m]["t"], pp=v, p_pp=np.mean(T["df", k] <= v), kpss=w, p_kpss=np.mean(T["kpss", k] >= w), kpss12=kpss(z, k, 12))
for k in range(3): B[96, k] = base(96, k)
seuil = R["loi97"]["df1_5"]; P = {}                                  # puissance et faux rejets : 2 000 séries de 97 dates
for c in (1.0, 0.95, 0.9, 0.8, 0.6):
    h = 0
    for _ in range(2000):
        e = normales(97); w = np.zeros(97); w[0] = e[0] / math.sqrt(1 - c * c) if c < 1 else e[0]
        for t in range(1, 97): w[t] = c * w[t - 1] + e[t]
        h += dfvite(w, 1) < seuil
    P[f"phi{round(100 * c)}"] = h / 2000
h0 = h4 = 0
for _ in range(2000):
    e = normales(98); w = np.cumsum(e[1:] - 0.8 * e[:-1]); h0 += dfvite(w, 1) < seuil; h4 += adf(w, 1, 6, 6)["t"] < seuil
R["puissance"] = P | dict(ma0=h0 / 2000, ma6=h4 / 2000)
for n in (50, 200, 800):                                             # régression fallacieuse (5.12) : 1 000 paires de marches sans lien
    h = 0; T = []
    for _ in range(1000):
        x = np.cumsum(normales(n)); y = np.cumsum(normales(n)); x = x - x.mean(); y = y - y.mean(); b = x @ y / (x @ x); T.append(abs(b) / math.sqrt((y @ y - b * (x @ y)) / (n - 2) / (x @ x)))
    R[f"fallacieuse{n}"] = dict(rejet=np.mean(np.array(T) > 1.96), t_moyen=np.mean(T))
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<20} {val:.10g}")
