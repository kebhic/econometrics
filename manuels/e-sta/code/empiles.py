# Moindres carrés empilés, équations (2.1) à (2.10) : capital et production par travailleur, 143 pays, 1990 à 2019, NumPy
import math
import numpy as np

def ecarts(Y):                                                       # écarts à la moyenne de l'individu
    return Y - Y.mean(axis=1, keepdims=True)
def part_inter(Y):                                                   # part de la variance entre les individus (chapitre 1)
    return ((Y.mean(axis=1) - Y.mean())**2).mean() / ((Y - Y.mean())**2).mean()
def rho(E):                                                          # corrélation entre deux dates d'un même individu (chapitre 1)
    N, T = E.shape; B = T * ((E.mean(axis=1) - E.mean())**2).sum() / (N - 1); W = (ecarts(E)**2).sum() / (N * (T - 1)); return (B - W) / (B + (T - 1) * W)

def empiler(Y, X):                                                   # Y : N x T ; X : liste de tableaux N x T ; une seule régression sur les NT lignes (2.2)
    N, T = Y.shape; n = N * T; Z = np.column_stack([np.ones(n)] + [x.ravel() for x in X]); p = Z.shape[1]; A = np.linalg.inv(Z.T @ Z); b = A @ (Z.T @ Y.ravel()); e = Y.ravel() - Z @ b
    V = A * (e @ e) / (n - p); S = (Z * e[:, None]).reshape(N, T, p).sum(axis=1); G = N / (N - 1) * (n - 1) / (n - p) * A @ (S.T @ S) @ A        # formule classique (2.4), puis par grappes (2.8)
    return b, np.sqrt(np.diag(V)), np.sqrt(np.diag(G)), e.reshape(N, T)

g0 = 20270202
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n):
    return np.array([math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01()) for _ in range(n)])

R = {}; X = np.array([[1.0, 1], [2, 2], [3, 3]]); Y = np.array([[1.0, 1], [5, 5], [3, 3]]); b, s, g, _ = empiler(Y, [X]); u = empiler(Y[:, :1], [X[:, :1]])           # calcul à la main : trois pays, deux années identiques
R["main"] = dict(b=b[1], classique=s[1], une_ligne=u[1][1], grappes=g[1])
d = np.genfromtxt("../donnees/panel.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); codes = list(d["code"][::30]); tab = lambda c: d[c].astype(float).reshape(144, 30)
y = np.log(tab("pib_vol") / tab("emploi")); k = np.log(tab("capital_vol") / tab("emploi")); h = np.log(tab("capital_humain"))
_, s, g, _ = (m := empiler(y, [k, h])); R["avec_ven"] = dict(b=m[0][1], grappes=g[1], b_h=m[0][2], classique_h=s[2], grappes_h=g[2])                 # avec le Venezuela, dont la production est mal mesurée
g = [c != "VEN" for c in codes]; codes = [c for c in codes if c != "VEN"]; y, k, h = y[g], k[g], h[g]; N, T = y.shape; annees = [np.tile(np.arange(T) == t, (N, 1)) * 1.0 for t in range(1, T)]
for nom, V in (("simple", [k]), ("humain", [k, h]), ("annees", [k] + annees)):
    b, s, g, e = empiler(y, V); R[nom] = dict(b=b[1], classique=s[1], grappes=g[1], R2=1 - (e**2).sum() / ((y - y.mean())**2).sum(), rho=rho(e))
    if nom == "humain": R[nom] |= dict(b_h=b[2], classique_h=s[2], grappes_h=g[2])
    if nom == "simple":                                              # facteur prévu (2.7), test de Breusch et Pagan (2.9), effets moyens par pays
        t = part_inter(k); r = rho(e); R["facteur"] = dict(theta=t, prevu=math.sqrt(1 + (T * t - 1) * r), observe=g[1] / s[1]); R["LM"] = dict(LM=N * T / (2 * (T - 1)) * ((e.sum(axis=1)**2).sum() / (e**2).sum() - 1)**2); E = e
a = E.mean(axis=1); R["effets"] = {c: a[codes.index(c)] for c in ("DZA", "EGY", "TTO", "FRA", "UKR", "TJK")} | dict(sd=a.std(), corr_29=np.corrcoef(E[:, 0], E[:, -1])[0, 1])
for t in (0, 29): b, s, _, _ = empiler(y[:, t:t + 1], [k[:, t:t + 1]]); R[f"a{1990 + t}"] = dict(b=b[1], se=s[1])                         # une seule année
b, s, _, _ = empiler(y.mean(axis=1)[:, None], [k.mean(axis=1)[:, None]]); R["inter"] = dict(b=b[1], se=s[1]); K = ecarts(k); R["intra"] = dict(b=(K * ecarts(y)).sum() / (K**2).sum())
th = ro = 0.8                                                        # vraie pente nulle ; effet individuel sans lien, puis lié à x (2.3) ; 1 000 panels
for nom, N, T, c in (("libre", 50, 10, 0.0), ("lie", 50, 10, 0.5), ("peu", 10, 10, 0.0)):
    D = np.zeros((1000, 3))
    for i in range(1000):
        a = normales(N); w = normales(N); X = math.sqrt(th) * a[:, None] + math.sqrt(1 - th) * normales(N * T).reshape(N, T); al = c * a + math.sqrt(1 - c * c) * w
        b, s, g, _ = empiler(math.sqrt(ro) * al[:, None] + math.sqrt(1 - ro) * normales(N * T).reshape(N, T), [X]); D[i] = b[1], s[1], g[1]
    t = D[:, 0]; R["sim_" + nom] = dict(b=t.mean(), sd=t.std(ddof=1), classique=D[:, 1].mean(), grappes=D[:, 2].mean(), rejet=np.mean(np.abs(t / D[:, 1]) > 1.96), rejet_g=np.mean(np.abs(t / D[:, 2]) > {50: 2.0096, 10: 2.2622}[N]))
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<24} {val:.10g}")
