# Effets fixes, équations (3.1) à (3.12) : capital, éducation et production par travailleur, 143 pays, 1990 à 2019, NumPy
import math
import numpy as np

def intra(Y):                                                        # écarts à la moyenne de l'individu (3.2)
    return Y - Y.mean(axis=1, keepdims=True)
def double(Y):                                                       # écarts aux moyennes de l'individu et de la date, panel équilibré (3.10)
    return intra(Y) - intra(Y).mean(axis=0)
def centrer(Y):                                                      # écart à la moyenne générale : régression empilée
    return Y - Y.mean()
def diff(Y):                                                         # premières différences (3.9)
    return Y[:, 1:] - Y[:, :-1]

def estimer(Y, X, f, ddl):                                           # moindres carrés sur les variables transformées par f (3.4) ; ddl : degrés de liberté (3.6)
    Y = f(Y); N, T = Y.shape; n = N * T; Z = np.column_stack([f(x).ravel() for x in X]); p = Z.shape[1]; A = np.linalg.inv(Z.T @ Z); b = A @ (Z.T @ Y.ravel()); e = Y.ravel() - Z @ b
    S = (Z * e[:, None]).reshape(N, T, p).sum(axis=1); G = N / (N - 1) * (n - 1) / (n - p) * A @ (S.T @ S) @ A                                                          # écarts-types par grappes (3.8)
    return b, np.sqrt(np.diag(A) * (e @ e) / ddl), np.sqrt(np.diag(G)), e @ e

def deux_facons(Y, X, individus):                                    # une indicatrice par individu (3.1), pour vérifier l'égalité avec (3.4)
    N, T = Y.shape; D = np.kron(np.eye(N), np.ones((T, 1))); return np.linalg.lstsq(np.column_stack([X.ravel(), D]), Y.ravel(), rcond=None)[0][:1 + individus]

g0 = 20270203
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n):
    return np.array([math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01()) for _ in range(n)])

R = {}; X = np.array([[1.0, 2, 3], [4, 5, 6]]); Y = np.array([[8.0, 10, 9], [4, 6, 5]])                                                                                   # calcul à la main : deux pays, trois années
b, s, _, q = estimer(Y, [X], intra, 3); b0, _, _, q0 = estimer(Y, [X], centrer, 4); l = deux_facons(Y, X, 2)
R["main"] = dict(empile=b0[0], fixe=b[0], ecart_type=s[0], naif=estimer(Y, [X], intra, 5)[1][0], F=(q0 - q) / (q / 3), indicatrices=l[0], alpha_A=l[1], alpha_B=l[2])
d = np.genfromtxt("../donnees/panel.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); tab = lambda c: d[c].astype(float).reshape(144, 30); codes = list(d["code"][::30])
y = np.log(tab("pib_vol") / tab("emploi")); k = np.log(tab("capital_vol") / tab("emploi")); h = np.log(tab("capital_humain"))
R["avec_ven"] = {n: v for f, a in ((intra, "fixe"), (double, "double")) for n, v in zip((a + "_k", a + "_h"), estimer(y, [k, h], f, 1)[0])}                              # avec le Venezuela, écarté ensuite (chapitre 2)
g = [c != "VEN" for c in codes]; codes = [c for c in codes if c != "VEN"]; y, k, h = y[g], k[g], h[g]; N, T = y.shape
M = {"empile": (centrer, N * T - 1), "fixe": (intra, N * (T - 1)), "double": (double, (N - 1) * (T - 1)), "differences": (diff, N * (T - 1))}
for nom, (f, m) in M.items():
    b, s, g, q = estimer(y, [k], f, m - 1); R[nom] = dict(b=b[0], classique=s[0], grappes=g[0]); b, s, g, _ = estimer(y, [k, h], f, m - 2); R[nom + "_h"] = dict(b_k=b[0], g_k=g[0], b_h=b[1], g_h=g[1])
    if nom == "empile": q0 = q
    if nom == "fixe": R["F"] = dict(F=((q0 - q) / (N - 1)) / (q / (N * (T - 1) - 1)), R2_intra=1 - q / (intra(y)**2).sum(), part_k=(intra(k)**2).sum() / (centrer(k)**2).sum(), part_k_double=(double(k)**2).sum() / (centrer(k)**2).sum())
b = R["fixe"]["b"]; a = y.mean(axis=1) - b * k.mean(axis=1); R["alpha"] = dict(corr=np.corrcoef(a, k.mean(axis=1))[0, 1]) | {c: (a - a.mean())[codes.index(c)] for c in ("DZA", "EGY", "TJK")}      # effets estimés (3.5)
K = (intra(k)**2).sum(axis=1); p = K / K.sum(); bi = (intra(k) * intra(y)).sum(axis=1) / K; R["poids"] = dict(MMR=p[codes.index("MMR")], CHN=p[codes.index("CHN")], DZA=p[codes.index("DZA")], premiers14=np.sort(p)[-14:].sum(), somme=(p * bi).sum(), mediane=np.median(bi))   # moyenne pondérée des pentes (3.12)
g = np.array(codes) != "MMR"; R["sans_MMR"] = dict(fixe=estimer(y[g], [k[g]], intra, 1)[0][0], double=estimer(y[g], [k[g]], double, 1)[0][0])

N, T = 50, 5; ecran = lambda: normales(N * T).reshape(N, T); D = np.zeros((1000, 8)); vrai = 1.0                                                                        # 1 000 panels : 50 individus, 5 dates
for i in range(1000):                                                # effet individuel lié à x, vraie pente nulle
    a = normales(N)[:, None]; X = a + ecran(); Y = a + ecran(); b, s, g, _ = estimer(Y, [X], intra, N * (T - 1) - 1); D[i, :4] = estimer(Y, [X], centrer, 1)[0][0], b[0], s[0], g[0]
t = np.abs(D[:, 1]); R["sim_lie"] = dict(empile=D[:, 0].mean(), fixe=D[:, 1].mean(), rejet_naif=np.mean(t / (D[:, 2] * math.sqrt((N * (T - 1) - 1) / (N * T - 1))) > 1.96), rejet=np.mean(t / D[:, 2] > 1.972), rejet_g=np.mean(t / D[:, 3] > 2.0096))
for i in range(1000):                                                # x réagit au passé de y : vraie pente nulle
    a = normales(N)[:, None]; u = normales(N * (T + 1)).reshape(N, T + 1); X = a + u[:, :-1] + ecran(); D[i, 4] = estimer(a + u[:, 1:], [X], intra, 1)[0][0]
for i in range(1000):                                                # x mal mesurée (3.11) : vraie pente 1, 90 % de variance inter, erreur de mesure de variance 0,05
    X = math.sqrt(0.9) * normales(N)[:, None] + math.sqrt(0.1) * ecran(); Y = vrai * X + 0.5 * ecran(); X = X + math.sqrt(0.05) * ecran(); D[i, 5:7] = estimer(Y, [X], centrer, 1)[0][0], estimer(Y, [X], intra, 1)[0][0]
R["sim_retour"] = dict(fixe=D[:, 4].mean()); R["sim_mesure"] = dict(empile=D[:, 5].mean(), fixe=D[:, 6].mean())
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<24} {val:.10g}")
