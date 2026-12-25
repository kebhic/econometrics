# Modèle de probabilité linéaire, équations (1.1) à (1.9) : pentes, écarts-types robustes, prévisions hors de [0 ; 1], simulations, NumPy
import math
import numpy as np

def mpl(y, X):                                                       # coefficients, écarts-types classiques puis robustes (1.5), probabilités estimées
    n, k = X.shape; A = np.linalg.inv(X.T @ X); b = A @ (X.T @ y); p = X @ b; e = y - p; V = n / (n - k) * A @ ((X * (e**2)[:, None]).T @ X) @ A
    return b, np.sqrt(e @ e / (n - k) * np.diag(A)), np.sqrt(np.diag(V)), p
avec = lambda *c: np.column_stack([np.ones(len(c[0])), *c])          # ajoute la constante

R = {}; x = np.repeat([0.0, 1], [20, 10]); y = np.array([1.0] * 16 + [0] * 4 + [1] * 5 + [0] * 5); b, c, r, _ = mpl(y, avec(x))          # calcul à la main : vingt femmes sans jeune enfant, dix avec
R["main"] = dict(constante=b[0], pente=b[1], classique=c[1], robuste=r[1]); b, _, _, p = mpl(np.array([0.0, 0, 1, 1]), avec(np.arange(4.0))); R["main"] |= dict(constante_4=b[0], pente_4=b[1], premiere=p[0], derniere=p[3])

d = np.genfromtxt("../donnees/activite.csv", delimiter=",", names=True); y = d["activite"]; noms = d.dtype.names[1:]             # activité de 753 femmes mariées, 1975
R["enfants"] = {f"part_{j}": y[d["jeunes_enfants"] == j].mean() for j in range(4)}
b, c, r, p = mpl(y, avec(*[d[v] for v in noms], d["experience"]**2)); cles = ("constante", *noms, "experience2")
R["pente"] = dict(zip(cles, b)); R["robuste"] = dict(zip(cles, r)); R["activite"] = dict(moyenne=y.mean(), classique_jeunes_enfants=c[1], R2=1 - ((y - p)**2).sum() / ((y - y.mean())**2).sum(), sous_zero=(p < 0).sum(), sur_un=(p > 1).sum(), minimum=p.min(), maximum=p.max(), bien_classees=np.mean((p > 0.5) == (y == 1)), sommet=-b[5] / (2 * b[7]))

d = np.genfromtxt("../donnees/credit.csv", delimiter=",", names=True); y, x = d["refus"], d["charges"]; b, c, r, p = mpl(y, avec(x))   # 2 380 demandes de crédit, Boston, 1990
R["credit"] = dict(moyenne=y.mean(), constante=b[0], pente=b[1], classique=c[1], robuste=r[1], sous_zero=(p < 0).sum(), sur_un=(p > 1).sum(), prevue_max=p.max(), pente_sans_5=mpl(y[x <= 1], avec(x[x <= 1]))[0][1], n_sup_1=(x > 1).sum())
for j, (u, v) in enumerate(((0, 0.2), (0.2, 0.3), (0.3, 0.4), (0.4, 0.5), (0.5, 9))):                                            # part observée et part prévue, par tranche de charges
    g = (x >= u) & (x < v); R["credit"] |= {f"observee_{j + 1}": y[g].mean(), f"prevue_{j + 1}": p[g].mean()}

g0 = 20270301
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def tirage(n, loi):                                                  # normale centrée réduite, ou exponentielle moins un : même moyenne, même variance
    return np.array([math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01()) if loi == "normale" else -math.log(u01()) - 1 for _ in range(n)])
def grille(loi):                                                     # points et poids pour calculer une moyenne exacte
    z = (np.arange(1600) + 0.5) / 100 - 8 if loi == "normale" else (np.arange(4000) + 0.5) / 100 - 1; return z, 0.01 * (np.exp(-z * z / 2) / math.sqrt(2 * math.pi) if loi == "normale" else np.exp(-z - 1))
for nom, loi, a in (("normale_milieu", "normale", 0.0), ("normale_rare", "normale", -3.5), ("asymetrique_milieu", "asymetrique", -1.0), ("asymetrique_rare", "asymetrique", -3.5)):
    P = lambda x: 1 / (1 + np.exp(-a - x)); z, w = grille(loi); B, C, H, O = [], [], [], []                                     # vraie probabilité : courbe en S ; 500 échantillons de 500 personnes
    for _ in range(500):
        x = tirage(500, loi); y = (np.array([u01() for _ in range(500)]) < P(x)) * 1.0; b, c, r, p = mpl(y, avec(x)); B.append(b[1]); C.append(c[1]); H.append(r[1]); O.append(np.mean((p < 0) | (p > 1)))
    R[nom] = dict(part=w @ P(z), effet_moyen=w @ (P(z) * (1 - P(z))), pente=np.mean(B), hors=np.mean(O), classique=np.mean(C) / np.std(B, ddof=1), robuste=np.mean(H) / np.std(B, ddof=1))
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<34} {val:.10g}")
