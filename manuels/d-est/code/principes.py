# Comparaison des principes, équations (8.1) à (8.9) : cinq estimations de la même élasticité, test de l'écart, ménages d'Engel, wilayas et simulations, NumPy
import math
import numpy as np

g0 = 20270418
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n): v = np.array([[u01(), u01()] for _ in range(n // 2)]); a = np.sqrt(-2 * np.log(v[:, 0])); return np.concatenate([a * np.cos(2 * math.pi * v[:, 1]), a * np.sin(2 * math.pi * v[:, 1])])
def mco(X, y, w=None): W = X if w is None else X * w[:, None]; return np.linalg.solve(W.T @ X, W.T @ y)
def depart(X, y, w):                                                 # p points proches de la droite des moindres carrés, sans répétition
    r = np.where(w > 0, abs(y - X @ mco(X, y, w)), np.inf); h, Q = [], []
    for i in np.argsort(r, kind="stable"):
        z = X[i].copy()
        for q in Q: z = z - (q @ z) * q
        if math.sqrt(z @ z) > 1e-6 * math.sqrt(X[i] @ X[i]): h.append(i); Q.append(z / math.sqrt(z @ z))
        if len(h) == X.shape[1]: return np.array(h)
def quantile(X, y, tau, w=None):                                     # minimum exact de (7.4) : la solution passe par p points ; on en change un à la fois
    w = np.ones(len(y)) if w is None else w; h = depart(X, y, w); petit = 1e-10 * (1 + abs(y).max())
    for _ in range(5000):
        I = np.linalg.inv(X[h]); b = I @ y[h]; u = y - X @ b; Z = X @ I; v = abs(u) <= petit; v[h] = False; s = w * (tau - (u < 0)); s[h] = 0; s[v] = 0; g = s @ Z
        haut = w[h] * (1 - tau) - g + (w[v][:, None] * ((1 - tau) * np.maximum(Z[v], 0) + tau * np.maximum(-Z[v], 0))).sum(axis=0)       # pente de la perte si la droite monte au point j
        bas = w[h] * tau + g + (w[v][:, None] * (tau * np.maximum(Z[v], 0) + (1 - tau) * np.maximum(-Z[v], 0))).sum(axis=0)               # et si elle descend
        m = np.minimum(haut, bas); j = m.argmin()
        if m[j] > -1e-9: return b
        z = Z[:, j] if haut[j] <= bas[j] else -Z[:, j]; k = (u * z > 0) & (w > 0) & ~v; k[h] = False; k = np.flatnonzero(k); t = u[k] / z[k]; o = np.argsort(t, kind="stable"); k = k[o]
        h[j] = k[np.flatnonzero(m[j] + np.cumsum(w[k] * abs(z[k])) >= 0)[0]]          # on avance tant que la perte baisse
def largeur(n): return min(n**(-1 / 3) * 1.959963985**(2 / 3) * (1.5 / (2 * math.pi))**(1 / 3), 0.375)
def mediane(Z, y):                                                   # (8.4) : droite médiane du logarithme ; chaque méthode rend l'estimation et la part de chaque observation (8.5)
    l = np.log(y); h = largeur(len(y)); g = Z @ (quantile(Z, l, 0.5 + h) - quantile(Z, l, 0.5 - h)); f = np.where(g > 0, 2 * h / np.where(g > 0, g, 1), 0); b = quantile(Z, l, 0.5); u = l - Z @ b; return b, Z * np.where(abs(u) < 1e-9, 0, 0.5 - (u < 0))[:, None] @ np.linalg.inv(Z.T @ (Z * f[:, None]))
def logarithme(Z, y): l = np.log(y); b = mco(Z, l); return b, Z * (l - Z @ b)[:, None] @ np.linalg.inv(Z.T @ Z)
def moments(Z, y, lam):                                              # (8.2) : 0 moindres carrés non linéaires, 1 Poisson, 2 gamma ; on part du logarithme, puis de Poisson
    b = mco(Z, np.log(y))
    for l in (1, lam):
        for _ in range(300):
            m = np.exp(Z @ b); d = np.linalg.solve(Z.T @ (Z * (m**(2 - l))[:, None]), Z.T @ (m**(1 - l) * (y - m))); d = d / max(1, 2 * abs(d).max())
            for _ in range(40 if l == 0 else 0):                         # moindres carrés : le pas est coupé en deux tant que la somme des carrés monte
                if ((y - np.exp(Z @ (b + d)))**2).sum() <= ((y - m)**2).sum() * (1 + 1e-12): break
                d = d / 2
            b = b + d
            if abs(d).max() < 1e-13: break
    m = np.exp(Z @ b); return b, Z * (m**(1 - lam) * (y - m))[:, None] @ np.linalg.inv(Z.T @ (Z * (m**(2 - lam) + (lam - 1) * m**(1 - lam) * (y - m))[:, None]))
METHODES = {"carres": lambda Z, y: moments(Z, y, 0), "poisson": lambda Z, y: moments(Z, y, 1), "gamma": lambda Z, y: moments(Z, y, 2), "logarithme": logarithme, "mediane": mediane}
def ecart(p, j): return math.sqrt((p[:, j]**2).sum())
def comparer(a, b, j): return (a[0][j] - b[0][j]) / ecart(a[1] - b[1], j)            # (8.6) et (8.7)
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")
def tableau(nom, Z, y, J):
    E = {k: f(Z, y) for k, f in METHODES.items()}
    for v, j in J.items():
        for k, e in E.items(): sortir(f"{nom}_{v}_{k}", dict(b=e[0][j], ecart=ecart(e[1], j)))
        sortir(f"{nom}_{v}", {"z_" + k: comparer(E[k], E["poisson"], j) for k in E if k != "poisson"})
    return E

y = np.array([1., 2, 3, 4, 20]); a = y - 6; b = np.clip(y - 3.25, -3, 3) / 0.8; d = (a - b) / 5; sortir("main", dict(ecart_moyenne=math.sqrt((a**2).sum()) / 5, ecart_huber=math.sqrt((b**2).sum()) / 5, difference=6 - 3.25, ecart_difference=math.sqrt((d**2).sum()), z=2.75 / math.sqrt((d**2).sum())))      # cinq nombres
A, B = np.array([1., 2, 6]), np.array([2., 6, 10]); Z = np.column_stack([np.ones(6), [0, 0, 0, 1, 1, 1]]); y = np.append(A, B)                                                   # deux groupes : trois méthodes donnent le même rapport
sortir("groupes", dict(moyennes=B.mean() / A.mean(), geometriques=math.exp(np.log(B).mean() - np.log(A).mean()), medianes=np.median(B) / np.median(A), carres=math.exp(moments(Z, y, 0)[0][1]), poisson=math.exp(moments(Z, y, 1)[0][1]), gamma=math.exp(moments(Z, y, 2)[0][1])))

d = np.genfromtxt("../donnees/engel.csv", delimiter=",", names=True); x, y = d["revenu"], d["alimentation"]; n = len(y); l = np.log(x / 1000); Z = np.column_stack([np.ones(n), l]); m = x < x.max(); E = tableau("engel", Z, y, {"tous": 1}); sortir("engel_tous", dict(z_gamma_logarithme=comparer(E["gamma"], E["logarithme"], 1))); tableau("engel", Z[m], y[m], {"sans": 1})      # 235 ménages, avec et sans le plus riche
def gmm(Z, W, y):                                                    # plus de conditions que de paramètres : poids optimaux, à partir de Poisson
    b = moments(Z, y, 1)[0]; h = W * (y - np.exp(Z @ b))[:, None]; V = np.linalg.inv(h.T @ h / len(y))
    for _ in range(100): m = np.exp(Z @ b); D = W.T @ (Z * m[:, None]) / len(y); g = W.T @ (y - m) / len(y); d = np.linalg.solve(D.T @ V @ D, D.T @ V @ g); b = b + d
    g = W.T @ (y - np.exp(Z @ b)) / len(y); return b, math.sqrt(np.linalg.inv(D.T @ V @ D)[1, 1] / len(y)), len(y) * g @ V @ g
for nom, k in (("tous", m | True), ("sans", m)): b, s, J = gmm(Z[k], np.column_stack([Z[k], l[k]**2]), y[k]); sortir("engel_" + nom + "_gmm", dict(b=b[1], ecart=s, J=J))

d = np.genfromtxt("../donnees/wilayas.csv", delimiter=",", names=True, encoding="utf-8", usecols=range(1, 7)); y = d["creations"]; p = d["population"]; tableau("wilayas", np.column_stack([np.ones(48), np.log(p / 1e6), d["analphabetisme"] / 10]), y, {"population": 1, "analphabetisme": 2})      # 48 wilayas : nombre d'entreprises créées

R, n = 1000, 200                                                     # quatre mondes, élasticité vraie 0,8
for monde in ("multiplie", "ajoute", "change", "extremes"):
    F = np.zeros((R, 11))
    for i in range(R):
        l = np.array([2 * u01() for _ in range(n)]); e = normales(n); m = np.exp(1 + 0.8 * l)
        if monde == "multiplie": y = m * np.exp(0.5 * e - 0.125)
        elif monde == "ajoute": y = np.maximum(m + 0.6 * e, 0.01)
        elif monde == "change": s = 0.2 + 0.3 * l; y = m * np.exp(s * e - s * s / 2)
        else: y = m * np.exp(0.2 * e - 0.02) * np.array([10 if u01() < 0.05 else 1 for _ in range(n)])
        Z = np.column_stack([np.ones(n), l]); E = [f(Z, y) for f in METHODES.values()]; b = np.array([q[0][1] for q in E]); F[i] = np.concatenate([b, (b - 0.8)**2, [abs(comparer(E[3], E[1], 1)) > 1.96]])
    f = F.mean(axis=0); sortir(monde, {"moyenne_" + k: f[j] for j, k in enumerate(METHODES)}); sortir(monde, {"erreur_" + k: math.sqrt(f[5 + j]) for j, k in enumerate(METHODES)}); sortir(monde, dict(rejet_ecart=100 * f[10]))

R, n = 2000, 100; F = np.zeros((R, 5))                               # aucun effet : combien de fois trouve-t-on un effet « significatif » ?
for i in range(R):
    l = np.array([2 * u01() for _ in range(n)]); y = np.exp(1 + 0.8 * normales(n)); Z = np.column_stack([np.ones(n), l]); t = []
    for k in ("poisson", "logarithme", "mediane", "gamma", "carres"): b, p = METHODES[k](Z, y); t.append(abs(b[1]) > 1.96 * ecart(p, 1))
    F[i] = np.maximum.accumulate(t)
sortir("recherche", {f"essais_{k + 1}": 100 * v for k, v in enumerate(F.mean(axis=0))})
