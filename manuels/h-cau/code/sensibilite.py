# Analyse de sensibilité, équations (10.1) à (10.10) : exemples à la main, plan d'épargne, wilayas d'Algérie, rapport de risques, paires, cause cachée simulée, NumPy
import math
import numpy as np

g0 = 20270410
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normale(): return math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01())
def scr(y, X): e = y - X @ np.linalg.solve(X.T @ X, X.T @ y); return e @ e      # somme des carrés des résidus
def pente(y, d, X):                                                  # pente de d, écart-type classique, degrés de liberté, R² du modèle
    D = d - X @ np.linalg.solve(X.T @ X, X.T @ d); b = D @ y / (D @ D); s = scr(y, np.column_stack([X, d])); v = len(y) - X.shape[1] - 1; return b, math.sqrt(s / v / (D @ D)), v, 1 - s / ((y - y.mean())**2).sum()
def ajuster(b, se, v, ry, rd): return b - math.copysign(se * math.sqrt(v * ry * rd / (1 - rd)), b), se * math.sqrt((1 - ry) / (1 - rd) * v / (v - 1))     # (10.3) et (10.4)
def robustesse(f): return 0.5 * (math.sqrt(f**4 + 4 * f**2) - f**2) if f > 0 else 0.0     # (10.5)
def visible(y, d, X, j):                                             # force d'une variable connue : colonnes j de X
    R = np.delete(X, j, axis=1); return 1 - scr(y, np.column_stack([X, d])) / scr(y, np.column_stack([R, d])), 1 - scr(d, X) / scr(d, R)
def cachee(k, ry, rd): a = k * rd / (1 - rd); z = k * rd**2 / ((1 - k * rd) * (1 - rd)); return ((math.sqrt(k) + math.sqrt(z)) / math.sqrt(1 - z))**2 * ry / (1 - ry), a     # (10.7) : k fois plus forte
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")
def bilan(nom, y, d, X, T):                                          # T : valeur critique au seuil de 5 %
    b, se, v, r2 = pente(y, d, X); f = abs(b / se) / math.sqrt(v); sortir(nom, dict(effet=b, ecart_type=se, t=b / se, libertes=v, r2=r2, r2_partiel=f**2 / (1 + f**2), robustesse=robustesse(f), robustesse_5=robustesse(f - T / math.sqrt(v - 1)))); return b, se, v

b, se = ajuster(10, 2, 100, 0.2, 0.1); f = 5 / 10; sortir("main", dict(biais=10 - b, effet=b, ecart_type=se, robustesse=robustesse(f), oster_1=8 - 2 * 0.15 / 0.3, oster_zero=8 * 0.3 / (2 * 0.15), e_2=2 + math.sqrt(2), e_9=9 + math.sqrt(72)))
def paires(n, k, G): p = G / (1 + G); return sum(math.comb(n, i) * p**i * (1 - p)**(n - i) for i in range(k, n + 1))     # (10.10)
def limite(n, k):
    a, b = 1.0, 100.0
    for _ in range(80): m = (a + b) / 2; a, b = (m, b) if paires(n, k, m) < 0.05 else (a, m)
    return a
sortir("paires", dict(sans=paires(10, 9, 1), double=paires(10, 9, 2), limite=limite(10, 9), limite_100=limite(100, 90)))

d = np.genfromtxt("../donnees/epargne.csv", delimiter=",", names=True); y = d["patrimoine"]; e = d["eligible"]; un = np.ones(len(y))                                        # 9 275 ménages, plan d'épargne de l'employeur
X = np.column_stack([un, d["revenu"] / 10, d["revenu"]**2 / 1000, d["age"] / 10, d["age"]**2 / 100, d["marie"], d["taille"]]); b0, s0, _, r0 = pente(y, e, un[:, None]); sortir("epargne_brut", dict(effet=b0, ecart_type=s0, r2=r0)); b, se, v = bilan("epargne", y, e, X, 1.96); r1 = pente(y, e, X)[3]
D = e - X @ np.linalg.solve(X.T @ X, X.T @ e); W = np.column_stack([X, e]); u = y - W @ np.linalg.solve(W.T @ W, W.T @ y); sortir("epargne", dict(ecart_robuste=math.sqrt(((D * u)**2).sum() * len(y) / v) / (D @ D)))
for nom, j in (("revenu", [1, 2]), ("age", [3, 4]), ("marie", [5]), ("taille", [6])):
    ry, rd = visible(y, e, X, j); sortir("epargne_" + nom, dict(r2_y=ry, r2_d=rd))
    for k in (1, 2): c, a = cachee(k, ry, rd); h, t = ajuster(b, se, v, c, a); sortir(f"epargne_{nom}_{k}", dict(r2_y=c, r2_d=a, effet=h, ecart_type=t))
ry, rd = visible(y, e, X, [1, 2]); a, z = 0.0, 1.0
for _ in range(80): m = (a + z) / 2; a, z = (m, z) if ajuster(b, se, v, *cachee(m, ry, rd))[0] > 0 else (a, m)
sortir("epargne_revenu", dict(force_zero=a))
for nom, M in (("prudent", 1.3 * r1), ("maximum", 1.0)): sortir("oster_" + nom, dict(r2_max=M, effet=b - (b0 - b) * (M - r1) / (r1 - r0), delta=b * (r1 - r0) / ((b0 - b) * (M - r1))))     # (10.8)

d = np.genfromtxt("../donnees/wilayas.csv", delimiter=",", names=True, encoding="utf-8", usecols=range(1, 7)); y = 100 * np.log(1000 * d["creations"] / d["population"]); e = d["analphabetisme"]; un = np.ones(48)     # 48 wilayas : entreprises créées en 2021 pour 1 000 habitants, logarithme fois 100
X = np.column_stack([un, d["urbanisation"]]); b, se, v = bilan("wilayas", y, e, X, 2.0153675744); ry, rd = visible(y, e, X, [1]); sortir("wilayas_urbanisation", dict(r2_y=ry, r2_d=rd))
for k in (1, 2): c, a = cachee(k, ry, rd); h, t = ajuster(b, se, v, c, a); sortir(f"wilayas_urbanisation_{k}", dict(r2_y=c, r2_d=a, effet=h, ecart_type=t))
Z = np.column_stack([X, d["littoral"]]); ry, rd = visible(y, e, Z, [2]); h, t = ajuster(b, se, v, ry, rd); sortir("littoral", dict(r2_y=ry, r2_d=rd, prevu=h, prevu_ecart_type=t))      # la formule (10.3) retrouve exactement la régression
for nom, W in (("simple", un[:, None]), ("littoral", Z), ("sud", np.column_stack([X, d["sud"]])), ("tout", np.column_stack([Z, d["sud"], np.log(d["population"])]))): h = pente(y, e, W); sortir("wilayas_avec_" + nom, dict(effet=h[0], ecart_type=h[1]))

R = 1000; n = 300                                                    # une cause visible x, une cause cachée u, k fois plus forte ; règle : on résiste à une cause aussi forte que x
for k, tau in ((0, 0), (0.5, 0), (1, 0), (2, 0), (0, 0.3), (1, 0.3)):
    F = np.zeros((R, 3))
    for r in range(R):
        x = np.array([normale() for _ in range(n)]); u = np.array([normale() for _ in range(n)]); D = 0.4 * x + 0.4 * math.sqrt(k) * u + np.array([normale() for _ in range(n)]); Y = tau * D + 0.4 * x + 0.4 * math.sqrt(k) * u + np.array([normale() for _ in range(n)])
        X = np.column_stack([np.ones(n), x]); b, se, v, _ = pente(Y, D, X); h, t = ajuster(b, se, v, *cachee(1, *visible(Y, D, X, [1]))); F[r] = b, abs(b) > 1.968 * se, h * b > 0 and abs(h) > 1.968 * t
    sortir(f"sim_{k:g}_{tau:g}", dict(effet=round(F[:, 0].mean(), 8), habituel=100 * F[:, 1].mean(), resiste=100 * F[:, 2].mean()))
