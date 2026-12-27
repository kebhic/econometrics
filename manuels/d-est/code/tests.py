# Tests de Wald, du score et du rapport de vraisemblance, équations (3.1) à (3.7) : un crédit sur vingt, trois durées, loi gamma pour 48 wilayas, logit et simulation, NumPy
import math
import numpy as np

g0 = 20270413
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def digamma(x):                                                      # dérivée de ln Gamma : on monte jusqu'à 12, puis série
    s = 0.0
    while x < 12: s -= 1 / x; x += 1
    z = 1 / x**2; return s + math.log(x) - 0.5 / x - z * (1 / 12 - z * (1 / 120 - z * (1 / 252 - z * (1 / 240 - z / 132))))
def trigamma(x):
    s = 0.0
    while x < 12: s += 1 / x**2; x += 1
    z = 1 / x**2; return s + 1 / x + z / 2 + z / x * (1 / 6 - z * (1 / 30 - z * (1 / 42 - z * (1 / 30 - z * 5 / 66))))
def proba(x, q=1): return math.erfc(math.sqrt(x / 2)) if q == 1 else math.exp(-x / 2)      # loi du khi-deux, 1 ou 2 contraintes
def couper(f, a, b):                                                 # f change de signe entre a et b : on coupe en deux
    for _ in range(200):
        c = (a + b) / 2
        if (f(a) > 0) == (f(c) > 0): a = c
        else: b = c
    return (a + b) / 2
def forme(c):                                                        # gamma : maximum de vraisemblance de la forme k, avec c = ln(moyenne) - moyenne des ln
    k = 0.5 / c
    for _ in range(100):
        v = 1 / (1 / k + (-c + math.log(k) - digamma(k)) / (k**2 * (1 / k - trigamma(k)))); fin = abs(v - k) < 1e-14 * k; k = v
        if fin: break
    return k
def ecart_lr(k, c, n): return 2 * n * (k * math.log(k) - (k - 1) * (1 + c) - math.lgamma(k))      # 2 [l(k) - l(1)], la moyenne étant estimée
def trois(c, n):                                                     # H0 : k = 1, c'est-à-dire la loi exponentielle
    k = forme(c); V = 1 / (n * (trigamma(k) - 1 / k)); return k, V, (k - 1)**2 / V, math.log(k)**2 * k**2 / V, (1 / k - 1)**2 * k**4 / V, n * (-digamma(1) - c)**2 / (trigamma(1) - 1), ecart_lr(k, c, n)      # (3.2), (3.3), (3.1)
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")

n, x, q = 20, 6, 0.5; p = x / n; l = lambda v: x * math.log(v) + (n - x) * math.log(1 - v); r = 1.96**2                     # 6 crédits acceptés sur 20 ; H0 : une chance sur deux
W, S, R = (p - q)**2 / (p * (1 - p) / n), (p - q)**2 / (q * (1 - q) / n), 2 * (l(p) - l(q)); e = 1.96 * math.sqrt(p * (1 - p) / n); c = (p + r / 2 / n) / (1 + r / n); h = 1.96 * math.sqrt(p * (1 - p) / n + r / 4 / n**2) / (1 + r / n); g = lambda v: 2 * (l(p) - l(v)) - r
sortir("credit", dict(wald=W, score=S, rapport=R, p_wald=proba(W), p_score=proba(S), p_rapport=proba(R), p_exacte=2 * sum(math.comb(n, i) for i in range(x + 1)) / 2**n, wald_bas=p - e, wald_haut=p + e, score_bas=c - h, score_haut=c + h, rapport_bas=couper(g, 1e-9, p), rapport_haut=couper(g, p, 1 - 1e-9)))      # (3.6)

y = np.array([2., 3, 7]); m = y.mean(); t = 1 / m; l = lambda a: 3 * math.log(a) - a * y.sum(); sortir("durees", dict(wald_taux=(t - 1 / 8)**2 / (t**2 / 3), wald_duree=(m - 8)**2 / (m**2 / 3), score=(3 * 8 - y.sum())**2 / (3 * 8**2), rapport=2 * (l(t) - l(1 / 8))))      # H0 : 8 mois en moyenne

d = np.genfromtxt("../donnees/wilayas.csv", delimiter=",", names=True, encoding="utf-8", usecols=range(1, 7)); y = 1000 * d["creations"] / d["population"]; n = len(y); c = math.log(y.mean()) - np.log(y).mean()      # la loi exponentielle suffit-elle ?
k, V, W, Wl, Wi, S, R = trois(c, n); g = lambda v: R - ecart_lr(v, c, n) - r
sortir("forme", dict(valeur=k, ecart_type=math.sqrt(V), wald=W, wald_log=Wl, wald_inverse=Wi, score=S, rapport=R, p_wald=proba(W), p_score=proba(S), p_rapport=proba(R), wald_bas=k - 1.96 * math.sqrt(V), wald_haut=k + 1.96 * math.sqrt(V), rapport_bas=couper(g, 1, k), rapport_haut=couper(g, k, 50)))
def vuong(y):                                                        # lognormale contre gamma : deux lois non emboîtées, (3.7)
    z, m = np.log(y), y.mean(); u, s = z.mean(), z.std(); k = forme(math.log(m) - u); D = -0.5 * math.log(2 * math.pi) - math.log(s) - (z - u)**2 / (2 * s**2) - z - (k * math.log(k / m) + (k - 1) * z - k * y / m - math.lgamma(k)); v = math.sqrt(len(y)) * D.mean() / D.std(); return dict(ecart=D.sum(), plus_grand=D.max(), statistique=v, p=proba(v**2))
sortir("vuong", vuong(y)); sortir("vuong_sans", vuong(y[y < y.max()]))      # la seconde ligne retire Tipaza

d = np.genfromtxt("../donnees/epargne.csv", delimiter=",", names=True); y = d["eligible"]; a, b = d["revenu"] / 10, d["age"] / 10; X0 = np.column_stack([np.ones(len(y)), a, a**2, b, b**2])      # logit : l'employeur propose-t-il un plan d'épargne ?
def logit(X):
    t = np.zeros(X.shape[1])
    for _ in range(50):
        p = 1 / (1 + np.exp(-X @ t)); I = (X * (p * (1 - p))[:, None]).T @ X; pas = np.linalg.solve(I, X.T @ (y - p)); t = t + pas
        if abs(pas).max() < 1e-13: break
    v = X @ t; return t, np.linalg.inv(I), (y * v - np.log1p(np.exp(v))).sum(), 1 / (1 + np.exp(-v))
t0, _, l0, p0 = logit(X0)
for nom, v in (("couple", ["marie"]), ("taille", ["taille"]), ("deux", ["marie", "taille"])):
    X = np.column_stack([X0] + [d[c] for c in v]); q = len(v); t, V, l1, _ = logit(X); s = X.T @ (y - p0); I = (X * (p0 * (1 - p0))[:, None]).T @ X; W, S, R = t[-q:] @ np.linalg.solve(V[-q:, -q:], t[-q:]), s @ np.linalg.solve(I, s), 2 * (l1 - l0); sortir("logit_" + nom, dict(wald=W, score=S, rapport=R, p_rapport=proba(R, q)))
for j, c in ((-2, "couple"), (-1, "taille")): sortir("logit_deux_" + c, dict(valeur=t[j], ecart_type=math.sqrt(V[j, j]), wald=t[j]**2 / V[j, j], cote=100 * (math.exp(t[j]) - 1)))

T = 5000                                                             # simulation : H0 vraie (exponentielle), puis fausse (gamma de forme 2)
for h, nom in ((1, "niveau"), (2, "puissance")):
    for n in ((10, 50, 200) if h == 1 else (10, 50)):
        F = np.zeros((T, 4))
        for i in range(T): x = np.array([-sum(math.log(u01()) for _ in range(h)) for _ in range(n)]); s = trois(math.log(x.mean()) - np.log(x).mean(), n); F[i] = s[2], s[3], s[5], s[6]
        f = 100 * (F > 1.96**2).mean(axis=0); sortir(f"{nom}_{n}", dict(wald=f[0], wald_log=f[1], score=f[2], rapport=f[3]))
        if h == 1: sortir(f"seuil_{n}", dict(wald=np.sort(F[:, 0])[4750], rapport=np.sort(F[:, 3])[4750]))
