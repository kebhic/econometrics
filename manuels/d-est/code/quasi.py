# Quasi-vraisemblance et mauvaise spécification, équations (4.1) à (4.9) : quatre comptages, 48 wilayas, revenu de 9 275 ménages et simulation, NumPy
import math
import numpy as np

g0 = 20270414
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def proba(x): return math.erfc(math.sqrt(x / 2))                     # loi du khi-deux, 1 contrainte
V = dict(normale=lambda m: 1 + 0 * m, poisson=lambda m: m, exponentielle=lambda m: m**2)      # la variance que chaque loi suppose
def estimer(y, X, loi):                                              # moyenne exp(x'b) ; pas de Newton sur le score (4.4), limités à 0,5
    b = np.linalg.solve(X.T @ X, X.T @ np.log(np.maximum(y, 1e-9))); n = len(y)
    for _ in range(200):
        m = np.exp(X @ b); w = m / V[loi](m); A = (X * (w * m)[:, None]).T @ X; pas = np.linalg.solve(A, X.T @ (w * (y - m))); pas /= max(1, 2 * abs(pas).max()); b = b + pas
        if abs(pas).max() < 1e-13: break
    m = np.exp(X @ b); w = m / V[loi](m); I = np.linalg.inv((X * (w * m)[:, None]).T @ X); f = ((y - m)**2 / V[loi](m)).sum() / n; s = X * (w * (y - m))[:, None]; e = lambda M: np.sqrt(np.diag(M))
    return b, e(I * (f if loi == "normale" else 1)), e(I * f), e(I @ (s.T @ s) @ I), f, m      # écarts-types : loi, dispersion (4.5), sandwich (4.2)
def mco(y, X): return np.linalg.solve(X.T @ X, X.T @ y)
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<38s} {val:.10g}")

y = np.array([0., 1, 2, 9]); n, m = 4, y.mean(); A, B = 1 / m, ((y / m - 1)**2).mean(); LR = 2 * (y.sum() * math.log(m) - n * (m - 1)); s2 = B / A**2 / n       # quatre comptages, loi de Poisson ; H0 : moyenne 1
sortir("main", dict(moyenne=m, courbure=A, bruit=B, ecart_poisson=math.sqrt(1 / A / n), ecart_sandwich=math.sqrt(s2), wald_poisson=(m - 1)**2 * A * n, wald_sandwich=(m - 1)**2 / s2, rapport=LR, rapport_corrige=LR * A / B))      # (4.6), (4.7)
sortir("fausse", dict(moyenne_lognormale=math.exp(-0.5772156649015329 + math.pi**2 / 12)))      # vraie loi : exponentielle de moyenne 1 ; loi estimée : lognormale

d = np.genfromtxt("../donnees/wilayas.csv", delimiter=",", names=True, encoding="utf-8", usecols=range(1, 7)); y = 1000 * d["creations"] / d["population"]; n, m = len(y), y.mean(); r = (y**2).mean() / m**2; T = n * (r - 2)**2 / 4      # loi exponentielle pour 48 wilayas
sortir("wilayas", dict(moyenne=m, ecart_loi=m / math.sqrt(n), ecart_sandwich=y.std() / math.sqrt(n), plus_de_1=100 * (y > 1).mean(), loi_plus_de_1=100 * math.exp(-1 / m), moins_de_03=100 * (y < 0.3).mean(), loi_moins_de_03=100 * (1 - math.exp(-0.3 / m)), rapport_carres=r, test=T, p_test=proba(T)))      # (4.8), (4.9)

d = np.genfromtxt("../donnees/epargne.csv", delimiter=",", names=True); y = d["revenu"]; a = (d["age"] - 40) / 10; X = np.column_stack([np.ones(len(y)), a, a**2, d["marie"], d["taille"], d["eligible"]]); noms = ("constante", "age", "age2", "couple", "taille", "plan")      # revenu, en milliers de dollars
for loi in V:
    b, e0, e1, e2, f, _ = estimer(y, X, loi); sortir("revenu_" + loi, dict(dispersion=f, **{c + k: v[j] for j, c in enumerate(noms) if j > 2 for k, v in (("", b), ("_loi", e0), ("_quasi", e1), ("_sandwich", e2))}))
b, e0, _, e2, _, _ = estimer(1000 * y, X, "poisson"); sortir("dollars", dict(couple=b[3], couple_loi=e0[3], couple_sandwich=e2[3])); b = mco(np.log(y), X); sortir("logarithme", dict(couple=b[3], taille=b[4], plan=b[5]))      # la même chose en dollars ; puis les moindres carrés du logarithme

def ln_poisson(y, m): return (y * np.log(m) - m).sum()
S = 2000                                                             # simulation : moyenne exp(0,5 + x + 0 z), jamais une vraie loi de Poisson
for monde in (1, 2):
    for n in (100, 400):
        F = np.zeros((S, 13))
        for i in range(S):
            U = np.array([[u01() for _ in range(4)] for _ in range(n)]); x, z = U[:, 0], U[:, 1]; X = np.column_stack([np.ones(n), x, z])
            e = -(np.log(U[:, 2]) + np.log(U[:, 3])) / 2 if monde == 1 else np.exp(np.sqrt(x) * np.sqrt(-2 * np.log(U[:, 2])) * np.cos(2 * math.pi * U[:, 3]) - x / 2); y = np.exp(0.5 + x) * e; L = []
            for loi in V: b, e0, _, e2, _, m = estimer(y, X, loi); L += [b[1], abs(b[1] - 1) < 1.96 * e0[1], abs(b[1] - 1) < 1.96 * e2[1]]
            b, e0, _, e2, _, m = estimer(y, X, "poisson"); LR = 2 * (ln_poisson(y, m) - ln_poisson(y, estimer(y, X[:, :2], "poisson")[5])); F[i] = L + [mco(np.log(y), X)[1], LR > 1.96**2, LR * (e0[2] / e2[2])**2 > 1.96**2, abs(b[2]) > 1.96 * e2[2]]
        f = F.mean(axis=0); t = {}
        for j, loi in enumerate(V): t.update({loi: f[3 * j], loi + "_loi": 100 * f[3 * j + 1], loi + "_sandwich": 100 * f[3 * j + 2]})
        sortir(f"monde{monde}_{n}", dict(**t, logarithme=f[9], rapport=100 * f[10], rapport_corrige=100 * f[11], wald_sandwich=100 * f[12]))
