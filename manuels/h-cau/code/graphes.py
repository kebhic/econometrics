# Résultats potentiels et graphes causaux, équations (1.1) à (1.8) : décomposition d'un écart, formule de la porte arrière, quatre graphes simulés, NumPy
import math
import numpy as np

R = {}; y1, y0, d = np.array([5.0, 6, 4, 7, 8, 6]), np.array([2.0, 3, 1, 6, 7, 5]), np.array([1, 1, 1, 0, 0, 0])                          # six personnes dont on verrait tout
t = y1 - y0; T, C = d == 1, d == 0; R["main"] = dict(moyen=t.mean(), traites=t[T].mean(), autres=t[C].mean(), ecart=y1[T].mean() - y0[C].mean(), depart=y0[T].mean() - y0[C].mean(), effets=C.mean() * (t[T].mean() - t[C].mean()))
m1, m0, n1, n0 = np.array([5.0, 9]), np.array([3.0, 8]), np.array([40, 10]), np.array([10, 40]); n = n1 + n0                          # cent fermes, petites puis grandes
R["ferme"] = dict(ecart=(m1 * n1).sum() / n1.sum() - (m0 * n0).sum() / n0.sum(), moyen=((m1 - m0) * n).sum() / n.sum(), traites=((m1 - m0) * n1).sum() / n1.sum())

g = np.genfromtxt("../donnees/admissions.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); F, H = g["femme"] == 1, g["femme"] == 0; n, a = g["candidats"] * 1.0, g["admis"] * 1.0; p = a / n    # 4 526 candidatures, six départements
pf, ph = a[F].sum() / n[F].sum(), a[H].sum() / n[H].sum(); w = (n[F] + n[H]) / n.sum(); v = p * (1 - p) / n
R["admission"] = dict(femmes=100 * pf, hommes=100 * ph, ecart=100 * (pf - ph), erreur=100 * math.sqrt(pf * (1 - pf) / n[F].sum() + ph * (1 - ph) / n[H].sum()), a_departement_egal=100 * (w * (p[F] - p[H])).sum(), erreur_egal=100 * math.sqrt((w**2 * (v[F] + v[H])).sum()))
for k, x in enumerate("ABCDEF"): R["dep_" + x] = dict(femmes=100 * p[F][k], hommes=100 * p[H][k], part_femmes=100 * n[F][k] / n[F].sum(), part_hommes=100 * n[H][k] / n[H].sum())

g = np.genfromtxt("../donnees/formation.csv", delimiter=",", names=True); y = g["revenu78"]; T = g["formation"] == 1; groupes = {"tirage": (g["formation"] == 0) & (g["tirage"] == 1), "enquete": g["tirage"] == 0}    # 185 hommes formés, 260 candidats non tirés, 15 992 hommes d'une enquête
classe = lambda v, bornes: np.digitize(v, bornes); age, r74, r75 = classe(g["age"], [22, 27, 35]), classe(g["revenu74"], [1, 5000, 10000]), classe(g["revenu75"], [1, 3000, 8000])
portes = {"aucune": 0 * age, "profil": age + 10 * g["sans_diplome"] + 100 * g["marie"], "revenus": r74 + 10 * r75, "toutes": age + 10 * g["sans_diplome"] + 100 * g["marie"] + 1000 * r74 + 10000 * r75}
for nom, C in groupes.items():
    R[nom] = {}
    for porte, s in portes.items():                                  # effet pour les formés (1.6) : écart dans chaque case, pesé par le nombre de formés
        cases = [k for k in np.unique(s[T]) if (s[C] == k).any()]; q = np.array([(s[T] == k).sum() for k in cases]); e = np.array([y[T & (s == k)].mean() - y[C & (s == k)].mean() for k in cases]); R[nom] |= {porte: (q * e).sum() / q.sum(), porte + "_compares": q.sum(), porte + "_cases": len(cases)}
    v = lambda G: y[G].var(ddof=1) / G.sum(); R[nom]["erreur_aucune"] = math.sqrt(v(T) + v(C))
    k = np.unique(portes["revenus"][T]); s = portes["revenus"]; R[nom]["erreur_revenus"] = math.sqrt(sum(((T & (s == j)).sum() / T.sum())**2 * (v(T & (s == j)) + v(C & (s == j))) for j in k if (T & (s == j)).sum() > 1 and (C & (s == j)).sum() > 1))
for j, x in (("formes", T), ("tires", groupes["tirage"]), ("enquete", groupes["enquete"])): R["avant_" + j] = dict(revenu74=g["revenu74"][x].mean(), revenu75=g["revenu75"][x].mean(), sans_revenu=100 * (g["revenu74"][x] == 0).mean())

g0 = 20270401
def suite(k):                                                        # k nombres de loi normale
    global g0
    u = np.empty(2 * k)
    for i in range(2 * k): g0 = (g0 * 1664525 + 1013904223) % 4294967296; u[i] = (g0 + 0.5) / 4294967296
    return np.sqrt(-2 * np.log(u[::2])) * np.cos(2 * math.pi * u[1::2])
pente = lambda y, *X: np.linalg.lstsq(np.column_stack([np.ones(len(y)), *X]), y, rcond=None)[0][1]
B = np.zeros((200, 8))
for i in range(200):                                                 # 200 fois 500 observations ; vrai effet total : 1 ; sans contrôle, puis avec
    e = suite(2500).reshape(500, 5); x = e[:, 0]; d = x + e[:, 1]; y = d + x + e[:, 2]; r = [pente(y, d), pente(y, d, x)]                                                  # fourche : x agit sur d et sur y
    d = e[:, 0]; m = d + e[:, 1]; y = m + e[:, 2]; r += [pente(y, d), pente(y, d, m)]                                                          # chaîne : d agit par m
    d = e[:, 0]; y = d + e[:, 1]; c = d + y + e[:, 2]; r += [pente(y, d), pente(y, d, c)]                                                      # collision : d et y agissent sur c
    d = e[:, 0] + e[:, 1]; y = d + e[:, 2] + e[:, 3]; x = e[:, 0] + e[:, 2] + e[:, 4]; B[i] = r + [pente(y, d), pente(y, d, x)]                  # forme en M : x vient avant d, mais c'est une collision
R["sim"] = dict(zip([a + b for a in ("fourche", "chaine", "collision", "forme_m") for b in ("", "_controle")], B.mean(axis=0)))
for nom, t in R.items():
    for c, val in t.items(): print(f"{nom + '_' + c:<34} {val:.10g}")
