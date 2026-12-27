# Instruments de type shift-share, équations (9.1) à (9.9) : deux régions, choc chinois, équation par secteur, poids de Rotemberg, microcrédit en Algérie, faux chocs, NumPy
import math
import numpy as np

g0 = 20270409
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normale(): return math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01())
def groupes(v, g): u, i = np.unique(g, return_inverse=True); s = np.zeros(len(u)); np.add.at(s, i, v); return s
def residu(v, C, w): return v - C @ np.linalg.solve(C.T @ (C * w[:, None]), C.T @ (w * v))
def iv(y, x, z, C, w, g):                                            # (9.4) : effet, écart-type groupé par g, première étape
    y, x, z = (residu(v, C, w) for v in (y, x, z)); d = w @ (z * x); b = w @ (z * y) / d; e = y - b * x; return b, math.sqrt((groupes(w * z * e, g)**2).sum()) / abs(d), d / (w @ z**2)
def par_secteur(g, s, y, x, T, c):                                   # (9.5) et (9.7) : même effet, calculé avec les secteurs ; écart-type groupé par famille de secteurs c
    m = lambda v: v - sum((T == t) * (s[T == t] @ v[T == t]) / s[T == t].sum() for t in np.unique(T)); h = m(g); d = s @ (h * x); b = s @ (h * y) / d; return b, math.sqrt((groupes(s * h * m(y - b * x), c)**2).sum()) / abs(d)
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")

P = np.array([[0.6, 0.1], [0.2, 0.3]]); G = np.array([10., 2]); z = P @ G; y = np.array([-4., -1]); x = np.array([5., 2]); a, b = y - y.mean(), x - x.mean(); s = P.mean(axis=0); ya, xa = P.T @ a / 2 / s, P.T @ b / 2 / s                    # deux régions, deux secteurs
sortir("main", dict(z_a=z[0], z_b=z[1], effet=(z @ a) / (z @ b), poids_textile=s[0], y_textile=ya[0], x_textile=xa[0], y_machines=ya[1], x_machines=xa[1], par_secteur=(s * G) @ ya / ((s * G) @ xa)))

d = np.genfromtxt("../donnees/chine_regions.csv", delimiter=",", names=True); t = (d["periode"] == 2) * 1.0; w = d["poids"]; S = d["part_secteurs"]; y, x, z = d["emploi"], d["imports"], d["instrument"]; e = d["etat"]                         # importations chinoises et emploi industriel, 722 zones, deux périodes
un = np.column_stack([np.ones(len(t)), t]); C = np.column_stack([un] + [d[c] for c in ("part_industrie", "etudes", "etrangers", "femmes", "routine", "delocalisable")] + [d["division"] == k for k in range(2, 10)])
b, s, _ = iv(y, x, x, C, w, e); sortir("chine_mco", dict(effet=b, ecart_type=s))
for nom, c in (("simple", un), ("etude", C), ("parts", np.column_stack([C, S])), ("parts_periode", np.column_stack([C, S, S * t]))): b, s, f = iv(y, x, z, c, w, e); sortir("chine_" + nom, dict(effet=b, ecart_type=s, premiere=f, fisher=(f / iv(x, z, z, c, w, e)[1])**2))
q = np.genfromtxt("../donnees/chine_secteurs.csv", delimiter=",", names=True); g, s, T = q["choc"], q["poids"], q["periode"]; fam = np.floor(q["secteur"] / 10); sortir("secteurs", dict(nombre=len(g), familles=len(np.unique(fam)), utiles=s.sum()**2 / (s**2).sum()))
for k in "ab": b, v = par_secteur(g, s, q["emploi_" + k], q["imports_" + k], T, fam); sortir("secteurs_" + k, dict(brut=(s * g) @ q["emploi_" + k] / ((s * g) @ q["imports_" + k]), effet=b, ecart_type=v))
A = s * g * q["imports_b"]; A /= A.sum(); sortir("rotemberg", dict(somme=A.sum(), negatifs=A[A < 0].sum()))                                                                                                                              # (9.6)
for k in (3571, 3944, 3651, 3661, 3577): i = q["secteur"] == k; sortir(f"rotemberg_{k}", dict(poids=A[i].sum(), effet=(s * g * q["emploi_b"])[i].sum() / (s * g * q["imports_b"])[i].sum()))
i = ~np.isin(q["secteur"], (3571, 3944, 3651)); b, v = par_secteur(g[i], s[i], q["emploi_b"][i], q["imports_b"][i], T[i], fam[i]); sortir("secteurs_sans_trois", dict(effet=b, ecart_type=v))

d = np.genfromtxt("../donnees/angem.csv", delimiter=",", skip_header=1, usecols=range(1, 15)); V0, V1 = d[:, :7], d[:, 7:]; P = V0 / V0.sum(axis=1)[:, None]; N = V1.sum() / V0.sum() - 1; G = V1.sum(axis=0) / V0.sum(axis=0) - 1; y = V1.sum(axis=1) / V0.sum(axis=1) - 1     # microcrédits de l'ANGEM, 48 wilayas, 7 secteurs, 2013 et 2014
z = P @ G; L = (P * ((V1.sum(axis=0) - V1) / (V0.sum(axis=0) - V0) - 1)).sum(axis=1); c = V0.sum(axis=0) / V0.sum(); sortir("angem", dict(national=100 * N, agriculture=100 * G[0], petite_industrie=100 * G[1], services=100 * G[3], commerce=100 * G[5], min=100 * y.min(), max=100 * y.max(), prevu_min=100 * z.min(), prevu_max=100 * z.max(), utiles=1 / (c @ c)))
for i, n in ((5, "bejaia"), (15, "alger"), (1, "chlef"), (32, "illizi")): sortir("angem_" + n, dict(croissance=100 * y[i], structure=100 * (z[i] - N), local=100 * (y[i] - z[i])))
for n, v in (("prevu", z), ("sans_soi", L)): X = np.column_stack([np.ones(48), v]); M = np.linalg.inv(X.T @ X); h = M @ X.T @ y; r = y - X @ h; sortir("angem_" + n, dict(pente=h[1], ecart_type=math.sqrt((M @ (X.T * r**2) @ X @ M)[1, 1] * 48 / 46), r2=100 * (1 - r @ r / ((y - y.mean()) @ (y - y.mean())))))

R = 200; B = 1000                                                    # faux chocs : aucun effet, mais les régions aux mêmes secteurs ont les mêmes erreurs
for K in (10, 50, 200):
    P = np.array([[-math.log(u01()) * (u01() < 0.5) for _ in range(K)] for _ in range(R)]) + 1e-9; P /= P.sum(axis=1)[:, None]; s = P.mean(axis=0); F = np.zeros((B, 2))
    for b in range(B):
        nu = np.array([normale() for _ in range(K)]); g = np.array([normale() for _ in range(K)]); e = np.array([normale() for _ in range(R)]); k = math.sqrt(K); y = k * P @ nu + 0.5 * e; z = k * P @ g; y -= y.mean(); z -= z.mean(); h = z @ y / (z @ z); r = y - h * z; F[b, 0] = abs(h) > 1.96 * math.sqrt(((z * r)**2).sum() * R / (R - 2)) / (z @ z)
        F[b, 1] = abs(h) > 1.96 * math.sqrt((((g - s @ g / s.sum()) * k * (P.T @ r))**2).sum()) / (z @ z)
    sortir(f"faux_{K}", dict(habituel=100 * F[:, 0].mean(), par_secteur=100 * F[:, 1].mean()))
