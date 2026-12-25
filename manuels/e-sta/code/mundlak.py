# Test de Hausman et approche de Mundlak, équations (5.1) à (5.10) : production, capital et éducation, 143 pays, 1990 à 2019, NumPy
import math
import numpy as np

def moyenne(Z):                                                      # moyenne de l'individu, répétée à chaque date
    return np.repeat(Z.mean(axis=1, keepdims=True), Z.shape[1], axis=1)
def mco(Z, y):                                                       # moindres carrés : coefficients, résidus et (Z'Z)^-1
    A = np.linalg.inv(Z.T @ Z); b = A @ (Z.T @ y); return b, y - Z @ b, A

def variances(Y, X, F=()):                                           # variances intra et inter (4.8) ; X : variables qui bougent, F : variables fixes dans le temps
    N, T = Y.shape; bw, e, A = mco(np.column_stack([(x - moyenne(x)).ravel() for x in X]), (Y - moyenne(Y)).ravel()); su = e @ e / (N * (T - 1) - len(X))
    V = list(X) + list(F); bb, r, _ = mco(np.column_stack([np.ones(N)] + [v.mean(axis=1) for v in V]), Y.mean(axis=1)); return su, max(T * (r @ r) / (N - len(V) - 1), su), bw, bb

def aleatoire(Y, X, F, su, s1):                                      # effets aléatoires (4.6), variances données ; écarts-types classiques et par grappes
    N, T = Y.shape; lam = 1 - math.sqrt(su / s1); q = lambda Z: (Z - lam * moyenne(Z)).ravel(); Z = np.column_stack([q(np.ones((N, T)))] + [q(v) for v in list(X) + list(F)]); b, e, A = mco(Z, q(Y)); n, p = Z.shape
    S = (Z * e[:, None]).reshape(N, T, p).sum(axis=1); return b, su * A, N / (N - 1) * (n - 1) / (n - p) * A @ (S.T @ S) @ A

def mundlak(Y, X, F=()):                                             # on ajoute les moyennes de X (5.6) ; H : Hausman classique (5.4), W : version par grappes (5.9)
    q = len(X); su, s1, bw, bb = variances(Y, X, F); b, V, G = aleatoire(Y, list(X) + [moyenne(x) for x in X], F, su, s1); j = slice(1 + q, 1 + 2 * q); p = b[j]
    return dict(b=b[1:1 + q], pi=p, g=np.sqrt(np.diag(G))[1:1 + q], g_pi=np.sqrt(np.diag(G))[j], z=b[1 + 2 * q:], g_z=np.sqrt(np.diag(G))[1 + 2 * q:], H=p @ np.linalg.solve(V[j, j], p), W=p @ np.linalg.solve(G[j, j], p))

g0 = 20270205
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n):
    return np.array([math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01()) for _ in range(n)])

R = {}; X = np.array([[1.0, 3], [3, 5], [5, 7]]); Y = np.array([[3.0, 7], [5, 5], [7, 9]]); su, s1, bw, bb = variances(Y, [X]); b, V, _ = aleatoire(Y, [X], [], su, s1); m = mundlak(Y, [X])       # calcul à la main : trois individus, deux dates
Sw = ((X - moyenne(X))**2).sum(); Sb = 2 * ((X.mean(axis=1) - 4)**2).sum(); R["main"] = dict(H=(bw[0] - b[1])**2 / (su / Sw - V[1, 1]), H2=(bw[0] - bb[1])**2 / (su / Sw + s1 / Sb), H3=m["H"], b=m["b"][0], pi=m["pi"][0])
d = np.genfromtxt("../donnees/panel.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); tab = lambda c: d[c].astype(float).reshape(144, 30); codes = d["code"][::30]
continent = dict(zip(*[np.genfromtxt("../donnees/pays.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")[c] for c in ("code", "continent")])); g = codes != "VEN"                    # sans le Venezuela (chapitre 2)
y = np.log(tab("pib_vol") / tab("emploi"))[g]; k = np.log(tab("capital_vol") / tab("emploi"))[g]; h = np.log(tab("capital_humain"))[g]; af = np.array([[continent[c] == "Afrique"] * 30 for c in codes[g]]) * 1.0; p = np.log(tab("population")); r = np.log(tab("pib") / tab("population"))
sans = lambda Z: Z - Z.mean(axis=0); id_ = lambda Z: Z               # sans : retire ce qui est commun à l'année
for nom, f, t, Y, X, F in (("k", id_, 30, y, [k], []), ("k_an", sans, 30, y, [k], []), ("kh_an", sans, 30, y, [k, h], []), ("afrique", id_, 30, y, [k], [af]), ("afrique_an", sans, 30, y, [k], [af]), ("T2", id_, 2, y, [k], []), ("T5_an", sans, 5, y, [k], []), ("population", id_, 30, r, [p], []), ("prix", id_, 30, np.log(tab("prix")), [r], [])):
    c = lambda Z: f(Z[:, :t]); m = mundlak(c(Y), [c(x) for x in X], [c(z) for z in F]); R[nom] = dict(b=m["b"][0], pi=m["pi"][0], g_pi=m["g_pi"][0], H=m["H"], W=m["W"])
    if nom == "kh_an": R[nom] |= dict(b_h=m["b"][1], pi_h=m["pi"][1], g_pi_h=m["g_pi"][1])
    if F: R[nom] |= dict(z=m["z"][0], g_z=m["g_z"][0])

def persistant(N, T, phi):                                           # N séries de T dates, variance 1, chacune liée à la date précédente par phi
    Z = normales(N * T).reshape(N, T)
    for t in range(1, T): Z[:, t] = phi * Z[:, t - 1] + math.sqrt(1 - phi * phi) * Z[:, t]
    return Z
def panel(N, T, c, phi):                                             # x : 80 % de variance entre individus ; c : lien entre l'effet et x ; phi : persistance dans le temps ; vraie pente nulle
    z = normales(N); a = c * z + math.sqrt(1 - c * c) * normales(N); X = math.sqrt(0.8) * z[:, None] + math.sqrt(0.2) * persistant(N, T, phi); return a[:, None] + persistant(N, T, phi), X
for nom, N, T, c, phi in (("simple", 50, 10, 0.0, 0.0), ("persistant", 50, 10, 0.0, 0.8), ("faible", 50, 3, 0.2, 0.0), ("fort", 50, 3, 0.5, 0.0)):       # 1 000 panels par cas
    D = np.zeros((1000, 5))
    for i in range(1000):
        Y, X = panel(N, T, c, phi); su, s1, bw, _ = variances(Y, [X]); b, V, G = aleatoire(Y, [X], [], su, s1); m = mundlak(Y, [X]); rejet = m["H"] > 3.8415
        t_a = abs(b[1] / math.sqrt(V[1, 1])) > 1.96; t_f = abs(bw[0]) / math.sqrt(su / ((X - moyenne(X))**2).sum()) > 1.96; D[i] = rejet, m["W"] > 4.0384, t_a, t_f, t_f if rejet else t_a      # seuils : khi-deux à 1 degré, puis Fisher (1, 49)
    R["sim_" + nom] = dict(H=D[:, 0].mean(), W=D[:, 1].mean(), alea=D[:, 2].mean(), fixe=D[:, 3].mean(), deux_etapes=D[:, 4].mean())
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<24} {val:.10g}")
