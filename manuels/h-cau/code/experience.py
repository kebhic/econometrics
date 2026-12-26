# Expériences randomisées, équations (2.1) à (2.9) : variance de Neyman, test de Fisher par permutation, contrôles, taille d'échantillon, hameaux, départs, NumPy
import math
import numpy as np

g0 = 20270402
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normale(): return math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01())
def tirer(n, k):                                                     # k personnes tirées au sort parmi n, sans remise
    v = list(range(n))
    for i in range(k): j = i + int(u01() * (n - i)); v[i], v[j] = v[j], v[i]
    return np.array(v[:k])
def ecart(y, T): return y[T].mean() - y[~T].mean()                   # (2.1)
def neyman(y, T): return math.sqrt(y[T].var(ddof=1) / T.sum() + y[~T].var(ddof=1) / (~T).sum())       # (2.2), sans le dernier terme
def permutation(y, T, B):                                            # part des tirages au moins aussi extrêmes (2.3)
    t, n, k, c = abs(ecart(y, T)), len(y), T.sum(), 0
    for _ in range(B): m = y[tirer(n, k)].sum(); c += abs(m / k - (y.sum() - m) / (n - k)) >= t - 1e-9
    return c / B
def mc(y, X, g=None):                                                # moindres carrés ; écarts-types robustes, ou groupés par g
    A = np.linalg.inv(X.T @ X); b = A @ X.T @ y; S = X * (y - X @ b)[:, None]; n, k = X.shape
    if g is not None: G = len(np.unique(g)); S = np.array([S[g == j].sum(axis=0) for j in np.unique(g)]); c = G / (G - 1) * (n - 1) / (n - k)
    else: c = n / (n - k)
    return b, np.sqrt(np.diag(c * A @ S.T @ S @ A))

R = {}; y, T = np.array([9.0, 7, 8, 5, 6, 4]), np.array([1, 1, 1, 0, 0, 0]) == 1; Z = 1.96 + 0.84                                   # six personnes ; puis trois calculs de taille
from itertools import combinations
C = [y[list(c)].mean() - y[[i for i in range(6) if i not in c]].mean() for c in combinations(range(6), 3)]
R["main"] = dict(ecart=ecart(y, T), ecart_type=neyman(y, T), tirages=len(C), p=np.mean([abs(c) >= 3 - 1e-9 for c in C]), taille=4 * 0.24 * Z**2 / 0.1**2, taille_hameaux=4 * 0.24 * Z**2 / 0.1**2 * (1 + 8 * 0.07), rognage=(0.90 - 0.75) / 0.90)

d = np.genfromtxt("../donnees/formation.csv", delimiter=",", names=True); d = d[d["tirage"] == 1]; y, T = d["revenu78"], d["formation"] == 1; n = len(y)                                                  # 445 candidats à une formation, tirés au sort
X = np.column_stack([d["age"], d["sans_diplome"], d["marie"], d["revenu74"] / 1000, d["revenu75"] / 1000]); X = X - X.mean(axis=0); D = T * 1.0; b, e = mc(y, np.column_stack([np.ones(n), D, X, D[:, None] * X]))   # (2.4)
s = neyman(y, T); R["formation"] = dict(effet=ecart(y, T), ecart_type=s, t=ecart(y, T) / s, p_permutation=permutation(y, T, 4000), ajuste=b[1], ecart_ajuste=e[1], detectable=Z * s, sans_revenu_formes=100 * (y[T] == 0).mean(), sans_revenu_autres=100 * (y[~T] == 0).mean())
for nom, v in (("age", d["age"]), ("sans_diplome", d["sans_diplome"]), ("marie", d["marie"]), ("revenu74", d["revenu74"]), ("revenu75", d["revenu75"])): R["equilibre_" + nom] = dict(formes=v[T].mean(), autres=v[~T].mean(), t=ecart(v, T) / neyman(v, T))

d = np.genfromtxt("../donnees/assurance.csv", delimiter=",", names=True); y, D, h = d["achat"], d["defaut"], d["hameau"].astype(int); n = len(y); un = np.ones(n); T = D == 1; J = np.unique(h); m = np.array([(h == j).sum() for j in J]); G = len(J)      # 1 410 riziculteurs, 166 hameaux
b, e = mc(y, np.column_stack([un, D])); _, c = mc(y, np.column_stack([un, D]), h); mj = np.array([y[h == j].mean() for j in J]); entre = (m * (mj - y.mean())**2).sum() / (G - 1); dans = sum(((y[h == j] - y[h == j].mean())**2).sum() for j in J) / (n - G); m0 = (n - (m**2).sum() / n) / (G - 1); rho = (entre - dans) / (entre + (m0 - 1) * dans)
Tj = np.array([T[h == j][0] for j in J]); S = np.array([y[h == j].sum() for j in J]); t0, k, extreme = abs(ecart(y, T)), Tj.sum(), 0
for _ in range(4000): i = tirer(G, k); a, q = S[i].sum(), m[i].sum(); extreme += abs(a / q - (S.sum() - a) / (n - q)) >= t0 - 1e-9          # on tire au sort des hameaux, pas des personnes
b2, c2 = mc(y, np.column_stack([un, D, d["proches"]]), h); b3, c3 = mc(d["proches"], np.column_stack([un, D]), h)
R["assurance"] = dict(sans=100 * y[~T].mean(), avec=100 * y[T].mean(), effet=100 * b[1], simple=100 * e[1], hameaux=100 * c[1], p_permutation=extreme / 4000, rho=rho, taille=n / G, plan=(c[1] / e[1])**2, plan_formule=1 + ((m**2).sum() / n - 1) * rho, proches=100 * b3[1], ecart_proches=100 * c3[1], avec_controle=100 * b2[1], ecart_controle=100 * c2[1], detectable=100 * Z * c[1])
for v in ("catastrophe", "prudence", "seance_longue"): q, r = mc(d[v], np.column_stack([un, D]), h); R["equilibre_" + v] = dict(avec=d[v][T].mean(), sans=d[v][~T].mean(), t=q[1] / r[1])

d = np.genfromtxt("../donnees/suivi.csv", delimiter=",", names=True); T, V = d["petite"] == 1, d["revu"] == 1; y = d["note_an1"]; r1, r0 = V[T].mean(), V[~T].mean(); q = (r1 - r0) / r1; a = np.sort(y[T & V]); k = int(q * len(a)); w = y[~T & V].mean()      # 5 786 élèves, un an après
R["suivi"] = dict(revus_petites=100 * r1, revus_autres=100 * r0, rognage=100 * q, retires=k, effet=a.mean() - w, ecart_type=neyman(y[V], T[V]), bas=a[:len(a) - k].mean() - w, haut=a[k:].mean() - w, note_revus=d["note"][V].mean(), note_partis=d["note"][~V].mean())

F = np.zeros((400, 6))
for i in range(400):                                                 # 400 expériences de 60 personnes ; effet 1 ; une variable x connue avant explique la moitié du reste
    x = np.array([normale() for _ in range(60)]); y0 = x + np.array([normale() for _ in range(60)]); D = np.zeros(60); D[tirer(60, 30)] = 1; o = np.argsort(x, kind="stable"); B = np.zeros(60)
    for j in range(0, 60, 2): B[o[j + int(u01() < 0.5)]] = 1            # par paires : deux voisins de x, un seul traité
    y1, y2 = y0 + D, y0 + B; F[i, 0], F[i, 1], F[i, 2] = ecart(y1, D == 1), mc(y1, np.column_stack([np.ones(60), D, x]))[0][1], ecart(y2, B == 1); F[i, 3:] = F[i, :3]**2
f = F.mean(axis=0); R["sim"] = {a + b: v for j, a in enumerate(("simple", "controle", "paires")) for b, v in (("", f[j]), ("_dispersion", math.sqrt(f[j + 3] - f[j]**2)))}
P = lambda z: 0.5 * math.erfc(-z / math.sqrt(2)); dens = lambda z: math.exp(-z * z / 2) / math.sqrt(2 * math.pi)
for n in (100, 400, 800, 1600): s = 2 / math.sqrt(n); z = 0.2 / s; p1, p2 = 1 - P(1.96 - z), P(-1.96 - z); R[f"taille_{n}"] = dict(puissance=100 * (p1 + p2), exageration=((0.2 * p1 + s * dens(1.96 - z)) - (0.2 * p2 - s * dens(-1.96 - z))) / (p1 + p2) / 0.2, mauvais_signe=100 * p2 / (p1 + p2))      # effet vrai : 0,2 écart-type
for nom, t in R.items():
    for c, val in t.items(): print(f"{nom + '_' + c:<34} {val:.10g}")
