# Sélection sur observables, équations (3.1) à (3.10) : score, pondération, appariement, estimateur doublement robuste, poids d'entropie, numpy
import math
import numpy as np

g0 = 20270403
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normale(): return math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01())
def mc(X, y): return np.linalg.solve(X.T @ X, X.T @ y)
def logit(X, d):                                                      # score estimé (3.3), algorithme de Newton
    b = np.zeros(X.shape[1])
    for _ in range(50):
        p = 1 / (1 + np.exp(-X @ b)); s = np.linalg.solve((X * (p * (1 - p))[:, None]).T @ X, X.T @ (d - p)); b = b + s
        if np.abs(s).max() < 1e-11: break
    return 1 / (1 + np.exp(-X @ b))
def entropie(X, d):                                                   # poids exp(x'λ) des non-traités (3.9) ; Newton avec pas réduit
    Z = X[:, 1:]; Z = (Z - Z[d == 1].mean(axis=0)) / Z.std(axis=0, ddof=1); Z = Z[d == 0]; l = np.zeros(Z.shape[1])
    f = lambda l: math.log(np.exp(Z @ l).sum())
    for _ in range(100):
        w = np.exp(Z @ l); w = w / w.sum(); g = w @ Z; H = (Z * w[:, None]).T @ Z - np.outer(g, g); s = np.linalg.solve(H, g); t = 1.0
        if np.abs(g).max() < 1e-12: break
        while f(l - t * s) > f(l) - 1e-4 * t * (g @ s) and t > 1e-6: t = t / 2
        l = l - t * s
    return w
def ecart_std(v, d, w): return (v[d == 1].mean() - w @ v[d == 0]) / math.sqrt((v[d == 1].var(ddof=1) + v[d == 0].var(ddof=1)) / 2)      # (3.7)
def voisins(D): m = D.min(); return D <= m + 1e-9                    # plus proches voisins, tous les ex aequo
def traites(X, y, d):                                                 # effet pour les traités, sept façons
    T = d == 1; n = len(y); n1 = T.sum(); p = logit(X, d); m0 = X @ mc(X[~T], y[~T]); w = p[~T] / (1 - p[~T]); w = w / w.sum(); v = entropie(X, d); a = y[T].mean(); c = p[~T]; y0 = y[~T]
    r = dict(brut=a - y0.mean(), regression=(y - m0)[T].mean(), poids=a - w @ y0, entropie=a - v @ y0, score=np.mean([y1 - y0[voisins(np.abs(c - q))].mean() for y1, q in zip(y[T], p[T])]))
    r["double"] = (y - m0)[T].mean() - w @ (y - m0)[~T]; h = np.zeros(n); h[T] = (y - m0)[T] - r["double"]; h[~T] = -(p / (1 - p))[~T] * (y - m0)[~T]     # (3.8), traités ; h : influence de chaque personne
    r["ecart_type"] = h.std(ddof=1) * math.sqrt(n) / n1; r["utiles"] = 1 / (w @ w); r["utiles_entropie"] = 1 / (v @ v); r["score_max"] = p.max(); return r, p, w, v
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")

N = np.array([40.0, 10, 10, 40]); D = np.array([1, 1, 0, 0]); Y = np.array([5.0, 9, 3, 8]); e = np.array([0.8, 0.2, 0.8, 0.2]); moy = lambda w, k: (w * N * Y)[D == k].sum() / (w * N)[D == k].sum(); un = np.ones(4); o = np.where(D == 1, 1, e / (1 - e)); q = np.where(D == 1, 1 / e, 1 / (1 - e))     # cent fermes : petites et grandes, aidées ou non
sortir("main", dict(brut=moy(un, 1) - moy(un, 0), tous=moy(q, 1) - moy(q, 0), aidees=moy(o, 1) - moy(o, 0), utiles=(o * N)[2:].sum() ** 2 / (o * o * N)[2:].sum(), voisins=np.mean([9 - 6, 12 - 11, 10 - 9])))

d = np.genfromtxt("../donnees/formation.csv", delimiter=",", names=True)
def variables(d, avec75=True):
    c = [np.ones(len(d)), d["age"] / 10, d["age"] ** 2 / 100, d["sans_diplome"], d["marie"], d["revenu74"] / 1000, d["revenu74"] == 0]
    return np.column_stack(c + ([d["revenu75"] / 1000, d["revenu75"] == 0] if avec75 else [])).astype(float)
s = d[(d["formation"] == 1) | (d["tirage"] == 0)]; X = variables(s); y = s["revenu78"]; f = s["formation"]; r, p, w, v = traites(X, y, f)     # 185 formés, 15 992 hommes de l'enquête
T = f == 1; Z = np.column_stack([s[k] for k in ("age", "sans_diplome", "marie", "revenu74", "revenu75")]); Z = Z / Z.std(axis=0, ddof=1); m0 = X @ mc(X[~T], y[~T]); y0 = y[~T]; A = []; B = []
for i in np.flatnonzero(T):                                           # appariement sur les variables elles-mêmes (3.6), puis correction
    k = voisins(((Z[~T] - Z[i]) ** 2).sum(axis=1)); A.append(y[i] - y0[k].mean()); B.append(A[-1] - m0[i] + m0[~T][k].mean())
r["variables"] = np.mean(A); r["corrige"] = np.mean(B); r["proches"] = (p[~T] > 0.1).sum(); r["negligeables"] = 100 * (p[~T] < 0.01).mean(); r["formes_sous_1"] = 100 * (p[T] < 0.01).mean(); sortir("formation", r)
un = np.full((~T).sum(), 1 / (~T).sum())
for nom, val in (("age", s["age"]), ("sans_diplome", s["sans_diplome"]), ("marie", s["marie"]), ("revenu74", s["revenu74"]), ("sans_revenu74", X[:, 6]), ("revenu75", s["revenu75"]), ("sans_revenu75", X[:, 8])):
    sortir("equilibre_" + nom, dict(avant=ecart_std(val, f, un), poids=ecart_std(val, f, w), entropie=abs(ecart_std(val, f, v)) < 1e-9))
t = traites(variables(s, False), s["revenu75"], f)[0]; sortir("placebo", {k: t[k] for k in ("brut", "poids", "double", "ecart_type")})     # effet « sur » 1975, avant la formation
z = d[d["formation"] == 0]; t = traites(variables(z), z["revenu78"], z["tirage"])[0]; sortir("sans_formation", {k: t[k] for k in ("brut", "poids", "double", "ecart_type")})     # 260 candidats non formés contre l'enquête : le vrai effet est nul

d = np.genfromtxt("../donnees/epargne.csv", delimiter=",", names=True); y = d["patrimoine"]; f = d["eligible"]; T = f == 1; n = len(y)                                      # 9 275 ménages, plan d'épargne de l'employeur
X = np.column_stack([np.ones(n), d["revenu"] / 10, d["revenu"] ** 2 / 1000, d["age"] / 10, d["age"] ** 2 / 100, d["marie"], d["taille"]]); r, p, w, v = traites(X, y, f); r["score_min"] = p.min(); r["part"] = 100 * T.mean(); sortir("epargne", r)
un = np.full((~T).sum(), 1 / (~T).sum())
for k in ("revenu", "age", "marie", "taille"): sortir("epargne_" + k, dict(avec=d[k][T].mean(), sans=d[k][~T].mean(), avant=ecart_std(d[k], f, un), poids=ecart_std(d[k], f, w)))
m1 = X @ mc(X[T], y[T]); m0 = X @ mc(X[~T], y[~T]); h = m1 - m0 + f * (y - m1) / p - (1 - f) * (y - m0) / (1 - p); hajek = (y / p)[T].sum() / (1 / p)[T].sum() - (y / (1 - p))[~T].sum() / (1 / (1 - p))[~T].sum()     # (3.4) et (3.8), tous les ménages
sortir("tous", dict(regression=(m1 - m0).mean(), poids=hajek, double=h.mean(), ecart_type=h.std(ddof=1) / math.sqrt(n)))
for i, (a, b) in enumerate(((0, 20), (20, 30), (30, 40), (40, 60), (60, 999))): k = (d["revenu"] >= a) & (d["revenu"] < b); sortir(f"tranche{i + 1}", dict(menages=k.sum(), effet=h[k].mean(), ecart_type=h[k].std(ddof=1) / math.sqrt(k.sum())))

F = []                                                                # 400 échantillons de 500 personnes ; effet 1 ; x et x² comptent ; le modèle faux oublie x²
for _ in range(400):
    x = np.array([4 * u01() - 2 for _ in range(500)]); q = 1 / (1 + np.exp(0.5 - 0.5 * x - 0.3 * x ** 2)); f = np.array([1.0 if u01() < a else 0.0 for a in q]); y = f + x + x ** 2 + np.array([normale() for _ in range(500)]); T = f == 1; M = []; E = []
    for X in (np.column_stack([np.ones(500), x, x ** 2]), np.column_stack([np.ones(500), x])): M.append((X @ mc(X[T], y[T]), X @ mc(X[~T], y[~T]))); E.append(logit(X, f))
    F.append([y[T].mean() - y[~T].mean()] + [(a - b).mean() for a, b in M] + [(y / p)[T].sum() / (1 / p)[T].sum() - (y / (1 - p))[~T].sum() / (1 / (1 - p))[~T].sum() for p in E] + [(a - b + f * (y - a) / p - (1 - f) * (y - b) / (1 - p)).mean() for a, b in M for p in E])
F = np.array(F)
for j, c in enumerate(("brut", "regression_juste", "regression_fausse", "poids_justes", "poids_faux", "double_juste_juste", "double_juste_faux", "double_faux_juste", "double_faux_faux")): sortir("sim", {c: F[:, j].mean(), c + "_dispersion": F[:, j].std()})
