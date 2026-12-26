# Différences de différences, équations (4.1) à (4.9) : quatre moyennes, panel à effets fixes, étude d'événement, permutation, fausses lois, numpy
import math
import numpy as np

g0 = 20270404
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def tirer(n, k):                                                     # k groupes tirés au sort parmi n, sans remise
    v = list(range(n))
    for i in range(k): j = i + int(u01() * (n - i)); v[i], v[j] = v[j], v[i]
    return v[:k]
def ecart(v, T): return v[T].mean() - v[~T].mean()
def neyman(v, T): return math.sqrt(v[T].var(ddof=1) / T.sum() + v[~T].var(ddof=1) / (~T).sum())                                        # (2.2), appliquée aux variations
def variation(Y, P): return Y[:, P].mean(axis=1) - Y[:, ~P].mean(axis=1)                                                               # (4.6) : un nombre par groupe
def permutation(v, T, B):                                            # (4.9)
    t = abs(ecart(v, T)); n = len(v); k = int(T.sum()); s = v.sum(); c = 0
    for _ in range(B): m = v[tirer(n, k)].sum(); c += abs(m / k - (s - m) / (n - k)) >= t - 1e-9
    return c / B
def panel(Y, T, P):                                                  # (4.5) : effets fixes de groupe et de date ; écart-type naïf, puis par groupe
    N, K = Y.shape; D = np.outer(T - T.mean(), P - P.mean()); Z = Y - Y.mean(axis=1, keepdims=True) - Y.mean(axis=0) + Y.mean(); q = (D * D).sum(); b = (D * Z).sum() / q; r = Z - b * D
    return b, math.sqrt((r * r).sum() / (N * K - N - K) / q), math.sqrt((((D * r).sum(axis=1)) ** 2).sum() * N / (N - 1)) / q
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")

a = np.array([6.0, 4, 5, 1, 3, 2]); T = np.array([True] * 3 + [False] * 3)
sortir("main", dict(double=(52 - 40) - (57 - 50), niveaux=(30 - 20) - (50 - 40), logarithmes=math.log(30 / 20) - math.log(50 / 40), groupes=ecart(a, T), groupes_ecart_type=neyman(a, T)))

d = np.genfromtxt("../donnees/accidents.csv", delimiter=",", names=True)
for nom, k in (("kentucky", 1), ("michigan", 0)):                    # accidents du travail : hauts et bas salaires, avant et après la hausse du plafond
    s = d[d["kentucky"] == k]; G = s["haut_salaire"] == 1; A = s["apres"] == 1; r = dict(dossiers=len(s))
    for c, y in (("log", np.log(s["duree"])), ("semaines", s["duree"]), ("indemnite", s["indemnite"])):
        C = [y[G & A], y[G & ~A], y[~G & A], y[~G & ~A]]; m = [q.mean() for q in C]; r[c] = (m[0] - m[1]) - (m[2] - m[3]); r[c + "_ecart_type"] = math.sqrt(sum(q.var(ddof=1) / len(q) for q in C))     # (4.1)
        r.update({f"{c}_{n}": v for n, v in zip(("haut_apres", "haut_avant", "bas_apres", "bas_avant"), m)})
    sortir(nom, r)

L = np.genfromtxt("../donnees/dons.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); E = sorted({q["etat"] for q in L}); Y = np.zeros((27, 6))                          # don d'organes : 27 États, six trimestres ; la Californie change au quatrième
for q in L: Y[E.index(q["etat"]), int(q["trimestre"]) - 1] = float(q["taux"])
T = np.array([e == "California" for e in E]); P = np.arange(6) >= 3; v = variation(Y, P); b, naif, groupe = panel(Y, T, P); autres = np.array([v[i] - np.delete(v, i).mean() for i in range(27)]); s = v[~T].std(ddof=1)
sortir("dons", dict(avant=Y[T][:, ~P].mean(), apres=Y[T][:, P].mean(), autres_avant=Y[~T][:, ~P].mean(), autres_apres=Y[~T][:, P].mean(), double=b, naif=naif, par_groupe=groupe, etats_plus_loin=(np.abs(autres) >= abs(b) - 1e-9).sum(), p_permutation=(np.abs(autres) >= abs(b) - 1e-9).mean(), dispersion_autres=s, ecart_type_un_seul=s * math.sqrt(1 + 1 / 26)))
sortir("dons", {f"trimestre{j + 1}": ecart(Y[:, j] - Y[:, 2], T) for j in range(6)})                                                   # (4.7)

L = np.genfromtxt("../donnees/creations.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); W = sorted({q["wilaya"] for q in L}); A = sorted({int(q["annee"]) for q in L}); C = np.zeros((48, len(A))); T = np.zeros(48, bool)
for q in L: i = W.index(q["wilaya"]); C[i, A.index(int(q["annee"]))] = float(q["creations"]); T[i] = q["sud"] == 1
A = np.array(A); g = A != 2020; C = C[:, g]; A = A[g]; Y = np.log(C); P = A >= 2013; v = variation(Y, P); b, naif, groupe = panel(Y, T, P)      # créations d'entreprises : dix wilayas du Sud et 38 autres ; 2020 est retirée
w = variation(C, P); sortir("sud", dict(double=ecart(v, T), panel=b, naif=naif, par_groupe=groupe, ecart_type=neyman(v, T), p_permutation=permutation(v, T, 4000), niveaux=ecart(w, T), niveaux_ecart_type=neyman(w, T), sud_avant=C[T][:, ~P].mean(), sud_apres=C[T][:, P].mean(), autres_avant=C[~T][:, ~P].mean(), autres_apres=C[~T][:, P].mean()))
for j, an in enumerate(A): z = Y[:, j] - Y[:, A == 2012][:, 0]; sortir(f"annee{an}", dict(ecart=ecart(z, T), ecart_type=neyman(z, T)) if an != 2012 else dict(ecart=0.0, ecart_type=0.0))

Y = Y[:, A <= 2014]; A = A[A <= 2014]; R = np.zeros(3); B = 2000                                                                       # fausses lois : dix wilayas et une date au hasard, 2003 à 2014
for _ in range(B):
    T = np.zeros(48, bool); T[tirer(48, 10)] = True; P = A >= 2006 + int(u01() * 6); b, naif, groupe = panel(Y, T, P); v = variation(Y, P); R += [abs(b / naif) > 1.96, abs(b / groupe) > 2.01, abs(ecart(v, T) / neyman(v, T)) > 2.01]
sortir("fausses_lois", dict(zip(("naif", "par_groupe", "variations"), 100 * R / B)))

d = np.genfromtxt("../donnees/formation.csv", delimiter=",", names=True); s = d[(d["formation"] == 1) | (d["tirage"] == 0)]; T = s["formation"] == 1; f = s["formation"]                                   # la formation du chapitre 3 : comparer des variations
X = np.column_stack([np.ones(len(s)), s["age"] / 10, s["age"] ** 2 / 100, s["sans_diplome"], s["marie"], s["revenu74"] / 1000, s["revenu74"] == 0]).astype(float); beta = np.zeros(7)
for _ in range(50):
    p = 1 / (1 + np.exp(-X @ beta)); h = np.linalg.solve((X * (p * (1 - p))[:, None]).T @ X, X.T @ (f - p)); beta = beta + h
    if np.abs(h).max() < 1e-11: break
p = 1 / (1 + np.exp(-X @ beta)); w = p[~T] / (1 - p[~T]); w = w / w.sum()
def conditionnel(y):                                                 # (4.8) : la formule double du chapitre 3, appliquée à une variation
    r = y - X @ np.linalg.solve(X[~T].T @ X[~T], X[~T].T @ y[~T]); e = r[T].mean() - w @ r[~T]; h = np.where(T, r - e, -p / (1 - p) * r); return e, h.std(ddof=1) * math.sqrt(len(y)) / T.sum()
y = s["revenu78"] - s["revenu75"]; e, q = conditionnel(y); sortir("formation", dict(passe=ecart(s["revenu75"] - s["revenu74"], T), double=ecart(y, T), conditionnel=e, conditionnel_ecart_type=q))
