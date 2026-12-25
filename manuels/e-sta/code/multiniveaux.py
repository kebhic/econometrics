# Modèles multiniveaux, équations (7.1) à (7.9) : trois niveaux, pentes par pays, estimation rapprochée, prévision, simulations, NumPy
import math
import numpy as np

def pentes(Y, X):                                                    # une régression par individu : pente, variance (7.3)
    x = X - X.mean(axis=1, keepdims=True); z = Y - Y.mean(axis=1, keepdims=True); S = (x**2).sum(axis=1); b = (x * z).sum(axis=1) / S
    return b, ((z - b[:, None] * x)**2).sum(axis=1) / (Y.shape[1] - 2) / S
def ajuste(b, v, t, Z):                                              # moindres carrés pondérés par 1 / (tau2 + v), et dérivée de la vraisemblance restreinte
    w = 1 / (t + v); A = np.linalg.inv((Z * w[:, None]).T @ Z); g = A @ (Z.T @ (w * b)); r = b - Z @ g
    return w.sum() - np.trace(A @ ((Z * (w**2)[:, None]).T @ Z)) - (w**2 * r**2).sum(), g, np.sqrt(np.diag(A))
def reml(b, v, Z=None):                                              # variance des pentes par vraisemblance restreinte : on cherche le zéro de la dérivée par dichotomie
    Z = np.ones((len(b), 1)) if Z is None else Z; bas, haut = 0.0, 10 * b.var(ddof=1)
    if ajuste(b, v, 0.0, Z)[0] >= 0: haut = 0.0
    for _ in range(80 if haut > 0 else 0):
        m = (bas + haut) / 2; bas, haut = (m, haut) if ajuste(b, v, m, Z)[0] < 0 else (bas, m)
    t = (bas + haut) / 2; return (t, *ajuste(b, v, t, Z)[1:])
def rapprocher(b, v, t, m):                                             # (7.6)
    p = t / (t + v); return p * b + (1 - p) * m, p

R = {}; b = np.array([0.2, 0.2, 0.5, 1.1]); v = np.array([0.04, 0.04, 0.04, 0.12])                             # calcul à la main : quatre pays
t = b.var(ddof=1) - v.mean(); _, m, e = ajuste(b, v, t, np.ones((4, 1))); r, p = rapprocher(b, v, t, m[0]); R["main"] = dict(tau2=t, moyenne=m[0], ecart_type=e[0], poids_A=p[0], poids_D=p[3], rapprochee_A=r[0], rapprochee_C=r[2], rapprochee_D=r[3])
d = np.genfromtxt("../donnees/panel.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); tab = lambda c: d[c].astype(float).reshape(144, 30); g = d["code"][::30] != "VEN"; codes = list(d["code"][::30][g])   # sans le Venezuela (chapitre 2)
q = np.genfromtxt("../donnees/pays.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); continent = dict(zip(q["code"], q["continent"])); ou = np.array([continent[c] for c in codes])
y = np.log(tab("pib_vol") / tab("emploi"))[g]; k = np.log(tab("capital_vol") / tab("emploi"))[g]; h = np.log(tab("capital_humain"))[g]; l = np.log(tab("emploi"))[g]; N = 143
def niveaux(Z):                                                      # parts de la variance : continent, pays, temps (7.2)
    T = Z.shape[1]; m = Z.mean(axis=1); G = [np.where(ou == c)[0] for c in sorted(set(ou))]; J = len(G); s = ((Z - m[:, None])**2).sum() / (N * (T - 1))
    P = T * sum(((m[i] - m[i].mean())**2).sum() for i in G) / (N - J); C = T * sum(len(i) * (m[i].mean() - m.mean())**2 for i in G) / (J - 1); n0 = (N - sum(len(i)**2 for i in G) / N) / (J - 1)
    p = max(0, (P - s) / T); c = max(0, (C - P) / (T * n0)); return dict(continent=c / (c + p + s), pays=p / (c + p + s), temps=s / (c + p + s))
for nom, Z in (("production", y), ("capital", k), ("education", h), ("croissance", np.diff(y))): R["niveaux_" + nom] = niveaux(Z)

variation = lambda Z: np.diff(Z) - np.diff(Z).mean(axis=0)           # variation annuelle, moins la moyenne mondiale de l'année
dy, dk, dl = variation(y), variation(k), variation(l); b, v = pentes(dy, dk); t, m, e = reml(b, v); r, p = rapprocher(b, v, t, m[0]); intra = lambda Z: Z - Z.mean(axis=1, keepdims=True)
R["pentes"] = dict(moyenne=m[0], ecart_type=e[0], tau=math.sqrt(t), tau_swamy=math.sqrt(b.var(ddof=1) - v.mean()), effets_fixes=(intra(dk) * dy).sum() / (intra(dk)**2).sum(), dispersion_propres=b.std(ddof=1), dispersion_rapprochees=r.std(ddof=1), negatives_propres=(b < 0).sum(), negatives_rapprochees=(r < 0).sum(), bas=m[0] - 1.96 * math.sqrt(t), haut=m[0] + 1.96 * math.sqrt(t))
for c in ("DZA", "MAR", "CHN", "RUS", "CAF"): i = codes.index(c); R["pays_" + c] = dict(propre=b[i], ecart_type=math.sqrt(v[i]), poids=p[i], rapprochee=r[i])
a = h.mean(axis=1); th, gh, eh = reml(b, v, np.column_stack([np.ones(N), a - a.mean()])); R["education"] = dict(pente=gh[1], ecart_type=eh[1], tau=math.sqrt(th))                        # la pente dépend-elle de l'éducation du pays ? (7.8)
part = dl.var(axis=1) / dk.var(axis=1); i = codes.index("DZA"); separe = lambda j: (lambda A, z: (lambda c: (c[0], math.sqrt(((z - A @ c)**2).sum() / (len(z) - 2 - len(z) // 29) * np.linalg.inv(A.T @ A)[0, 0])))(np.linalg.lstsq(A, z, rcond=None)[0]))(np.column_stack([intra(dk + dl)[j].ravel(), intra(dl)[j].ravel()]), intra(dy + dl)[j].ravel())
R["emploi"] = dict(part_mediane=np.median(part), part_DZA=part[i], pente_DZA=separe([i])[0], ecart_type_DZA=separe([i])[1], pente_tous=separe(range(N))[0])                               # emploi séparé : production totale sur capital total et emploi
b1, v1 = pentes(dy[:, :15], dk[:, :15]); b2, _ = pentes(dy[:, 15:], dk[:, 15:]); t1, m1, _ = reml(b1, v1); erreur = lambda c: 100 * math.sqrt(((intra(dy[:, 15:]) - np.reshape(c, (-1, 1)) * intra(dk[:, 15:]))**2).mean())
R["prevision"] = dict(propre=erreur(b1), commune=erreur(m1[0]), rapprochee=erreur(rapprocher(b1, v1, t1, m1[0])[0]), aucune=erreur(0.0), correlation=np.corrcoef(b1, b2)[0, 1])                 # pentes de 1991 à 2005, erreurs de 2006 à 2019

g0 = 20270207
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n):
    return np.array([math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01()) for _ in range(n)])
for nom, N, T, tau in (("court", 50, 8, 0.3), ("long", 50, 29, 0.3), ("identiques", 50, 8, 0.0), ("cinq_groupes", 5, 8, 0.3)):                                                          # 500 panels par cas ; pente moyenne 0,5 ; erreurs de variance 1
    D = np.zeros((500, 4))
    for i in range(500):
        X = normales(N * T).reshape(N, T); c = 0.5 + tau * normales(N); b, v = pentes(c[:, None] * X + normales(N * T).reshape(N, T), X); t, m, _ = reml(b, v)
        D[i] = [((b - c)**2).mean(), ((m[0] - c)**2).mean(), ((rapprocher(b, v, t, m[0])[0] - c)**2).mean(), t == 0]
    D = D.mean(axis=0); R["sim_" + nom] = dict(propre=math.sqrt(D[0]), commune=math.sqrt(D[1]), rapprochee=math.sqrt(D[2]), tau_nul=D[3])
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<28} {val:.10g}")
