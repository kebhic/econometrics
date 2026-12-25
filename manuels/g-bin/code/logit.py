# Logit et probit, équations (2.1) à (2.9) : maximum de vraisemblance par la méthode de Newton, rapports de cotes, tests, séparation, simulations, NumPy
import math
import numpy as np

Phi = np.vectorize(lambda z: 0.5 * math.erfc(-z / math.sqrt(2)))
def courbe(z, loi):                                                  # probabilité, probabilité du non, pente de la courbe : (2.2) et (2.3)
    if loi == "logit": p = 1 / (1 + np.exp(-z)); q = 1 / (1 + np.exp(z)); return p, q, p * q
    return Phi(z), Phi(-z), np.exp(-z * z / 2) / math.sqrt(2 * math.pi)
def estime(y, X, loi="logit"):                                       # Newton (2.8) ; rend les coefficients, les écarts-types, la log-vraisemblance, les probabilités, l'effet moyen
    b = np.zeros(X.shape[1])
    for _ in range(100):
        p, q, f = courbe(X @ b, loi); w = f * f / (p * q); pas = np.linalg.solve((X * w[:, None]).T @ X, X.T @ (f * (y - p) / (p * q))); b = b + pas
        if np.abs(pas).max() < 1e-11: break
    p, q, f = courbe(X @ b, loi); V = np.linalg.inv((X * (f * f / (p * q))[:, None]).T @ X)
    return b, np.sqrt(np.diag(V)), np.log(np.where(y == 1, p, q)).sum(), p, f.mean() * b
avec = lambda *c: np.column_stack([np.ones(len(c[0])), *c])          # ajoute la constante
nulle = lambda y: len(y) * (y.mean() * math.log(y.mean()) + (1 - y.mean()) * math.log(1 - y.mean()))                                # log-vraisemblance avec la seule constante

R = {}; x = np.repeat([0.0, 1], [20, 10]); y = np.array([1.0] * 16 + [0] * 4 + [1] * 5 + [0] * 5)                                   # calcul à la main : vingt femmes sans jeune enfant, dix avec
b, e, v, _, _ = estime(y, avec(x)); q, *_ = estime(y, avec(x), "probit"); R["main"] = dict(constante=b[0], pente=b[1], ecart_type=e[1], rapport_cotes=math.exp(b[1]), LR=2 * (v - nulle(y)), probit_constante=q[0], probit_pente=q[1])

d = np.genfromtxt("../donnees/activite.csv", delimiter=",", names=True); y = d["activite"]; noms = d.dtype.names[1:]; X = avec(*[d[v] for v in noms], d["experience"]**2); cles = ("constante", *noms, "experience2")   # activité de 753 femmes mariées, 1975
bl, el, vl, pl, ml = estime(y, X); bp, _, vp, pp, mp = estime(y, X, "probit"); R["logit"] = dict(zip(cles, bl)); R["ecart"] = dict(zip(cles, el)); R["probit"] = dict(zip(cles, bp))
R["activite"] = dict(vrais_logit=vl, vrais_probit=vp, vrais_nulle=nulle(y), LR=2 * (vl - nulle(y)), ecart_max=np.abs(pl - pp).max(), minimum=pl.min(), maximum=pl.max(), effet_logit=ml[1], effet_probit=mp[1])

d = np.genfromtxt("../donnees/credit.csv", delimiter=",", names=True); y, x = d["refus"], d["charges"]; b, e, v, p, m = estime(y, avec(x)); bornes = (0, 0.2, 0.3, 0.4, 0.5, 9)                                         # 2 380 demandes de crédit, Boston, 1990
G = [(x >= bornes[j]) & (x < bornes[j + 1]) for j in range(5)]
R["credit"] = dict(constante=b[0], pente=b[1], ecart_type=e[1], probit_pente=estime(y, avec(x), "probit")[0][1], effet_moyen=m[1], moitie=-b[0] / b[1], maximum=p.max(), vrais=v) | {f"prevue_{j + 1}": p[g].mean() for j, g in enumerate(G)}
T = np.column_stack([g * 1.0 for g in G]); R["credit"]["LR_forme"] = 2 * (estime(y, np.column_stack([T, x]))[2] - v)               # la courbe suffit-elle ? on ajoute quatre indicatrices de tranche (2.9)

g0 = 20270302
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def tirage(n, loi):                                                  # normale centrée réduite, ou exponentielle moins un
    return np.array([math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01()) if loi == "normale" else -math.log(u01()) - 1 for _ in range(n)])
for nom, n, a, c, loi in (("petit", 50, 0.0, 1.0, "normale"), ("petit_fort", 30, 0.0, 3.0, "normale"), ("grand", 500, 0.0, 1.0, "normale"), ("asymetrique_rare", 500, -3.5, 1.0, "asymetrique")):                      # 500 échantillons ; la vraie courbe est un logit
    B, E, M, S = [], [], [], 0
    for _ in range(500):
        x = tirage(n, loi); y = (np.array([u01() for _ in range(n)]) < 1 / (1 + np.exp(-a - c * x))) * 1.0
        if y.min() == y.max() or x[y == 0].max() < x[y == 1].min() or x[y == 1].max() < x[y == 0].min(): S += 1; continue          # séparation : le maximum n'existe pas
        b, e, _, _, m = estime(y, avec(x)); B.append(b[1]); E.append(e[1]); M.append(m[1])
    B = np.array(B); R["sim_" + nom] = dict(separation=S / 500, pente=B.mean(), mediane=np.median(B), couverture=np.mean(np.abs(B - c) < 1.96 * np.array(E)), effet_moyen=np.mean(M))
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<34} {val:.10g}")
