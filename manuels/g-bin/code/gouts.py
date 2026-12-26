# Probit multinomial et logit mixte, équations (6.1) à (6.9) : simulateur GHK, suites de Halton, vraisemblance simulée, goûts de chaque personne, simulations, NumPy
import math
from statistics import NormalDist
import numpy as np

PHI, INV = np.vectorize(lambda z: 0.5 * math.erfc(-z / math.sqrt(2)), otypes=[float]), np.vectorize(NormalDist().inv_cdf, otypes=[float])
def halton(p, n):                                                    # n termes de la suite de Halton de base p, après les 50 premiers
    r = []
    for i in range(51, n + 51):
        f, x = 1.0, 0.0
        while i > 0: f /= p; x += f * (i % p); i //= p
        r.append(x)
    return np.array(r)
def sommet(fonction, t, h=1e-4):                                     # maximum par la méthode de Newton ; fonction rend la valeur et le score ; dérivée seconde par différences du score
    k = len(t); courbure = lambda t: np.array([(fonction(t + e)[1] - fonction(t - e)[1]) / (2 * h) for e in np.eye(k) * h]); l, g = fonction(t)
    for _ in range(100):
        H = courbure(t); pas = np.linalg.solve(H + H.T, -2 * g); a = 1.0
        if pas @ g < 0: pas = g / np.abs(g).max() / 5                  # le sommet n'est pas dans cette direction : on suit la pente
        while True:
            u = t + a * pas; m, q = fonction(u)
            if m >= l - 1e-9 or a < 1e-8: break
            a /= 2
        t, l, g = u, m, q
        if np.abs(a * pas).max() < 1e-9: break
    H = courbure(t); return t, np.linalg.inv(-(H + H.T) / 2), l
def ghk(v, S, u):                                                    # probabilité (6.6) que le premier choix gagne ; v : utilités, le choix étudié en premier ; S : covariances ; u : tirages
    J = v.shape[1]; D = np.hstack([-np.ones((J - 1, 1)), np.eye(J - 1)]); C = np.linalg.cholesky(D @ S @ D.T); a = -v @ D.T; P, e = np.ones(u.shape[:2]), []
    for m in range(J - 1):
        F = PHI((a[:, [m]] - sum(C[m, q] * e[q] for q in range(m))) / C[m, m]); P = P * F
        if m < J - 2: e.append(INV(F * u[:, :, m]))
    return P.mean(axis=1)
def panel(y, X, g, Z):                                               # vraisemblance simulée (6.7) ; X : écarts entre A et B ; g : personne ; Z : tirages, personnes par tirages par variable ; le premier coefficient est fixe
    k, n, s = X.shape[1], g.max() + 1, 2.0 * y - 1; coupe = np.flatnonzero(np.r_[True, np.diff(g) > 0]); somme = lambda M: np.add.reduceat(M, coupe, axis=0)
    def fonction(t, tout=False):
        v = (X @ t[:k])[:, None] + sum(t[k + j] * X[:, [j + 1]] * Z[g, :, j] for j in range(k - 1)); v = s[:, None] * v; L = somme(-np.logaddexp(0, -v)); m = L.max(axis=1, keepdims=True); w = np.exp(L - m); q = w.mean(axis=1); w = w / w.sum(axis=1, keepdims=True)
        e = s[:, None] / (1 + np.exp(v)) * w[g]; G = np.column_stack([somme(e.sum(axis=1)[:, None] * X)] + [somme(((e * Z[g, :, j]).sum(axis=1) * X[:, j + 1])[:, None]) for j in range(k - 1)]); l = (np.log(q) + m[:, 0]).sum()
        return (l, G, w) if tout else (l, G.sum(axis=0))
    return fonction
def tirages(n, R, k): return np.stack([INV(halton(p, n * R)).reshape(n, R) for p in (2, 3, 5)[:k]], axis=2)

R = {}; S = np.eye(3); S[1, 2] = S[2, 1] = 0.5; z = np.zeros((1, 3)); u = np.array([0.4, 0.8]).reshape(1, 2, 1)                                                     # calcul à la main : une voiture, deux bus de corrélation 0,5
R["main"] = dict(tirage_1=ghk(z, S, u[:, :1])[0], tirage_2=ghk(z, S, u[:, 1:])[0], moyenne=ghk(z, S, u)[0], exact=0.25 + math.asin(0.75) / (2 * math.pi), mille=ghk(z, S, halton(2, 1000).reshape(1, 1000, 1))[0], une_fois=(0.8 + 0.3) / 2, deux_fois=(0.8**2 + 0.3**2) / 2, carre=((0.8 + 0.3) / 2)**2)
d = np.genfromtxt("../donnees/transport.csv", delimiter=",", names=True); M = ("avion", "train", "bus", "voiture"); y = d["choix"].astype(int) - 1; n = len(y); V = lambda nom, c: np.column_stack([d[f"{nom}_{m}"] for m in M]) / c          # probit multinomial : 210 voyages du chapitre 5
K = np.zeros((n, 4, 3)); K[:, [0, 1, 2], [0, 1, 2]] = 1; Z = np.zeros((n, 4, 1)); Z[:, 0, 0] = d["revenu"] / 10; X = np.concatenate([K, V("attente", 60)[..., None], V("cout", 10)[..., None], V("duree", 60)[..., None], Z], axis=2); u = np.stack([halton(p, n * 100).reshape(n, 100) for p in (2, 3)], axis=2)
def probit(libre):                                                   # erreurs de variance 1 ; corrélation rho entre train, bus et voiture ; score par différences
    def ln(t):
        S = np.eye(4); S[1:, 1:] += t[7] * (1 - np.eye(3)) if libre else 0; v = X @ t[:7]; P = np.zeros(n)
        for j in range(4): i, o = y == j, [j] + [k for k in range(4) if k != j]; P[i] = ghk(v[i][:, o], S[np.ix_(o, o)], u[i])
        return np.log(P)
    t = np.array([2.0, 2, 2, -3, -0.1, -0.1, 0.1] + [0.3] * libre); l = ln(t).sum()
    for _ in range(300):                                             # pas de Berndt, Hall, Hall et Hausman : les scores des personnes remplacent la dérivée seconde
        G = np.column_stack([(ln(t + e) - ln(t - e)) / 2e-4 for e in np.eye(len(t)) * 1e-4]); W = np.linalg.inv(G.T @ G); pas = W @ G.sum(axis=0); a = 1.0
        while (libre and not -0.4 < (t + a * pas)[7] < 0.99) or (ln(t + a * pas).sum() < l - 1e-9 and a > 1e-8): a /= 2
        t = t + a * pas; l = ln(t).sum()
        if np.abs(a * pas).max() < 1e-10: break
    return t, np.sqrt(np.diag(W)), l
noms = ("c_avion", "c_train", "c_bus", "attente", "cout", "duree", "revenu_avion", "rho"); t0, _, l0 = probit(False); t, e, l = probit(True); R["probit"] = dict(zip(noms, t)) | dict(vrais=l, vrais_sans=l0, LR=2 * (l - l0), valeur=10 * t[5] / t[4]); R["ecart_probit"] = dict(zip(noms, e))

d = np.genfromtxt("../donnees/rail.csv", delimiter=",", names=True); g = d["personne"].astype(int) - 1; y = d["choix_a"]; N = g.max() + 1; X = np.column_stack([(d[v + "_a"] - d[v + "_b"]) / c for v, c in (("prix", 10), ("duree", 60), ("changements", 1), ("confort", 1))]); noms = ("prix", "duree", "changement", "confort")     # 235 voyageurs, 2 929 choix, Pays-Bas, 1987 ; prix en dizaines de florins
f = panel(y, X, g, np.zeros((N, 1, 3))); b, W, l0 = sommet(lambda t: (f(np.r_[t, 0, 0, 0])[0], f(np.r_[t, 0, 0, 0])[1][:4]), np.zeros(4)); G = f(np.r_[b, 0, 0, 0], True)[1][:, :4]
R["logit"] = dict(zip(noms, b)) | dict(vrais=l0, valeur=10 * b[1] / b[0]); R["ecart_logit"] = dict(zip(noms, np.sqrt(np.diag(W)))); R["groupe"] = dict(zip(noms, np.sqrt(np.diag(W @ G.T @ G @ W))))                                          # écarts-types simples, puis groupés par personne
def valeur(t, W, a, c): h = np.zeros(len(t)); h[a], h[c] = 1 / t[c], -t[a] / t[c]**2; return 10 * t[a] / t[c], 10 * math.sqrt(h @ W @ h)
R["valeur_logit"] = dict(zip(("moyenne", "ecart"), valeur(b, W @ G.T @ G @ W, 1, 0)))
for r in (50, 200, 500): Z = tirages(N, r, 3); f = panel(y, X, g, Z); t, W, l = sommet(f, np.r_[2 * b, 1.0, 1.0, 1.0] if r == 50 else t); R[f"tirages_{r}"] = dict(vrais=l, prix=t[0], duree=t[1], s_duree=t[4])
noms = noms + ("s_duree", "s_changement", "s_confort"); R["mixte"] = dict(zip(noms, t)) | dict(LR=2 * (l - l0)); R["ecart_mixte"] = dict(zip(noms, np.sqrt(np.diag(W))))
m, s = 10 * t[1] / t[0], 10 * abs(t[4] / t[0]); R["valeur"] = dict(moyenne=m, ecart_moyenne=valeur(t, W, 1, 0)[1], dispersion=s, negatif=float(PHI(-m / s)), plus_de_30=float(PHI((m - 30) / s)))                              # loi de la valeur d'une heure (6.8), en florins
w = f(t, True)[2]; q = 10 * (t[1] + t[4] * (w * Z[:, :, 0]).sum(axis=1)) / t[0]; R["personne"] = dict(moyenne=q.mean(), dispersion=q.std(), minimum=q.min(), maximum=q.max(), negatif=(q < 0).mean())                                       # valeur attendue de chaque personne (6.9)
c = tirages(1, 20000, 1)[0, :, 0]
for p in (5, 10, 20, 30): R[f"rapide_{p}"] = dict(logit=1 / (1 + math.exp(-(b[0] * p / 10 - b[1] / 2))), mixte=(1 / (1 + np.exp(-(t[0] * p / 10 - (t[1] + t[4] * c) / 2)))).mean())                                                       # un train plus rapide de trente minutes, plus cher de p florins

g0 = 20270306
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normale(): return math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01())
vrai = np.array([-1.0, -1.0, 1.0]); Z = tirages(200, 100, 1); g = np.repeat(np.arange(200), 8); F = np.zeros((100, 6)); Q = np.zeros((200, 1, 1))
for i in range(100):                                                 # 100 fois 200 personnes et 8 choix ; prix : -1 pour tous ; durée : moyenne -1, dispersion 1
    a = np.repeat([normale() for _ in range(200)], 8); X = np.array([(normale(), normale()) for _ in range(1600)]); v = -X[:, 0] + (a - 1) * X[:, 1]; y = np.array([float(u01() < 1 / (1 + math.exp(-x))) for x in v])
    h = panel(y, X, g, Q); b, W, _ = sommet(lambda t: (h(np.r_[t, 0])[0], h(np.r_[t, 0])[1][:2]), np.zeros(2)); t, C, _ = sommet(panel(y, X, g, Z), np.r_[1.2 * b, 0.8]); F[i] = b[0], b[1], abs(b[1] / b[0] - 1) < 1.96 * valeur(b, W, 1, 0)[1] / 10, t[0], abs(t[2]), abs(t[1] / t[0] - 1) < 1.96 * valeur(t, C, 1, 0)[1] / 10
R["sim"] = dict(zip(("logit_prix", "logit_duree", "logit_couverture", "mixte_prix", "mixte_dispersion", "mixte_couverture"), F.mean(axis=0)))
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<34} {val:.10g}")
