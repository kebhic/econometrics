# Logit multinomial, conditionnel et emboîté, équations (5.1) à (5.9) : maximum de vraisemblance, valeur du temps, test de Hausman et McFadden, scénarios, simulations, NumPy
import math
import numpy as np

def proba(X, b, garde=None):                                         # probabilités du logit (5.3) ; X : personnes, choix, variables ; garde : choix possibles
    v = X @ b
    if garde is not None: v = np.where(garde, v, -1e9)
    e = np.exp(v - v.max(axis=1, keepdims=True)); return e / e.sum(axis=1, keepdims=True)
def logit(y, X, garde=None):                                         # Newton sur (5.4) ; rend les coefficients, la matrice des variances, la log-vraisemblance
    b = np.zeros(X.shape[2]); i = np.arange(len(y))
    for _ in range(100):
        p = proba(X, b, garde); m = np.einsum("ij,ijk->ik", p, X); H = np.einsum("ij,ijk,ijl->kl", p, X, X) - m.T @ m; pas = np.linalg.solve(H, (X[i, y] - m).sum(axis=0)); b = b + pas
        if np.abs(pas).max() < 1e-11: break
    p = proba(X, b, garde); m = np.einsum("ij,ijk->ik", p, X); return b, np.linalg.inv(np.einsum("ij,ijk,ijl->kl", p, X, X) - m.T @ m), np.log(p[i, y]).sum()
def nid(X, t):                                                       # logit emboîté (5.7) : le premier choix est seul, les autres sont dans un nid ; t : coefficients, puis lambda
    v, l = X @ t[:-1], t[-1]; w = v[:, 1:] / l; m = w.max(axis=1); I = m + np.log(np.exp(w - m[:, None]).sum(axis=1)); q = np.exp(w - I[:, None]); g = 1 / (1 + np.exp(v[:, 0] - l * I)); return np.column_stack([1 - g, g[:, None] * q]), q, g, I, v
def score(y, X, t):                                                  # log-vraisemblance (5.8) et ses dérivées
    p, q, g, I, v = nid(X, t); l = t[-1]; i = np.arange(len(y)); s = y > 0; x = np.einsum("ij,ijk->ik", q, X[:, 1:]); r = I - (q * v[:, 1:]).sum(axis=1) / l
    db = np.where(s[:, None], X[i, y] / l + (l - 1) / l * x, X[:, 0]) - g[:, None] * x - (1 - g)[:, None] * X[:, 0]
    dl = np.where(s, -v[i, y] / l**2 + I + (1 - l) / l**2 * (q * v[:, 1:]).sum(axis=1), 0) - g * r
    return np.log(p[i, y]).sum(), np.append(db.sum(axis=0), dl.sum())
def emboite(y, X, t):                                                # Newton ; la dérivée seconde est calculée par différences du score
    def courbure(t): return np.array([(score(y, X, t + h)[1] - score(y, X, t - h)[1]) / 2e-4 for h in np.eye(len(t)) * 1e-4])
    l, g = score(y, X, t)
    for _ in range(100):
        H = courbure(t); pas = np.linalg.solve(H + H.T, -2 * g); a = 1.0
        if pas @ g < 0: pas = g / np.abs(g).max() / 10                 # le sommet n'est pas dans cette direction : on suit la pente
        while True:
            u = t + a * pas; k, h = score(y, X, u) if u[-1] > 0.02 else (-np.inf, g)
            if k >= l - 1e-10 or a < 1e-8: break
            a /= 2
        t, l, g = u, k, h
        if np.abs(a * pas).max() < 1e-10: break
    H = courbure(t); return t, np.linalg.inv(-(H + H.T) / 2), l
part = lambda y, J=4: np.bincount(y, minlength=J) / len(y)

R = {}; v = np.array([-0.05 * 20 - 0.02 * 60, -0.05 * 50 - 0.02 * 30, -0.05 * 30 - 0.02 * 40]); p = np.exp(v) / np.exp(v).sum()                                        # calcul à la main : bus, voiture, train ; puis un second bus
R["main"] = dict(bus=p[0], voiture=p[1], train=p[2], valeur_heure=60 * 0.02 / 0.05, voiture_sans_train=p[1] / (p[0] + p[1])) | {f"deux_bus_{k}": 2**l / (1 + 2**l) for k, l in (("logit", 1.0), ("nid", 0.3))}
d = np.genfromtxt("../donnees/transport.csv", delimiter=",", names=True); M = ("avion", "train", "bus", "voiture"); y = d["choix"].astype(int) - 1; n = len(y); r = d["revenu"] / 10                    # 210 voyages entre Sydney et Melbourne
V = lambda nom, u: np.column_stack([d[f"{nom}_{m}"] for m in M]) / u; A, C, T = V("attente", 60), V("cout", 10), V("duree", 60); K = np.zeros((n, 4, 3)); K[:, [0, 1, 2], [0, 1, 2]] = 1                 # attente et durée en heures, coût en dizaines de dollars, revenu en dizaines de milliers
R["parts"] = dict(zip(M, part(y))); X = np.concatenate([K, K * r[:, None, None]], axis=2); b, S, l = logit(y, X); l0 = logit(y, K)[2]; e = np.sqrt(np.diag(S)); p = proba(X, b); q = proba(np.concatenate([K, K * (r + 1)[:, None, None]], axis=2), b)
R["multinomial"] = {f"constante_{m}": b[j] for j, m in enumerate(M[:3])} | {f"revenu_{m}": b[j + 3] for j, m in enumerate(M[:3])} | {f"ecart_{m}": e[j + 3] for j, m in enumerate(M[:3])} | dict(vrais=l, LR=2 * (l - l0)) | {f"effet_{m}": (q - p)[:, j].mean() for j, m in enumerate(M)}
def table(A, C, T): Z = np.zeros((n, 4, 1)); Z[:, 0, 0] = r; return np.concatenate([K, A[..., None], C[..., None], T[..., None], Z], axis=2)
noms = ("c_avion", "c_train", "c_bus", "attente", "cout", "duree", "revenu_avion"); X = table(A, C, T); b, S, l = logit(y, X); R["conditionnel"] = dict(zip(noms, b)) | dict(vrais=l); R["ecart"] = dict(zip(noms, np.sqrt(np.diag(S))))
def valeur(b, S, j): g = np.zeros(len(b)); g[j], g[4] = 1 / b[4], -b[j] / b[4]**2; return 10 * b[j] / b[4], 10 * math.sqrt(g @ S @ g)                                                                  # valeur d'une heure (5.5), en dollars, et son écart-type
R["valeur"] = dict(zip(("duree", "ecart_duree"), valeur(b, S, 5))) | dict(zip(("attente", "ecart_attente"), valeur(b, S, 3)))
g = np.ones((n, 4), bool); g[:, 0] = False; s = y > 0; c, Q, _ = logit(y[s], X[s][:, :, 1:6], g[s]); D = c - b[1:6]; R["HM"] = dict(T=D @ np.linalg.solve(Q - S[1:6, 1:6], D), minimum=np.linalg.eigvalsh(Q - S[1:6, 1:6]).min()) | dict(zip(("train", "bus", "attente", "cout", "duree"), c))     # test de Hausman et McFadden (5.6), sans l'avion
t, W, m = emboite(y, X, np.append(b, 1.0)); R["emboite"] = dict(zip(noms + ("lambda",), t)) | dict(vrais=m, LR=2 * (m - l)); R["ecart_nid"] = dict(zip(noms + ("lambda",), np.sqrt(np.diag(W)))); R["valeur_nid"] = dict(zip(("duree", "ecart_duree"), valeur(t, W, 5)))
for nom, dA, dC, dT in (("train_rapide", 0, 0, (0, -2, 0, 0)), ("avion_cher", 0, (2, 0, 0, 0), 0)):                                                                                                 # deux scénarios : un train plus rapide de deux heures ; un avion plus cher de vingt dollars
    Z = table(A + np.array(dA), C + np.array(dC), T + np.array(dT)); u, w = (proba(Z, b) - proba(X, b)).mean(axis=0), (nid(Z, t)[0] - nid(X, t)[0]).mean(axis=0); R[nom] = {f"logit_{m}": u[j] for j, m in enumerate(M)} | {f"nid_{m}": w[j] for j, m in enumerate(M)}

g0 = 20270305
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
vrai = np.array([0.5, -1.0, 0.4]); F = np.zeros((200, 7))
for i in range(200):                                                 # 200 fois 500 personnes, trois choix ; le premier est seul, les deux autres sont dans un nid, lambda 0,4
    x = np.array([math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01()) for _ in range(1500)]).reshape(500, 3); X = np.zeros((500, 3, 2)); X[:, 0, 0] = 1; X[:, :, 1] = x; p = nid(X, vrai)[0]; y = np.array([(u01() > c).sum() for c in np.cumsum(p, axis=1)[:, :2]])
    b, _, l = logit(y, X); t, W, m = emboite(y, X, np.append(b, 1.0)); Z = X.copy(); Z[:, 1, 1] += 1; a = (nid(Z, vrai)[0] - p).mean(axis=0); u, w = (proba(Z, b) - proba(X, b)).mean(axis=0), (nid(Z, t)[0] - nid(X, t)[0]).mean(axis=0)
    F[i] = t[2], abs(t[2] - 0.4) < 1.96 * math.sqrt(W[2, 2]), 2 * (m - l) > 3.841458821, a[0] / a[1], u[0] / u[1], w[0] / w[1], t[1]
R["sim"] = dict(zip(("lambda", "couverture", "rejet", "vient_vrai", "vient_logit", "vient_nid", "pente"), F.mean(axis=0))) | dict(dispersion=F[:, 0].std())
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<34} {val:.10g}")
