# Effets marginaux et qualité de l'ajustement, équations (3.1) à (3.10) : effets moyens, méthode delta, pseudo-R2, Brier, seuils, aire sous la courbe, simulations, NumPy
import math
import numpy as np

L = lambda z: 1 / (1 + np.exp(-z))
def logit(y, X):                                                     # maximum de vraisemblance par la méthode de Newton (chapitre 2)
    b = np.zeros(X.shape[1])
    for _ in range(100):
        p = L(X @ b); pas = np.linalg.solve((X * (p * (1 - p))[:, None]).T @ X, X.T @ (y - p)); b = b + pas
        if np.abs(pas).max() < 1e-11: break
    p = L(X @ b); return b, np.linalg.inv((X * (p * (1 - p))[:, None]).T @ X), p
avec = lambda *c: np.column_stack([np.ones(len(c[0])), *c])          # ajoute la constante
def continu(b, V, X, C):                                             # effet moyen d'une petite hausse (3.2) et son écart-type (3.4) ; C : dérivée de chaque ligne de X
    p = L(X @ b); f = p * (1 - p); c = C @ b; g = ((f * (1 - 2 * p) * c)[:, None] * X + f[:, None] * C).mean(axis=0); return (f * c).mean(), math.sqrt(g @ V @ g)
def discret(b, V, X0, X1):                                           # effet moyen du passage de X0 à X1 (3.3)
    p, q = L(X0 @ b), L(X1 @ b); g = ((q * (1 - q))[:, None] * X1 - (p * (1 - p))[:, None] * X0).mean(axis=0); return (q - p).mean(), math.sqrt(g @ V @ g)
def aire(y, p):                                                      # part des paires bien classées (3.9) ; une égalité compte pour un demi
    d = p[y == 1][:, None] - p[y == 0][None, :]; return ((d > 0) + 0.5 * (d == 0)).mean()
def qualite(y, p):                                                   # pseudo-R2 (3.6), Brier (3.7), aire (3.9), test de Hosmer et Lemeshow avec dix groupes
    m = y.mean(); l0 = len(y) * (m * math.log(m) + (1 - m) * math.log(1 - m)); o = np.argsort(p, kind="stable"); g = np.floor(10 * np.arange(len(y)) / len(y)); h = 0.0
    for j in range(10): i = o[g == j]; h += (y[i].sum() - p[i].sum())**2 / (len(i) * p[i].mean() * (1 - p[i].mean()))
    return dict(pseudo_R2=1 - np.log(np.where(y == 1, p, 1 - p)).sum() / l0, brier=((y - p)**2).mean(), aire=aire(y, p), HL=h)
def seuil(y, p, s):                                                  # sensibilité, spécificité, part de bonnes réponses (3.8), justesse des alertes
    o = p > s; return dict(sensibilite=o[y == 1].mean(), specificite=(~o)[y == 0].mean(), exact=(o == (y == 1)).mean(), precision=y[o].mean())

R = {}; p = np.array([0.8, 0.6, 0.3, 0.7, 0.4, 0.2, 0.1]); y = np.array([1.0, 1, 1, 0, 0, 0, 0]); q = np.array([0.9, 0.5, 0.1])        # calcul à la main : trois effets, puis sept prévisions
R["main"] = dict(effet=(q * (1 - q) * 2).mean(), brier=((y - p)**2).mean(), aire=aire(y, p)) | {k: v for k, v in seuil(y, p, 0.5).items() if k != "precision"}

d = np.genfromtxt("../donnees/activite.csv", delimiter=",", names=True); y = d["activite"]; noms = d.dtype.names[1:]; X = avec(*[d[v] for v in noms], d["experience"]**2); b, V, p = logit(y, X)                         # activité de 753 femmes mariées, 1975
m = X.mean(axis=0); m[7] = m[5]**2; pm = L(m @ b); R["effet"], R["ecart"], R["femme_moyenne"] = {}, {}, {}
for j, v in enumerate(noms, 1):
    C = np.zeros_like(X); C[:, j] = 1; c = b[j]
    if v == "experience": C[:, 7] = 2 * X[:, 5]; c = b[5] + 2 * b[7] * m[5]                                                          # l'expérience entre deux fois dans la courbe (3.5)
    R["effet"][v], R["ecart"][v] = continu(b, V, X, C); R["femme_moyenne"][v] = pm * (1 - pm) * c
def change(j, v): Z = X.copy(); Z[:, j] = v; return Z
u, su = discret(b, V, change(1, 0), change(1, 1)); w, sw = discret(b, V, change(1, 1), change(1, 2)); t, st = discret(b, V, X, change(4, X[:, 4] + 4)); e = L(change(1, 1) @ b) - L(change(1, 0) @ b)
R["discret"] = dict(premier_enfant=u, ecart_premier=su, deuxieme_enfant=w, ecart_deuxieme=sw, quatre_ans=t, ecart_quatre=st, plus_fort=e.min(), plus_faible=e.max())
R["activite"] = qualite(y, p) | {k: v for k, v in seuil(y, p, 0.5).items() if k != "precision"}

d = np.genfromtxt("../donnees/credit.csv", delimiter=",", names=True); y = d["refus"]; pair = np.arange(len(y)) % 2 == 1            # 2 380 demandes de crédit ; une sur deux sert à estimer, l'autre à juger
for nom, v in (("charges", ("charges",)), ("trois", ("charges", "pret_valeur", "incident")), ("quatre", ("charges", "pret_valeur", "incident", "assurance_refusee"))):
    X = avec(*[d[c] for c in v]); p = logit(y, X)[2]; q = L(X[pair] @ logit(y[~pair], X[~pair])[0]); R["credit_" + nom] = qualite(y, p) | dict(aire_nouvelle=aire(y[pair], q))
    if nom == "quatre":
        for k, s in ((50, 0.5), (20, 0.2), (12, 0.125)): R[f"seuil_{k}"] = seuil(y, p, s)
    if nom == "charges": R["credit_charges"] |= {k: v for k, v in seuil(y, p, 0.5).items() if k != "precision"}

g0 = 20270303
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def tableau(n, k):                                                   # n lignes, k colonnes, loi normale
    return np.array([math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01()) for _ in range(n * k)]).reshape(n, k)
def echantillon(): X = tableau(200, 16); return X, (np.array([u01() for _ in range(200)]) < L(X[:, 0] - 1)) * 1.0                    # seule la première variable compte ; les quinze autres sont du bruit
z = (np.arange(1600) + 0.5) / 100 - 8; f = L(z - 1); vrai = (0.01 * np.exp(-z * z / 2) / math.sqrt(2 * math.pi)) @ (f * (1 - f)); D = np.zeros((300, 5))
for i in range(300):                                                 # 300 fois : 200 personnes pour estimer, 200 nouvelles pour juger
    X, y = echantillon(); Z, t = echantillon()
    for j, k in ((0, 1), (2, 16)):
        A = avec(X[:, :k]); b, V, p = logit(y, A); D[i, j:j + 2] = aire(y, p), aire(t, L(avec(Z[:, :k]) @ b))
        if k == 1: C = np.zeros_like(A); C[:, 1] = 1; m, s = continu(b, V, A, C); D[i, 4] = abs(m - vrai) < 1.96 * s
R["sim"] = dict(zip(("aire_1", "aire_1_nouvelle", "aire_16", "aire_16_nouvelle", "couverture"), D.mean(axis=0))) | dict(effet_vrai=vrai)
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<34} {val:.10g}")
