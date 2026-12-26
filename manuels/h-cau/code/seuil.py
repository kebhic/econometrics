# Régression sur discontinuité, équations (7.1) à (7.9) : droites locales, fenêtre, courbure, programme PANES, élections serrées, tricheurs, NumPy
import math
import numpy as np

g0 = 20270407
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normale(): return math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01())
def plan(x, T, h, p):                                                # (7.4) : noyau triangulaire, un polynôme de degré p de chaque côté
    m = np.abs(x) < h; z = x[m]; t = T[m] * 1.0; X = np.column_stack([t, np.ones(len(z))] + [z**j for j in range(1, p + 1)] + [t * z**j for j in range(1, p + 1)]); w = 1 - np.abs(z) / h
    return m, X, w, np.linalg.inv((X.T * w) @ X)
def saut(y, x, T, h, p, g=None):                                     # saut au seuil, écart-type groupé par g, nombre d'observations
    m, X, w, A = plan(x, T, h, p); b = A @ (X.T @ (w * y[m])); S = X * (w * (y[m] - X @ b))[:, None]; n, k = X.shape
    if g is not None: u, i = np.unique(g[m], return_inverse=True); Q = np.zeros((len(u), k)); np.add.at(Q, i, S); S = Q
    G = len(S); return b[0], math.sqrt((A @ (S.T @ S) @ A)[0, 0] * G / (G - 1) * (n - 1) / (n - k)), n
def fenetre(y, x, T, h):                                             # (7.6) : fenêtre qui équilibre biais et variance, avec un ajustement pilote de degré 2 sur la fenêtre h
    m = np.abs(x) < h; c = []; s = []
    for k in (True, False): i = m & (T == k); X = np.column_stack([np.ones(i.sum()), x[i], x[i]**2]); b = np.linalg.solve(X.T @ X, X.T @ y[i]); c.append(2 * b[2]); s.append(((y[i] - X @ b)**2).sum() / (i.sum() - 3))
    return c[0] - c[1], (480 * sum(s) / (m.sum() / (2 * h) * (c[0] - c[1])**2))**0.2
def densite(c, x, pas, h):                                           # (7.9) : saut du logarithme de la densité, droites locales sur l'histogramme
    f = []
    for s in (x < 0, x > 0): i = s & (np.abs(x) < h); w = 1 - np.abs(x[i]) / h; X = np.column_stack([np.ones(i.sum()), x[i]]); f.append(np.linalg.solve((X.T * w) @ X, X.T @ (w * c[i]))[0] / (c.sum() * pas))
    return math.log(f[0] / f[1]), math.sqrt(4.8 / (c.sum() * h) * (1 / f[0] + 1 / f[1]))
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")

x = np.array([-4., -2, 2, 4]); y = np.array([14., 13, 8, 7]); X = np.column_stack([x < 0, np.ones(4), x, (x < 0) * x]); d = np.linalg.solve(X, y)[0]      # quatre ménages, seuil de 20 ; puis une aide mal suivie ; puis 60 et 40 ménages près du seuil
sortir("main", dict(moyennes=y[:2].mean() - y[2:].mean(), saut=d, flou=d / (0.8 - 0.2), z=(60 - 50) / math.sqrt(100 / 4)))

d = np.genfromtxt("../donnees/panes.csv", delimiter=",", names=True); x = d["score"]; T = x < 0; y = d["soutien"]                                         # programme PANES, Uruguay
n = lambda h: f"{1000 * h:g}"
sortir("panes", dict(aides=T.sum(), autres=(~T).sum(), moyenne_aides=y[T].mean(), moyenne_autres=y[~T].mean()))
for p in (1, 2):
    for h in (0.005, 0.01, 0.015, 0.02): b, s, N = saut(y, x, T, h, p, x); sortir(f"panes_d{p}_h{n(h)}", dict(saut=b, ecart_type=s, menages=N))
b, h = fenetre(y, x, T, 0.02); sortir("panes", dict(courbure=b, fenetre=h))
b, s, _ = saut(y, x, T, 0.02, 1, x); i = np.abs(x) >= 0.001; q = saut(y[i], x[i], T[i], 0.02, 1, x[i]); sortir("panes_beignet", dict(saut=q[0], ecart_type=q[1]))
for c in ("age", "etudes"): i = ~np.isnan(d[c]); q = saut(d[c][i], x[i], T[i], 0.02, 1, x[i]); sortir("panes_" + c, dict(saut=q[0], ecart_type=q[1]))
for c in (-0.01, 0.01): i = T == (c < 0); q = saut(y[i], x[i] - c, x[i] < c, 0.01, 1, x[i]); sortir("panes_faux_" + ("bas" if c < 0 else "haut"), dict(saut=q[0], ecart_type=q[1]))
d = np.genfromtxt("../donnees/panes_densite.csv", delimiter=",", names=True); z = d["borne"] + 0.00025; c = d["menages"]
sortir("densite", dict(menages=c.sum(), juste_avant=c[(z < 0) & (z > -0.001)].sum(), juste_apres=c[(z > 0) & (z < 0.001)].sum()))
for h in (0.01, 0.02): b, s = densite(c, z, 0.0005, h); sortir(f"densite_h{n(h)}", dict(saut=b, ecart_type=s))

d = np.genfromtxt("../donnees/elections.csv", delimiter=",", names=True); x = d["marge"]; T = x > 0; g = d["circonscription"]                              # élections serrées, Chambre des représentants, 1948 à 1990
for p in (1, 2):
    for h in (2, 5, 10): b, s, N = saut(d["note"], x, T, h, p, g); sortir(f"elus_d{p}_h{h}", dict(saut=b, ecart_type=s, votes=N))
b, h = fenetre(d["note"], x, T, 10); sortir("elus", dict(courbure=b, fenetre=h)); b, s, N = saut(d["marge_avant"], x, T, 5, 1, g); sortir("elus_avant", dict(saut=b, ecart_type=s))

N = 500; B = 1000; x = (np.arange(N) + 0.5) / 250 - 1; T = x > 0; M = np.where(T, 3 * x**2, 0); Y = np.array([[normale() for _ in range(N)] for _ in range(B)]) + M                          # aucun saut, mais une courbure à droite
for nom, h, p in (("h20", 0.2, 1), ("h50", 0.5, 1), ("h100", 1.0, 1), ("h100_d2", 1.0, 2), ("h100_d5", 1.0, 5)):
    m, X, w, A = plan(x, T, h, p); L = (A @ (X.T * w))[0]; E = Y[:, m] @ L; U = Y[:, m] - (Y[:, m] * w) @ X @ A @ X.T; S = np.sqrt((U**2) @ L**2 * m.sum() / (m.sum() - X.shape[1]))
    sortir("sim_" + nom, dict(biais=round(E.mean(), 8), dispersion=E.std(ddof=1), couverture=100 * np.mean(np.abs(E) <= 1.96 * S)))
sortir("sim", dict(fenetre=(480 * 2 / (N / 2 * 6**2))**0.2))

N = 4000; V = np.array([[2 * u01() - 1, u01(), normale()] for _ in range(N)]); ruse = V[:, 1] < 0.3; y = 1 + 0.5 * V[:, 0] + ruse + V[:, 2]                                                    # tricheurs : 30 % de ménages rusés ; ceux qui dépassent le seuil de peu déclarent moins
x = V[:, 0].copy(); i = ruse & (x > 0) & (x < 0.2); x[i] = -x[i] / 2; T = x < 0; b, s, _ = saut(y, x, T, 0.5, 1); c = np.histogram(x, np.arange(-20, 21) / 20)[0]
q = saut(y, V[:, 0], V[:, 0] < 0, 0.5, 1); d = densite(c, (np.arange(40) + 0.5) / 20 - 1, 0.05, 0.5); sortir("ruse", dict(sans=q[0], sans_ecart_type=q[1], avec=b, avec_ecart_type=s, menages_deplaces=i.sum(), densite=d[0], densite_ecart_type=d[1]))
