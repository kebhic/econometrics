# Causalité au sens de Granger, équations (2.1) à (2.12) : deux séries à la main, puis pétrole, monnaie et prix en Algérie, et simulations, NumPy
import math
import numpy as np

g0 = 20270502
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n): v = np.array([[u01(), u01()] for _ in range((n + 1) // 2)]); a = np.sqrt(-2 * np.log(v[:, 0])); return np.concatenate([a * np.cos(2 * math.pi * v[:, 1]), a * np.sin(2 * math.pi * v[:, 1])])[:n]
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")
def queue(f, q, nu, N=4000):                                         # P(F > f), par la méthode de Simpson
    def aire(a): t = np.linspace(a, math.pi / 2, N + 1); g = np.sin(t)**(q - 1) * np.abs(np.cos(t))**(nu - 1); return (t[1] - t[0]) / 3 * (g[0] + g[-1] + 4 * g[1:-1:2].sum() + 2 * g[2:-1:2].sum())
    return aire(math.atan(math.sqrt(q * f / nu))) / aire(0.0)
def empiler(Y, D, P): return np.column_stack([D[P:]] + [Y[P - i:len(Y) - i] for i in range(1, P + 1)])
def carres(Z, y): I = np.linalg.inv(Z.T @ Z); b = I @ (Z.T @ y); return b, y - Z @ b, I
def granger(Y, D, i, J, p, sup=0, garde=None):                       # (2.4) : le passé des séries J aide-t-il la série i ? sup retards en plus, non testés (2.11)
    k, d, P = Y.shape[1], D.shape[1], p + sup; Z, y = empiler(Y, D, P), Y[P:, i]; Z, y = (Z, y) if garde is None else (Z[garde[P:]], y[garde[P:]])
    c = [d + k * r + j for r in range(p) for j in J]; b, u, I = carres(Z, y); v = carres(np.delete(Z, c, axis=1), y)[1]; q, nu = len(c), len(y) - Z.shape[1]; h = (Z @ I * Z).sum(axis=1)
    return dict(F=(v @ v - u @ u) / q / (u @ u / nu), q=q, nu=nu, contraint=v @ v, complet=u @ u, b=b, c=c, V=lambda: I @ (Z.T * (u / (1 - h))**2) @ Z @ I)
def proba(r): return queue(r["F"], r["q"], r["nu"])
def robuste(r): c = r["c"]; b = r["b"][c]; f = b @ np.linalg.inv(r["V"]()[np.ix_(c, c)]) @ b / r["q"]; return f, queue(f, r["q"], r["nu"])      # variances différentes d'une date à l'autre
def holm(P):                                                         # (2.10)
    P = np.array(P); o = np.argsort(P, kind="stable"); m, a, R = len(P), 0.0, np.zeros(len(P))
    for r, i in enumerate(o): a = max(a, min(1.0, (m - r) * P[i])); R[i] = a
    return R

x = np.array([-3, -3, 1, 3, 1, 1, 1, -1, -3.0]); z = np.array([-1, 1, 1, -1, 1, 1, -1, -1, -1.0]); H = np.column_stack([x, z]); vide = np.ones((9, 0))      # neuf dates, à la main
for i, a in enumerate(("z_vers_x", "x_vers_z")): r = granger(H, vide, i, [1 - i], 1); sortir("main_" + a, dict(memoire=r["b"][i], effet=r["b"][1 - i], contraint=r["contraint"], complet=r["complet"], F=r["F"], p=proba(r)))
A = np.array([[0.5, 0.4, 0], [0, 0.5, 0.4], [0, 0, 0.5]]); B = A @ A; sortir("chaine", dict(direct=A[0, 2], deux=B[0, 2], trois=(B @ A)[0, 2]))      # z agit sur w, w agit sur x (2.8)
s = 0.5; sortir("cachee", dict(sans=1 + s, avec=s + s / (1 + s), gain=100 * (1 - (s + s / (1 + s)) / (1 + s))))                      # (2.12)
for m in (1, 6, 20): sortir(f"plusieurs_{m}", dict(risque=100 * (1 - 0.95**m)))

d = np.genfromtxt("../donnees/algerie_petrole.csv", delimiter=",", names=True); q3 = lambda v: v.reshape(-1, 3)
N = 100 * np.log(np.column_stack([q3(d["brent"]).mean(axis=1), q3(d["m2"])[:, 2], q3(d["ipc"]).mean(axis=1)])); Y = np.diff(N, axis=0); n = len(Y); nom = ("petrole", "monnaie", "prix")
def saisons(n): return np.column_stack([np.ones(n), [[(t + 1) % 4 == j for j in (1, 2, 3)] for t in range(n)]]).astype(float) - np.array([0, 0.25, 0.25, 0.25])
D = saisons(n); paires = [(i, j) for i in range(3) for j in range(3) if i != j]
R = [granger(Y, D, i, [j], 2) for i, j in paires]; P = [proba(r) for r in R]; K = holm(P)
for (i, j), r, p, k in zip(paires, R, P, K): sortir(f"test_{nom[j]}_{nom[i]}", dict(F=r["F"], p=p, holm=k))
for i in range(3): r = granger(Y, D, i, [j for j in range(3) if j != i], 2); sortir("tous_" + nom[i], dict(F=r["F"], p=proba(r)))
r = R[2]; f, p = robuste(r); sortir("monnaie", dict(contraint=r["contraint"], complet=r["complet"], gain=100 * (1 - r["complet"] / r["contraint"]), mesure=math.log(r["contraint"] / r["complet"]), nu=r["nu"], F_robuste=f, p_robuste=p))      # (2.5)
for p in (1, 2, 3, 4, 6): a, b, c = granger(Y, D, 1, [0], p), granger(Y[:, :2], D, 1, [0], p), granger(N, saisons(n + 1), 1, [0], p + 1, 1); sortir(f"retards_{p}", dict(F=a["F"], p=proba(a), deux_series=proba(b), niveaux=proba(c)))
t = np.arange(n)
for v, g in (("sans_crise", (t < 26) | (t > 29)), ("avant_2014", t < 49), ("depuis_2014", t >= 49)): r = granger(Y, D, 1, [0], 2, garde=g); sortir("periode_" + v, dict(n=r["nu"] + 10, F=r["F"], p=proba(r), robuste=robuste(r)[1]))
Z = empiler(Y, D, 2); U = np.column_stack([carres(Z, Y[2:, i])[1] for i in range(3)]); C = np.corrcoef(U.T)
for i, j in ((0, 1), (0, 2), (1, 2)): sortir(f"instant_{nom[i]}_{nom[j]}", dict(r=C[i, j], Q=len(U) * C[i, j]**2))      # même trimestre (2.6)

c = R[2]["c"]; libre = [a for a in range(Z.shape[1]) if a not in c]; B = carres(Z, Y[2:])[0]; B0 = B.copy(); B0[:, 1] = 0; b, u, _ = carres(Z[:, libre], Y[2:, 1]); B0[libre, 1] = b; U0 = U.copy(); U0[:, 1] = u; T = len(U)
F0 = []                                                              # 999 histoires où le pétrole n'aide pas la monnaie, avec les surprises observées
for _ in range(999):
    e = U0[[int(T * u01()) for _ in range(T)]]; W = np.vstack([Y[:2], np.zeros((T, 3))])
    for s in range(2, T + 2): W[s] = np.concatenate([D[s], W[s - 1], W[s - 2]]) @ B0 + e[s - 2]
    F0.append(granger(W, D, 1, [0], 2)["F"])
F0 = np.sort(F0); sortir("rejeu", dict(p=(1 + (F0 >= R[2]["F"]).sum()) / 1000, seuil=F0[949], max=F0[-1]))

un = np.ones((500, 1)); compte = lambda L: 100 * np.mean(L, axis=0)
S = []                                                               # une cause cachée w agit sur x puis, une date plus tard, sur z
for _ in range(1000): v = normales(3 * 93).reshape(-1, 3); w = v[:, 0]; H = np.column_stack([w[1:-1] + math.sqrt(0.5) * v[2:, 1], w[:-2] + math.sqrt(0.5) * v[2:, 2], w[2:]]); S.append([proba(granger(H[:, :2], un[:91], 1, [0], 2)) < 0.05, proba(granger(H, un[:91], 1, [0], 2)) < 0.05, proba(granger(H[:, :2], un[:91], 0, [1], 2)) < 0.05])
sortir("simulation_cachee", dict(zip(("sans", "avec", "retour"), compte(S))))
for n_ in (92, 400):                                                 # deux marches au hasard sans aucun lien
    S = []
    for _ in range(1000): W = normales(2 * n_).reshape(-1, 2).cumsum(axis=0); S.append([proba(granger(W, un[:n_], 0, [1], 2)) < 0.05, proba(granger(np.diff(W, axis=0), un[:n_ - 1], 0, [1], 2)) < 0.05, proba(granger(W, un[:n_], 0, [1], 2, 1)) < 0.05])
    sortir(f"simulation_marches_{n_}", dict(zip(("niveaux", "hausses", "retard_en_plus"), compte(S))))
S = []                                                               # trois séries sans aucun lien : six tests
for _ in range(1000): W = normales(3 * 91).reshape(-1, 3); P = [proba(granger(W, un[:91], i, [j], 2)) for i, j in paires]; S.append([min(P) < 0.05, min(holm(P)) < 0.05])
sortir("simulation_six", dict(zip(("sans", "holm"), compte(S))))
L = np.linalg.cholesky(U.T @ U / (T - 10)); S = []                   # le lien estimé est vrai : combien de fois le voit-on ?
X = saisons(141)
for _ in range(500):
    e = normales(3 * 141).reshape(-1, 3) @ L.T; W = np.zeros((141, 3))
    for s in range(2, 141): W[s] = np.concatenate([X[s], W[s - 1], W[s - 2]]) @ B + e[s]
    W = W[50:]; G = np.vstack([np.zeros(3), W.cumsum(axis=0)]); S.append([proba(granger(W, X[50:], 1, [0], 2)) < 0.05, proba(granger(G, np.vstack([X[49], X[50:]]), 1, [0], 3, 1)) < 0.05])
sortir("simulation_vrai", dict(zip(("hausses", "retard_en_plus"), compte(S))))
