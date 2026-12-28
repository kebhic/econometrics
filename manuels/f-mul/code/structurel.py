# VAR structurels, équations (3.1) à (3.12) : deux séries à la main, puis pétrole, monnaie et prix en Algérie, et une simulation, NumPy
import math
from itertools import permutations
import numpy as np

g0 = 20270503
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n): v = np.array([[u01(), u01()] for _ in range((n + 1) // 2)]); a = np.sqrt(-2 * np.log(v[:, 0])); return np.concatenate([a * np.cos(2 * math.pi * v[:, 1]), a * np.sin(2 * math.pi * v[:, 1])])[:n]
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")
def var(Y, D, p):                                                    # le VAR du chapitre 1
    Z = np.column_stack([D[p:]] + [Y[p - i:len(Y) - i] for i in range(1, p + 1)]); y = Y[p:]; B = np.linalg.inv(Z.T @ Z) @ (Z.T @ y); U = y - Z @ B; k, d = Y.shape[1], D.shape[1]
    return dict(B=B, U=U, V=U.T @ U / (len(y) - Z.shape[1]), A=[B[d + k * i:d + k * (i + 1)].T for i in range(p)])
def reponses(A, H):                                                  # les matrices Psi du chapitre 1
    R = [np.eye(len(A[0]))]
    for h in range(1, H + 1): R.append(sum(A[i] @ R[h - 1 - i] for i in range(min(h, len(A)))))
    return np.array(R)
def recursif(V, ordre): o = list(ordre); B = np.zeros_like(V); B[np.ix_(o, o)] = np.linalg.cholesky(V[np.ix_(o, o)]); return B      # (3.5) : la première série de la liste agit sur toutes les autres à la même date
def longterme(V, A): M = np.eye(len(V)) - sum(A); C = np.linalg.inv(M); return M @ np.linalg.cholesky(C @ V @ C.T)      # (3.9) : seul le premier choc agit pour toujours sur la première série
def parts(T): S = (T**2).sum(axis=0); return 100 * S / S.sum(axis=1, keepdims=True)                                     # (3.7) : ligne = série, colonne = choc

V = np.array([[25.0, 15], [15, 25]]); A = np.array([[0.5, 0.2], [0.1, 0.4]]); PSI = reponses([A], 1)                    # à la main
for a, o in (("x_dabord", (0, 1)), ("z_dabord", (1, 0))): B = recursif(V, o); T = PSI @ B; F = parts(T); sortir("main_" + a, dict(xx=B[0, 0], xz=B[0, 1], zx=B[1, 0], zz=B[1, 1], xx_1=T[1, 0, 0], xz_1=T[1, 0, 1], zx_1=T[1, 1, 0], zz_1=T[1, 1, 1], part_z_1=parts(T[:1])[1, 0], part_z_2=F[1, 0]))
t = np.linspace(-math.atan2(4, 3), 0, 1001); g = math.atan2(4, 3); sortir("signes", dict(demande_prix_min=5 * np.cos(t).min(), demande_prix_max=5 * np.cos(t).max(), offre_prix_min=5 * np.sin(t).min(), demande_quantite_min=5 * np.cos(t + g).min(), demande_quantite_max=5 * np.cos(t + g).max(), offre_quantite_max=5 * np.sin(t + g).max()))      # (3.10) : tous les angles permis
W = np.array([[4.0, -2], [2, 6]]); S = W @ W.T; B = longterme(S, [A]); sortir("long", dict(s11=S[0, 0], s12=S[0, 1], s22=S[1, 1], b11=B[0, 0], b12=B[0, 1], b21=B[1, 0], b22=B[1, 1], recursif=S[1, 0] / S[0, 0], vrai=W[1, 0] / W[0, 0]))
for a in (0, 0.3, 0.6): sortir(f"courbe_{a:.1f}", dict(effet=(0.6 - a) / (1 - 0.6 * a)))      # (3.12), corrélation 0,6

d = np.genfromtxt("../donnees/algerie_petrole.csv", delimiter=",", names=True); q3 = lambda v: v.reshape(-1, 3)
Y = np.diff(100 * np.log(np.column_stack([q3(d["brent"]).mean(axis=1), q3(d["m2"])[:, 2], q3(d["ipc"]).mean(axis=1)])), axis=0); n = len(Y); nom = ("petrole", "monnaie", "prix")
D = np.column_stack([np.ones(n), [[(t + 1) % 4 == j for j in (1, 2, 3)] for t in range(n)]]).astype(float) - np.array([0, 0.25, 0.25, 0.25])
def effet(R, B, j): return np.cumsum(R @ B[:, j], axis=0) / B[j, j]  # effet cumulé d'un choc qui déplace la série j de 1
m = var(Y, D, 2); R = reponses(m["A"], 8); B = recursif(m["V"], (0, 1, 2))
for i in range(3): sortir("B_" + nom[i], dict(zip(nom, B[i])))
for o in permutations(range(3)):                                     # les six ordres possibles
    C = recursif(m["V"], o); P, M = 10 * effet(R, C, 0), effet(R, C, 1); sortir("ordre_" + "".join("pmx"[i] for i in o), dict(petrole_monnaie_0=P[0, 1], petrole_monnaie_4=P[4, 1], petrole_monnaie_8=P[8, 1], petrole_prix_8=P[8, 2], monnaie_prix_0=M[0, 2], monnaie_prix_8=M[8, 2]))
P = 10 * effet(R, longterme(m["V"], m["A"]), 0); sortir("long_algerie", dict(monnaie_0=P[0, 1], monnaie_4=P[4, 1], monnaie_8=P[8, 1]))
for p in (1, 3, 4): k = var(Y, D, p); P = 10 * effet(reponses(k["A"], 8), recursif(k["V"], (0, 1, 2)), 0); sortir(f"retards_{p}", dict(monnaie_4=P[4, 1], monnaie_8=P[8, 1]))
Z = np.column_stack([D[2:], Y[1:-1], Y[:-2]]); c = [0, 1, 2, 3, 4, 7]; b = np.linalg.lstsq(Z[:, c], Y[2:, 0], rcond=None)[0]; e = Y[2:, 0] - Z[:, c] @ b      # le pétrole n'écoute que lui-même
G = np.linalg.lstsq(np.column_stack([Y[2:, 0], Z]), Y[2:, 1:], rcond=None)[0]; L = [np.zeros((3, 3)) for _ in range(2)]
for r in (0, 1): L[r][0, 0] = b[4 + r]; L[r][1:] = G[5 + 3 * r:8 + 3 * r].T + np.outer(G[0], L[r][0])
E = np.eye(3); E[1:, 0] = G[0]; P = 10 * effet(reponses(L, 8), E, 0); sortir("exogene", dict(monnaie_0=P[0, 1], monnaie_1=P[1, 1], monnaie_4=P[4, 1], monnaie_8=P[8, 1], prix_8=P[8, 2]))

def resume(m):                                                       # les nombres du tableau : effets cumulés et parts à deux ans
    R = reponses(m["A"], 8); B = recursif(m["V"], (0, 1, 2)); P, M, F = 10 * effet(R, B, 0), effet(R, B, 1), parts(R[:8] @ B); return np.array([*P[[0, 1, 4, 8], 1], *P[[0, 1, 4, 8], 2], *M[[0, 4, 8], 2], *F.ravel()])
r = resume(m); T = n - 2; H = []; cles = [f"petrole_{a}_{h}" for a in ("monnaie", "prix") for h in (0, 1, 4, 8)] + [f"monnaie_prix_{h}" for h in (0, 4, 8)] + [f"part_{a}_{b}" for a in nom for b in nom]
for _ in range(999):                                                 # 999 histoires fabriquées avec les surprises observées
    e = m["U"][[int(T * u01()) for _ in range(T)]]; W = np.vstack([Y[:2], np.zeros((T, 3))])
    for s in range(2, n): W[s] = np.concatenate([D[s], W[s - 1], W[s - 2]]) @ m["B"] + e[s - 2]
    H.append(resume(var(W, D, 2)))
H = np.sort(np.array(H), axis=0)
for j, a in enumerate(cles): sortir("effet_" + a, dict(estime=r[j], bas=H[24, j], haut=H[974, j]))

e = m["U"] @ np.linalg.inv(B).T; R = reponses(m["A"], T)             # l'histoire, choc par choc (3.8)
C = np.zeros((T, 3, 3))                                              # date, choc, série
for t in range(T):
    for h in range(t + 1): C[t] += (R[h] @ B * e[t - h]).T
base = Y[2:] - C.sum(axis=1); E = C[:, :, 1]                         # sans aucun choc ; effets sur la monnaie
for a, i, j in (("crise_2008", 24, 29), ("chute_2014", 47, 54), ("covid_2020", 69, 73), ("hausse_2021", 73, 81)): sortir("histoire_" + a, dict(pire=e[i:j, 0].min(), brent=Y[i + 2:j + 2, 0].sum(), monnaie=Y[i + 2:j + 2, 1].sum(), base=base[i:j, 1].sum(), choc_petrole=E[i:j, 0].sum(), choc_monnaie=E[i:j, 1].sum(), choc_prix=E[i:j, 2].sum()))

W = np.array([[4.0, -2], [2, 6]])                                    # l'effet vrai du choc 1 sur la série 2 vaut 0,5 : qui le retrouve ?
for n_ in (91, 400):
    S = []
    for _ in range(1000):
        v = normales(3 * (n_ + 50)).reshape(-1, 3); u = v[:, :2] @ W.T; X = np.zeros((n_ + 50, 2))
        for t in range(1, n_ + 50): X[t] = A @ X[t - 1] + u[t]
        k = var(X[50:], np.ones((n_, 1)), 1); s = (v[:, 0] + v[:, 2])[51:]; s = s - s.mean(); L = longterme(k["V"], k["A"]); a = s @ k["U"]; S.append([k["V"][1, 0] / k["V"][0, 0], L[1, 0] / L[0, 0], a[1] / a[0]])      # (3.11) : s est l'instrument
    S = np.sort(np.array(S), axis=0)
    for j, a in enumerate(("recursif", "long", "instrument")): sortir(f"simulation_{n_}_{a}", dict(mediane=(S[499, j] + S[500, j]) / 2, bas=S[24, j], haut=S[974, j]))
