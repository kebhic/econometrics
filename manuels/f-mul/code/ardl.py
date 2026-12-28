# Modèles ARDL et test des bornes, équations (7.1) à (7.10) : huit dates à la main, demande de monnaie au Danemark, monnaie, pétrole et prix en Algérie, et trois simulations, NumPy
import math
from itertools import product
import numpy as np

g0 = 20270507
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n): v = np.array([[u01(), u01()] for _ in range((n + 1) // 2)]); a = np.sqrt(-2 * np.log(v[:, 0])); return np.concatenate([a * np.cos(2 * math.pi * v[:, 1]), a * np.sin(2 * math.pi * v[:, 1])])[:n]
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")
def fixes(n, s): return np.array([[1] + [(t % s == j) - 1 / s for j in range(s - 1)] for t in range(n)])                 # constante et saison
def colonnes(Y, p, q, s, m):                                         # (7.2) : niveaux d'hier, variations passées de y, variations de x à partir d'aujourd'hui
    d = np.diff(Y, axis=0); t = np.arange(m, len(d)); X = [Y[t]] + [d[t - i, :1] for i in range(1, p)] + [d[t - i, j:j + 1] for j, v in enumerate(q, 1) for i in range(v)]; return np.column_stack(X + [fixes(len(t), s)]), d[t, 0]
def carres(X, y): I = np.linalg.inv(X.T @ X); b = I @ (X.T @ y); e = y - X @ b; return b, e, I
def recul(p, q): return max([p - 1] + [v - 1 for v in q] + [0])      # nombre de dates perdues au début
def bornes(X, y, k):                                                 # (7.5), (7.6), (7.8) : F, t, relation de long terme et ses écarts-types
    b, e, I = carres(X, y); N, K = X.shape; v = e @ e / (N - K); V = v * I; h = k + 1; r = dict(T=N, F=b[:h] @ np.linalg.solve(V[:h, :h], b[:h]) / h, t=b[0] / math.sqrt(V[0, 0]), rho=b[0])
    for j in range(1, h): g = -b[j] / b[0]; r[f"b{j}"] = g; r[f"e{j}"] = math.sqrt(V[j, j] + 2 * g * V[0, j] + g * g * V[0, 0]) / abs(b[0])
    return r
def ardl(Y, p, q, s): return bornes(*colonnes(Y, p, q, s, recul(p, q)), Y.shape[1] - 1)
def memoire(X, y, h=4): e = carres(X, y)[1]; u = carres(np.column_stack([X] + [np.concatenate([np.zeros(i), e[:-i]]) for i in range(1, h + 1)]), e)[1]; return len(e) * (1 - u @ u / (e @ e))      # (7.10) : les erreurs ont-elles de la mémoire ? seuil à 5 % : 9,49
def choisir(Y, s, critere, M=4):                                     # p de 1 à M, chaque q de 0 à M, sur les mêmes dates
    def note(c): X, y = colonnes(Y, c[0], c[1:], s, M - 1); _, e, _ = carres(X, y); return len(y) * math.log(e @ e / len(y)) + (2 if critere == "aic" else math.log(len(y))) * X.shape[1]
    return min(product(range(1, M + 1), *[range(M + 1)] * (Y.shape[1] - 1)), key=note)
BORNES = {1: (4.94, 5.73, -2.86, -3.22), 2: (3.79, 4.85, -2.86, -3.53), 3: (3.23, 4.35, -2.86, -3.78)}                  # seuils à 5 % de Pesaran, Shin et Smith, constante libre : F, puis t
def verdict(v, bas, haut): return 1 if abs(v) > abs(haut) else 0 if abs(v) < abs(bas) else 0.5                          # (7.7) : 1 lien, 0 pas de lien, 0,5 on ne sait pas
def rejouer(Y, p, q, s, r, N):                                       # histoires fabriquées sans lien entre les niveaux, avec les mêmes surprises
    d = np.diff(Y, axis=0); n, h = d.shape; m = max(recul(p, q), 1); Z, y = colonnes(Y, p, q, s, m); Z = Z[:, h:]; g, e, _ = carres(Z, y); f = fixes(n - m, s); W = np.column_stack([d[m - i:n - i] for i in range(1, m + 1)] + [f]); G = np.linalg.solve(W.T @ W, W.T @ d[m:, 1:]); E = np.column_stack([e, d[m:, 1:] - W @ G]); T = n - m; L = np.zeros((N, 2)); a = Z.shape[1] - s; fy, fx = f @ g[a:], f @ G[h * m:]
    for i in range(N):
        D = np.vstack([d[:m], np.zeros((T, h))]); u = E[[int(u01() * T) for _ in range(T)]]
        for t in range(m, n):
            D[t, 1:] = fx[t - m] + u[t - m, 1:] + np.concatenate([D[t - j] for j in range(1, m + 1)]) @ G[:h * m]
            D[t, 0] = fy[t - m] + u[t - m, 0] + sum(c * w for c, w in zip(g, [D[t - j, 0] for j in range(1, p)] + [D[t - j, c] for c, v in enumerate(q, 1) for j in range(v)]))
        x = ardl(np.vstack([Y[:1], Y[0] + D.cumsum(axis=0)]), p, q, s); L[i] = x["F"], x["t"]
    return dict(rejeu_F=(1 + (L[:, 0] >= r["F"]).sum()) / (N + 1), rejeu_t=(1 + (L[:, 1] <= r["t"]).sum()) / (N + 1))
def ecrire(nom, Y, p, q, s, N=0):
    r = ardl(Y, p, q, s); B = BORNES[Y.shape[1] - 1]; r |= {"p": p} | {f"q{j}": v for j, v in enumerate(q, 1)} | dict(verdict_F=verdict(r["F"], B[0], B[1]), verdict_t=verdict(r["t"], B[2], B[3]), demi_vie=math.log(0.5) / math.log(1 + r["rho"]), memoire=memoire(*colonnes(Y, p, q, s, recul(p, q))))
    if N: r |= rejouer(Y, p, q, s, r, N)
    sortir(nom, r)
def chemin(Y, p, q, s, j, H):                                        # (7.9) : x_j monte de 1 pour toujours ; où est y, h dates plus tard ?
    b = carres(*colonnes(Y, p, q, s, recul(p, q)))[0]; h = Y.shape[1]; w = b[h + p - 1 + sum(q[:j - 1]):][:q[j - 1]]; y = [0.0]; d = []
    for t in range(H + 1): v = b[0] * y[-1] + (b[j] if t else 0) + sum(b[h + i - 1] * d[-i] for i in range(1, p) if i <= len(d)) + (w[t] if t < len(w) else 0); d.append(v); y.append(y[-1] + v)
    return y[1:]

a, x = np.array([1, 1, 1, 1, -1, -1, -1, -1.0]), np.array([1, 1, -1, -1, 1, 1, -1, -1.0]); sortir("main", bornes(np.column_stack([a, x, np.ones(8)]), np.array([1, 0, -1, -2, 2, 1, 0, -1.0]), 1))      # huit dates, à la main

d = np.genfromtxt("../donnees/danemark.csv", delimiter=",", names=True); Y = np.column_stack([d[c] for c in ("monnaie", "revenu", "obligations", "depots")])      # Danemark, 1974 à 1987
for c in ("bic", "aic"): p, *q = choisir(Y, 4, c, 3); ecrire(f"danemark_{c}", Y, p, q, 4, 499)
p, *q = choisir(Y[:, [1, 0, 2, 3]], 4, "bic", 3); ecrire("danemark_revenu", Y[:, [1, 0, 2, 3]], p, q, 4)

d = np.genfromtxt("../donnees/algerie_petrole.csv", delimiter=",", names=True); q3 = lambda v: v.reshape(-1, 3); Y = np.log(np.column_stack([q3(d["m2"])[:, 2], q3(d["brent"]).mean(axis=1), q3(d["ipc"]).mean(axis=1)]))      # Algérie, par trimestre
for c in ("bic", "aic"): p, *q = choisir(Y, 4, c); ecrire(f"algerie_{c}", Y, p, q, 4, 499)
for j in (1, 2, 3, 4): ecrire(f"algerie_{j}", Y, j, [j, j], 4)
p, *q = choisir(Y, 4, "bic"); m = chemin(Y, p, q, 4, 1, 400); sortir("chemin", {f"h{h}": 10 * m[h] for h in (0, 1, 4, 8, 20, 40)})
for nom, o in (("prix", [2, 0, 1]), ("petrole", [1, 0, 2])): p, *q = choisir(Y[:, o], 4, "bic"); ecrire(f"algerie_{nom}", Y[:, o], p, q, 4)

for k in (1, 2, 3):                                                  # les bornes, retrouvées avec des séries sans aucun lien
    for nom in ("bas", "haut"):
        L = np.zeros((2000, 2))
        for i in range(2000): w = normales(200 * (k + 1)).reshape(200, k + 1); w[:, 0] = w[:, 0].cumsum(); w[:, 1:] = w[:, 1:].cumsum(axis=0) if nom == "haut" else w[:, 1:]; r = ardl(w, 1, [0] * k, 1); L[i] = r["F"], r["t"]
        L.sort(axis=0); sortir(f"bornes_{k}_{nom}", dict(F=L[1899, 0], t=L[99, 1]))
for n in (92, 400):                                                  # sait-on répondre sans savoir si x est stationnaire ?
    for lien in (0, 1):
        for phi in (0.5, 0.9, 1):
            C = np.zeros(4)
            for _ in range(1000):
                e = normales(2 * n).reshape(n, 2); w = e.copy()
                for t in range(1, n): w[t, 1] += phi * w[t - 1, 1]; w[t, 0] += w[t - 1, 0] - 0.2 * lien * (w[t - 1, 0] - w[t - 1, 1])
                r = ardl(w, 1, [1], 1); f, g = verdict(r["F"], 4.94, 5.73), verdict(r["t"], -2.86, -3.22); C += [f == 1, f == 0.5, f == 0, f == 1 and g == 1]
            sortir(f"monde_{n}_{lien}_{phi}", dict(lien=C[0] / 10, doute=C[1] / 10, non=C[2] / 10, les_deux=C[3] / 10))
