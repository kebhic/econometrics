# VAR bayésiens, équations (9.1) à (9.10) : un coefficient à la main, neuf séries américaines et un examen de prévision, le pétrole et la monnaie en Algérie, puis des mondes où l'on connaît la vérité, NumPy
import math
import numpy as np

g0 = 20270509
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n): v = np.array([[u01(), u01()] for _ in range((n + 1) // 2)]); a = np.sqrt(-2 * np.log(v[:, 0])); return np.concatenate([a * np.cos(2 * math.pi * v[:, 1]), a * np.sin(2 * math.pi * v[:, 1])])[:n]
def tableau(n, k): return normales(n * k).reshape(n, k)
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")
def bloc(Y, p, F=None): T = len(Y); X = np.column_stack([Y[p - l:T - l] for l in range(1, p + 1)] + [np.ones(T - p)] + ([F[p:]] if F is not None else [])); return X, Y[p:]      # (9.2) : retards, constante, saison
def mco(X, Z): return np.linalg.solve(X.T @ X, X.T @ Z)
def tailles(Y, p=4):                                                 # la variance des surprises de chaque série, prise seule
    s = []
    for j in range(Y.shape[1]): X, z = bloc(Y[:, [j]], p); e = z - X @ mco(X, z); s.append((e ** 2).sum() / (len(z) - p - 1))
    return np.array(s)
GRILLE = (0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1, 2, 10)
def bayes(Y, p, lam, d, F=None, s2=None):                            # (9.3) à (9.9) : l'idée de départ, puis les données
    X, Z = bloc(Y, p, F); n = Y.shape[1]; T, K = X.shape; s2 = tailles(Y) if s2 is None else s2; w = np.full(K, 1e-6)
    for l in range(1, p + 1): w[(l - 1) * n:l * n] = l * l * s2 / lam ** 2
    B0 = np.zeros((K, n)); B0[range(n), range(n)] = d; A = X.T @ X + np.diag(w); B = np.linalg.solve(A, X.T @ Z + w[:, None] * B0); E, D = Z - X @ B, B - B0; S = np.diag(s2) + E.T @ E + D.T @ (w[:, None] * D); ld = lambda M: 2 * np.log(np.diag(np.linalg.cholesky(M))).sum()
    return dict(B=B, A=A, S=S, nu=T + n + 2, T=T, p=p, lam=lam, note=n / 2 * np.log(w).sum() - n / 2 * ld(A) + (n + 2) / 2 * np.log(s2).sum() - (T + n + 2) / 2 * ld(S))
def meilleur(Y, p, d, F=None, G=GRILLE): s2 = tailles(Y); return max((bayes(Y, p, l, d, F, s2) for l in G), key=lambda r: r["note"])      # (9.9) : la force que les données préfèrent
def prevoir(Y, B, p, H):
    L = list(Y[-p:])
    for _ in range(H): L.append(np.concatenate([L[-l] for l in range(1, p + 1)] + [[1]]) @ B)
    return np.array(L[p:])
def tirer(r):                                                        # (9.7) : un tirage de la loi a posteriori
    n = len(r["S"]); W = tableau(r["nu"], n); C = np.linalg.cholesky(r["S"]); S = C @ np.linalg.inv(W.T @ W) @ C.T; return r["B"] + np.linalg.cholesky(np.linalg.inv(r["A"])) @ tableau(len(r["B"]), n) @ np.linalg.cholesky(S).T, S
def effets(B, S, p, H, choc=10):                                     # une surprise sur la première série ; effets cumulés
    n = len(S); c = np.linalg.cholesky(S)[:, 0]; I = [choc * c / c[0]]
    for h in range(1, H + 1): I.append(sum(I[h - l] @ B[(l - 1) * n:l * n] for l in range(1, min(p, h) + 1)))
    return np.cumsum(I, axis=0)
def quantile(v, a): v = np.sort(v); return v[int(a * (len(v) + 1) + 1e-9) - 1]

x, y = np.array([1, 1, 1, 1.0]), np.array([1, 0, 1, 0.0]); sortir("main", dict(mco=x @ y / (x @ x), vers_0=(x @ y) / (x @ x + 4), vers_1=(x @ y + 4) / (x @ x + 4), fort=(x @ y) / (x @ x + 36), faible=(x @ y) / (x @ x + 0.25), ligne=(np.append(x, 2) @ np.append(y, 0)) / (np.append(x, 2) @ np.append(x, 2))))      # un coefficient, à la main

d = np.genfromtxt("../donnees/etats_unis_9.csv", delimiter=",", names=True); N = d.dtype.names[2:]; delta = np.array([0, 0, 1, 1, 0, 0, 0, 0, 0.0])      # États-Unis, neuf séries, 1959 à 2009
Y = np.column_stack([d[c][1:] if c in ("chomage", "taux") else 400 * np.diff(np.log(d[c])) for c in N])
for n in (3, 4, 9):
    s2 = tailles(Y[:, :n]); L = [bayes(Y[:, :n], 4, l, delta[:n], s2=s2)["note"] for l in GRILLE]; m = max(L); sortir(f"us_{n}", dict(coefficients=n * (4 * n + 1), force=GRILLE[L.index(m)]) | {f"note_{l}": v - m for l, v in zip(GRILLE, L)})
P, R, H = {}, range(100, len(Y) - 3), 4                              # l'examen : on prévoit sans connaître la suite, puis on compare
for t in R:
    W, V = Y[:t], Y[t:t + H, :3]; faute = lambda k, Q: P.setdefault(k, []).append(Q[:, :3] - V)
    faute("simple", np.where(delta == 1, W[-1], W.mean(axis=0))[None].repeat(H, 0)); faute("seule", np.column_stack([prevoir(W[:, [j]], mco(*bloc(W[:, [j]], 4)), 4, H) for j in range(3)]))
    for n in (3, 4, 9):
        w, s2 = W[:, :n], tailles(W[:, :n]); faute(f"mco_{n}", prevoir(w, mco(*bloc(w, 4)), 4, H)); L = [bayes(w, 4, l, delta[:n], s2=s2) for l in GRILLE]; r = max(L, key=lambda z: z["note"]); faute(f"bayes_{n}", prevoir(w, r["B"], 4, H)); P.setdefault(f"force_{n}", []).append(r["lam"])
        if n == 9: [faute(f"fixe_{z['lam']}", prevoir(w, z["B"], 4, H)) for z in L]
    faute("un_retard_9", prevoir(W, mco(*bloc(W, 1)), 1, H))
for k, v in P.items():
    if k[:5] == "force": sortir(f"examen_{k}", dict(min=min(v), max=max(v)))
    else: e = np.sqrt((np.array(v) ** 2).mean(axis=0)); sortir(f"examen_{k}", {f"{c}_{h + 1}": e[h, j] for h in (0, 3) for j, c in enumerate(("pib", "prix", "chomage"))})
def duel(a, b, j, h, fin=None):                                      # l'écart entre deux méthodes dépasse-t-il le hasard ? moyenne des différences, écart-type robuste
    q = (np.array(P[a])[:fin, h, j] ** 2 - np.array(P[b])[:fin, h, j] ** 2); m = q.mean(); u = q - m; T = len(u); return m / math.sqrt((u @ u + 2 * sum((1 - i / 5) * (u[i:] @ u[:-i]) for i in range(1, 5))) / T ** 2)
avant = 92                                                           # examens dont le dernier trimestre à prévoir est avant 2008
for a, b in (("mco_9", "bayes_9"), ("bayes_9", "seule"), ("bayes_9", "bayes_3")): sortir(f"duel_{a}_{b}", {f"{c}_{h + 1}{s}": duel(a, b, j, h, f) for h in (0, 3) for j, c in enumerate(("pib", "prix", "chomage")) for s, f in (("", None), ("_avant", avant))})

d = np.genfromtxt("../donnees/algerie_petrole.csv", delimiter=",", names=True); q3 = lambda v: v.reshape(-1, 3); Y = 100 * np.diff(np.log(np.column_stack([q3(d["brent"]).mean(axis=1), q3(d["m2"])[:, 2], q3(d["ipc"]).mean(axis=1)])), axis=0); F = np.array([[(i % 4 == j) - 0.25 for j in range(3)] for i in range(len(Y))])      # Algérie, par trimestre
for p in range(1, 9):
    r = meilleur(Y, p, np.zeros(3), F); X, Z = bloc(Y, p, F); b = mco(X, Z); e = Z - X @ b; A, C = effets(r["B"], r["S"] / (r["T"] + 1), p, 8), effets(b, e.T @ e / (len(Z) - X.shape[1]), p, 8); sortir(f"alg_{p}", dict(force=r["lam"], bayes_4=A[4, 1], bayes_8=A[8, 1], mco_4=C[4, 1], mco_8=C[8, 1], prix_bayes_4=A[4, 2], prix_mco_4=C[4, 2]))
for nom, p, l in (("bayes_2", 2, None), ("bayes_4", 4, None), ("vague_4", 4, 10), ("strict_4", 4, 0.05)):      # ce que l'on sait vraiment : 999 tirages
    r = meilleur(Y, p, np.zeros(3), F) if l is None else bayes(Y, p, l, np.zeros(3), F); L = np.array([effets(*tirer(r), p, 8)[[0, 1, 2, 4, 6, 8], 1] for _ in range(999)]); sortir(f"tirages_{nom}", {f"{c}{h}": quantile(L[:, i], a) for i, h in enumerate((0, 1, 2, 4, 6, 8)) for c, a in (("bas", 0.025), ("milieu", 0.5), ("haut", 0.975))} | dict(positif=100 * (L[:, 3] > 0).mean()))

def monde(nom, A1, A2):                                              # six séries, 80 dates : l'erreur que l'on pouvait éviter, et la confiance à donner aux intervalles
    n = 6; C = np.zeros(8); B = np.vstack([A1.T, A2.T, np.zeros(n)])
    for _ in range(500):
        e = tableau(102, n)
        for t in range(2, 102): e[t] += A1 @ e[t - 1] + A2 @ e[t - 2]
        y = e[20:]; X, Z = bloc(y, 2); b = mco(X, Z); r = meilleur(y, 2, np.zeros(n)); v = np.concatenate([y[-1], y[-2], [1]]); u = Z - X @ b; I, J = np.linalg.inv(X.T @ X), np.linalg.inv(r["A"]); f = lambda Q: ((v @ (Q - B)) ** 2).mean()
        ok = lambda Q, M, s, k, j: abs(Q[k, j] - B[k, j]) < 1.96 * math.sqrt(M[k, k] * s[j, j]); s, z = u.T @ u / (len(Z) - X.shape[1]), r["S"] / (r["T"] + 1); C += [f(b), f(r["B"]), f(np.zeros_like(B)), ok(b, I, s, 0, 0), ok(r["B"], J, z, 0, 0), ok(b, I, s, 7, 0), ok(r["B"], J, z, 7, 0), r["lam"]]
    sortir(f"monde_{nom}", dict(erreur_mco=C[0] / 500, erreur_bayes=C[1] / 500, erreur_moyenne=C[2] / 500, propre_mco=C[3] / 5, propre_bayes=C[4] / 5, croise_mco=C[5] / 5, croise_bayes=C[6] / 5, force=C[7] / 500))
I6, G6 = np.eye(6), np.roll(np.eye(6), 1, axis=1); monde("calme", 0.5 * I6 + 0.1 * G6, 0 * I6); monde("croise", 0 * I6, 0.7 * G6)
