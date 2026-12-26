# Modèles ordonnés, équations (4.1) à (4.9) : seuils, maximum de vraisemblance par la méthode de Newton, effets par niveau, test des pentes parallèles, simulations, NumPy
import math
import numpy as np

L = lambda z: 1 / (1 + np.exp(-z))
Phi = np.vectorize(lambda z: 0.5 * math.erfc(-z / math.sqrt(2)))
def courbe(z, loi):                                                  # fonction de répartition, densité, dérivée de la densité
    if loi == "logit": f = L(z) * L(-z); return L(z), f, f * (L(-z) - L(z))
    f = np.exp(-z * z / 2) / math.sqrt(2 * math.pi); return Phi(z), f, -z * f
def ordonne(y, X, w=None, loi="logit"):                              # Newton sur la log-vraisemblance (4.4) ; rend les pentes puis les seuils, la matrice des variances, la log-vraisemblance
    J, (n, k) = int(y.max()), X.shape; w = np.ones(n) if w is None else w; h = y.astype(int); E = np.eye(J + 1)[:, 1:J]
    B, A = np.hstack([-X, E[np.minimum(h, J) % J]]), np.hstack([-X, E[h - 1]]); haut, bas = np.where(h == J, 40.0, 0.0), np.where(h == 1, -40.0, 0.0)         # les deux bouts valent plus et moins l'infini : 40 suffit
    part = np.array([w[h <= j].sum() for j in range(1, J)]) / w.sum(); t = np.r_[np.zeros(k), np.log(part / (1 - part))]
    for _ in range(100):
        (Fb, fb, db), (Fa, fa, da) = courbe(B @ t + haut, loi), courbe(A @ t + bas, loi); p = Fb - Fa
        g = B.T @ (w * fb / p) - A.T @ (w * fa / p); M = (B * (w * fb * fa / p**2)[:, None]).T @ A
        H = (B * (w * (db / p - (fb / p)**2))[:, None]).T @ B - (A * (w * (da / p + (fa / p)**2))[:, None]).T @ A + M + M.T
        pas = np.linalg.solve(H, g); t = t - pas
        if np.abs(pas).max() < 1e-11: break
    return t, np.linalg.inv(-H), (w * np.log(p)).sum()
def niveaux(t, X, J):                                                # probabilité de chaque niveau (4.2), et sa dérivée pour chaque coefficient
    k = X.shape[1]; S = [None] + [np.hstack([-X, np.tile(np.eye(J - 1)[j], (len(X), 1))]) for j in range(J - 1)] + [None]
    F = [np.zeros(len(X))] + [L(s @ t) for s in S[1:J]] + [np.ones(len(X))]; G = [np.zeros((len(X), k + J - 1))] + [(f * (1 - f))[:, None] * s for f, s in zip(F[1:J], S[1:J])] + [np.zeros((len(X), k + J - 1))]
    return [F[j + 1] - F[j] for j in range(J)], [G[j + 1] - G[j] for j in range(J)]
def effets(t, V, X0, X1, J, w):                                      # effet moyen du passage de X0 à X1 sur chaque niveau (4.6), et son écart-type
    (p, g), (q, h) = niveaux(t, X0, J), niveaux(t, X1, J); w = w / w.sum(); m = len(t); r = []
    for j in range(J): d = w @ (h[j] - g[j]); r.append((w @ (q[j] - p[j]), math.sqrt(d @ V[:m, :m] @ d)))
    return r
def logit(y, X, w):                                                  # logit à deux réponses, avec des poids (chapitre 2)
    b = np.zeros(X.shape[1])
    for _ in range(100):
        p = L(X @ b); I = np.linalg.inv((X * (w * p * (1 - p))[:, None]).T @ X); pas = I @ X.T @ (w * (y - p)); b = b + pas
        if np.abs(pas).max() < 1e-11: break
    return b, I, p
def coupures(y, X, w):                                               # un logit par coupure (4.7), puis test de Brant (4.8) : toutes les pentes, et chaque variable
    J, k = int(y.max()), X.shape[1]; Z = np.column_stack([np.ones(len(y)), X]); S = [logit((y > j) * 1.0, Z, w) for j in range(1, J)]; C = np.zeros(((J - 1) * k, (J - 1) * k))
    for a in range(J - 1):
        for b in range(a, J - 1):
            c = S[a][1] @ ((Z * (w * S[b][2] * (1 - S[a][2]))[:, None]).T @ Z) @ S[b][1]; C[a * k:(a + 1) * k, b * k:(b + 1) * k] = c[1:, 1:]; C[b * k:(b + 1) * k, a * k:(a + 1) * k] = c[1:, 1:].T
    b = np.concatenate([s[0][1:] for s in S]); D = np.kron(np.hstack([np.ones((J - 2, 1)), -np.eye(J - 2)]), np.eye(k)); d = D @ b; W = D @ C @ D.T; T = d @ np.linalg.solve(W, d)
    seul = [d[v::k] @ np.linalg.solve(W[v::k, v::k], d[v::k]) for v in range(k)]; return b.reshape(J - 1, k), np.sqrt(np.diag(C)).reshape(J - 1, k), T, seul
def change(X, j, v): Z = X.copy(); Z[:, j] = v; return Z

R = {}; y = np.array([1.0, 2, 3, 1, 2, 3]); X = np.array([[0.0], [0], [0], [1], [1], [1]]); w = np.array([40.0, 30, 30, 20, 30, 50]); t, V, v = ordonne(y, X, w); p, q = niveaux(t, np.array([[0.0], [1.0]]), 3)[0], None
R["main"] = dict(cote_1=math.log(2.0 / 3 / 0.25), cote_2=math.log(7 / 3), pente=t[0], ecart=math.sqrt(V[0, 0]), seuil_1=t[1], seuil_2=t[2]) | {f"p{j + 1}_{g}": p[j][i] for i, g in enumerate("AB") for j in range(3)}
g = np.genfromtxt("../donnees/logement.csv", delimiter=",", names=True); noms = g.dtype.names[1:7]; y, w = g["satisfaction"], g["nombre"]; X = np.column_stack([g[v] for v in noms])                          # 1 681 locataires, Copenhague
t, V, v = ordonne(y, X, w); u, _, vp = ordonne(y, X, w, "probit"); R["logement"] = dict(zip(noms, t)) | dict(seuil_1=t[6], seuil_2=t[7], vrais=v, vrais_probit=vp); R["ecart"] = dict(zip(noms, np.sqrt(np.diag(V)))); R["probit"] = dict(zip(noms, u))
Z = np.column_stack([np.ones(len(y)), X]); R["droite"] = dict(zip(noms, np.linalg.solve((Z * w[:, None]).T @ Z, Z.T @ (w * y))[1:]))                                                                           # droite sur les codes 1, 2, 3
for nom, a, b in (("influence", change(change(X, 0, 0), 1, 0), change(change(X, 0, 0), 1, 1)), ("terrasse", change(change(change(X, 2, 0), 3, 0), 4, 0), change(change(change(X, 2, 0), 3, 0), 4, 1)), ("contacts", change(X, 5, 0), change(X, 5, 1))):
    for j, (m, s) in enumerate(effets(t, V, a, b, 3, w), 1): R["effet_" + nom] = R.get("effet_" + nom, {}) | {f"n{j}": m, f"e{j}": s}
P = niveaux(t, np.array([[0.0, 0, 0, 0, 1, 0], [0, 1, 0, 0, 0, 1]]), 3)[0]; R["profil"] = {f"{n}_{j + 1}": P[j][i] for i, n in enumerate(("moins", "plus")) for j in range(3)}
b, e, T, s = coupures(y, X, w); R["brant_logement"] = dict(total=T) | {f"{n}_{j + 1}": b[j, i] for i, n in enumerate(noms) for j in range(2)}

g = np.genfromtxt("../donnees/sante.csv", delimiter=",", names=True); noms = g.dtype.names[1:]; y = g["sante"]; w = np.ones(len(y)); X = np.column_stack([g[v] for v in noms]); t, V, v = ordonne(y, X)               # 3 307 adultes, États-Unis, années 1970
R["sante"] = dict(zip(noms, t)) | {f"seuil_{j + 1}": t[5 + j] for j in range(3)} | dict(vrais=v); R["ecart_sante"] = dict(zip(noms, np.sqrt(np.diag(V))))
for nom, k, a in (("revenu", 0, 4), ("etudes", 1, 4)):
    for j, (m, s) in enumerate(effets(t, V, X, change(X, k, X[:, k] + a), 4, w), 1): R["effet_" + nom] = R.get("effet_" + nom, {}) | {f"n{j}": m, f"e{j}": s}
b, e, T, s = coupures(y, X, w); R["brant_sante"] = dict(total=T) | {"test_" + n: s[i] for i, n in enumerate(noms)}
for j in range(3): R[f"coupure_{j + 1}"] = dict(zip(noms, b[j])) | dict(ecart_revenu=e[j, 0], ecart_etudes=e[j, 1])
U = np.column_stack([w, X]); m = effets(t, V, X, change(X, 0, X[:, 0] + 4), 4, w)                                                                   # 4 000 dollars de plus : chance de dépasser chaque niveau, avec une pente commune puis avec trois pentes
for j in range(1, 4): c = logit((y > j) * 1.0, U, w)[0]; R["depasser"] = R.get("depasser", {}) | {f"commune_{j}": sum(r[0] for r in m[j:]), f"propre_{j}": (L(U @ c + 4 * c[1]) - L(U @ c)).mean()}

for nom, (a, b) in (("hautes", (0.5, 1.5)), ("basses", (-1.5, -0.5))):                                                                                     # même satisfaction moyenne, mais le groupe B est deux fois plus dispersé
    F = lambda s: np.diff([0, Phi(a / s), Phi(b / s), 1]); y = np.array([1.0, 2, 3, 1, 2, 3]); R["disperse_" + nom] = dict(probit_B=ordonne(y, np.array([[0.0], [0], [0], [1], [1], [1]]), np.r_[F(1), F(2)], "probit")[0][0], A3=F(1)[2], B3=F(2)[2])
g0 = 20270304
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
D = np.zeros((300, 5))
for i in range(300):                                                 # 300 fois 400 personnes ; pente vraie 0,8 ; quatre niveaux, seuils -1, 0,5 et 2
    x, z = np.array([(math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01()), u01()) for _ in range(400)]).T; s = 0.8 * x + np.log(z / (1 - z)); y = 1.0 + (s > -1) + (s > 0.5) + (s > 2)
    t, V, _ = ordonne(y, x[:, None]); b, I, _ = logit((y > 2) * 1.0, np.column_stack([np.ones(400), x]), np.ones(400)); c, K, _ = logit((y > 3) * 1.0, np.column_stack([np.ones(400), x]), np.ones(400)); D[i] = t[0], abs(t[0] - 0.8) < 1.96 * math.sqrt(V[0, 0]), b[1], c[1], ordonne(np.maximum(y, 2) - 1, x[:, None])[0][0]
R["sim"] = dict(quatre=D[:, 0].mean(), couverture=D[:, 1].mean(), coupe_2=D[:, 2].mean(), coupe_3=D[:, 3].mean(), trois=D[:, 4].mean(), dispersion_quatre=D[:, 0].std(), dispersion_coupe_2=D[:, 2].std(), dispersion_coupe_3=D[:, 3].std(), dispersion_trois=D[:, 4].std())
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<34} {val:.10g}")
