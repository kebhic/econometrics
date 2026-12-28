# Modèles NARDL, équations (8.1) à (8.10) : six dates à la main, chômage et production aux États-Unis, prix, monnaie et pétrole en Algérie, puis des mondes où l'on connaît la vérité, NumPy
import math
from itertools import product
import numpy as np

g0 = 20270508
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n): v = np.array([[u01(), u01()] for _ in range((n + 1) // 2)]); a = np.sqrt(-2 * np.log(v[:, 0])); return np.concatenate([a * np.cos(2 * math.pi * v[:, 1]), a * np.sin(2 * math.pi * v[:, 1])])[:n]
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")
def couper(x): d = np.diff(x); return np.concatenate([[0], np.maximum(d, 0).cumsum()]), np.concatenate([[0], np.minimum(d, 0).cumsum()])      # (8.1) : hausses cumulées, baisses cumulées
def serie(y, x): return np.column_stack([y, *couper(x)])
def recul(p, q): return max([p - 1] + [v - 1 for v in q] + [0])      # nombre de dates perdues au début
def colonnes(Y, p, q, s, m, temps=0):                                # (8.3) : niveaux d'hier, variations passées de y, variations de chaque x, constante, saison, temps
    d = np.diff(Y, axis=0); t = np.arange(m, len(d)); f = np.array([[1] + [(i % s == j) - 1 / s for j in range(s - 1)] + [(i - len(t) / 2) / 10] * temps for i in range(len(t))])
    return np.column_stack([Y[t]] + [d[t - i, :1] for i in range(1, p)] + [d[t - i, j:j + 1] for j, v in enumerate(q, 1) for i in range(v)] + [f]), d[t, 0]
def carres(X, y): I = np.linalg.inv(X.T @ X); b = I @ (X.T @ y); return b, y - X @ b, I
def estimer(Y, p, q, s, temps=0):                                    # (8.4) à (8.7) : F, t, effets de long terme, et les deux tests d'égalité
    X, y = colonnes(Y, p, q, s, recul(p, q), temps); b, e, I = carres(X, y); N, K = X.shape; V = I * (e @ e) / (N - K); h = Y.shape[1]; r = dict(T=N, F=b[:h] @ np.linalg.solve(V[:h, :h], b[:h]) / h, t=b[0] / math.sqrt(V[0, 0]), rho=b[0])
    def rapport(w): g = -(w @ b) / b[0]; v = w.copy(); v[0] += g; return g, math.sqrt(v @ V @ v) / abs(b[0])          # un rapport et son écart-type, méthode delta
    for j in range(1, h): r[f"b{j}"], r[f"e{j}"] = rapport(np.eye(K)[j])
    if h == 3:
        g, v = rapport(np.eye(K)[1] - np.eye(K)[2]); r["long"] = g / v; o = h + p - 1; w = np.zeros(K); w[o:o + q[0]] = 1; w[o + q[0]:o + q[0] + q[1]] = -1
        if q[0] + q[1]: r["court"] = (w @ b) / math.sqrt(w @ V @ w)
    return r
def memoire(X, y, h=4): e = carres(X, y)[1]; u = carres(np.column_stack([X] + [np.concatenate([np.zeros(i), e[:-i]]) for i in range(1, h + 1)]), e)[1]; return len(e) * (1 - u @ u / (e @ e))      # les erreurs ont-elles de la mémoire ? seuil à 5 % : 9,49
def choisir(Y, s, critere="bic", M=4):                               # p de 1 à M, chaque q de 0 à M, sur les mêmes dates
    def note(c): X, y = colonnes(Y, c[0], c[1:], s, M - 1); e = carres(X, y)[1]; return len(y) * math.log(e @ e / len(y)) + (2 if critere == "aic" else math.log(len(y))) * X.shape[1]
    return min(product(range(1, M + 1), *[range(M + 1)] * (Y.shape[1] - 1)), key=note)
def rejouer(y, x, p, q, s, r, N, temps=0):                           # histoires sans aucun lien durable, mais avec les mêmes surprises ; x est retiré, puis coupé en hausses et baisses
    Y = serie(y, x); d = np.diff(Y, axis=0); dx = np.diff(x); n = len(dx); m = max(recul(p, q), 1); Z, v = colonnes(Y, p, q, s, m); Z = Z[:, 3:]; g, e, _ = carres(Z, v); f = Z[:, Z.shape[1] - s:]; W = np.column_stack([dx[m - i:n - i] for i in range(1, m + 1)] + [f]); G, ex, _ = carres(W, dx[m:]); T = n - m; L = np.zeros((N, 3)); fy, fx = f @ g[len(g) - s:], f @ G[m:]
    for i in range(N):
        a, b = d[:, 0].copy(), dx.copy(); k = [int(u01() * T) for _ in range(T)]
        for t in range(m, n):
            b[t] = fx[t - m] + ex[k[t - m]] + sum(G[j] * b[t - 1 - j] for j in range(m))
            a[t] = fy[t - m] + e[k[t - m]] + sum(c * w for c, w in zip(g, [a[t - j] for j in range(1, p)] + [max(b[t - j], 0) for j in range(q[0])] + [min(b[t - j], 0) for j in range(q[1])]))
        z = estimer(serie(np.concatenate([[0], a.cumsum()]), np.concatenate([[0], b.cumsum()])), p, q, s, temps); L[i] = z["F"], z["t"], abs(z["long"])
    return dict(rejeu_F=(1 + (L[:, 0] >= r["F"]).sum()) / (N + 1), rejeu_t=(1 + (L[:, 1] <= r["t"]).sum()) / (N + 1), rejeu_long=(1 + (L[:, 2] >= abs(r["long"])).sum()) / (N + 1), fausse=100 * (L[:, 2] > 1.96).mean())
def ecrire(nom, y, x, p, q, s, N=0, temps=0):
    Y = serie(y, x); r = estimer(Y, p, q, s, temps) | dict(p=p, q1=q[0], q2=q[1], memoire=memoire(*colonnes(Y, p, q, s, recul(p, q), temps)))
    if N: r |= rejouer(y, x, p, q, s, r, N, temps)
    sortir(nom, r); return r
def resume(nom, y, x, j, s, temps=0): Y = serie(y, x); r = estimer(Y, j, [j, j], s, temps); sortir(nom, {c: r[c] for c in ("F", "t", "long", "court")} | dict(memoire=memoire(*colonnes(Y, j, [j, j], s, recul(j, [j, j]), temps))))      # le même modèle avec j retards partout
def chemin(b, p, q, j, H):                                           # (8.8) : x monte (j = 1) ou baisse (j = 2) de 1 pour toujours ; où est y, h dates plus tard ?
    o = 3 + p - 1 + (q[0] if j == 2 else 0); w = b[o:o + q[j - 1]]; g = 1 if j == 1 else -1; y = [0.0]; d = []
    for t in range(H + 1): v = b[0] * y[-1] + (g * b[j] if t else 0) + sum(b[2 + i] * d[-i] for i in range(1, p) if i <= len(d)) + (g * w[t] if t < len(w) else 0); d.append(v); y.append(y[-1] + v)
    return np.array(y[1:])
def quantile(v, a): v = np.sort(v); return v[int(a * (len(v) + 1) + 1e-9) - 1]

dx, dy = np.array([1, -1, 2, -2, 1, -1.0]), np.array([1, -2, 1, -3, 0, -1.0])                                          # six dates, à la main
up, dn = np.maximum(dx, 0), np.minimum(dx, 0); a, b = up @ dy / (up @ up), dn @ dy / (dn @ dn); s2 = ((dy - a * up - b * dn) ** 2).sum() / 4; sortir("main", dict(hausse=a, baisse=b, variance=s2, t=(a - b) / math.sqrt(s2 / (up @ up) + s2 / (dn @ dn))))
c = np.array([-0.5, 0.2, 0.6, 0.1, 0.5]); sortir("main", {f"{n}{h}": v[h] for n, v in (("h", chemin(c, 1, [1, 1], 1, 30)), ("b", chemin(c, 1, [1, 1], 2, 30))) for h in (0, 1, 2, 30)})

d = np.genfromtxt("../donnees/etats_unis.csv", delimiter=",", names=True); x, y = 100 * np.log(d["pib"]), d["chomage"]; H = (0, 1, 2, 4, 8, 20, 40)      # États-Unis, 1959 à 2009
L = np.column_stack([y, x]); p, *q = choisir(L, 1); sortir("us_droit", estimer(L, p, q, 1) | dict(p=p, q1=q[0], memoire=memoire(*colonnes(L, p, q, 1, recul(p, q)))))
Y = serie(y, x); p, *q = choisir(Y, 1); ecrire("us_bic", y, x, p, q, 1, 499); pa, *qa = choisir(Y, 1, "aic"); ecrire("us_aic", y, x, pa, qa, 1); ecrire("us_temps", y, x, p, q, 1, temps=1)
for j in (1, 2, 3, 4): resume(f"us_{j}", y, x, j, 1)
for nom, i, j in (("avant_1984", 0, 100), ("depuis_1984", 100, 203), ("avant_2008", 0, 196)): ecrire(f"us_{nom}", y[i:j], x[i:j], p, q, 1)
z = x - np.diff(x).mean() * np.arange(len(x)); Z = serie(y, z); pa, *qa = choisir(Z, 1); ecrire("us_moyenne", y, z, pa, qa, 1); c = carres(*colonnes(Z, pa, qa, 1, recul(pa, qa)))[0]; sortir("us_moyenne", dict(h4=chemin(c, pa, qa, 1, 4)[4], b4=chemin(c, pa, qa, 2, 4)[4]))      # on coupe à la croissance moyenne, et non à zéro
X, v = colonnes(Y, p, q, 1, recul(p, q)); b, e, _ = carres(X, v); m = recul(p, q); A, B = chemin(b, p, q, 1, 40), chemin(b, p, q, 2, 40); R = np.zeros((499, 3, 41))
for i in range(499):                                                 # (8.9) : l'incertitude des chemins ; x reste le même, les surprises de y sont retirées
    k = [int(u01() * len(e)) for _ in range(len(e))]; w = list(Y[:m + 1, 0])
    for t in range(len(e)): w.append(w[-1] + b[0] * w[-1] + sum(b[2 + j] * (w[-j] - w[-j - 1]) for j in range(1, p)) + X[t, p + 2:] @ b[p + 2:] + X[t, 1:3] @ b[1:3] + e[k[t]])
    c = carres(*colonnes(np.column_stack([w, Y[:, 1:]]), p, q, 1, m))[0]; R[i, 0], R[i, 1] = chemin(c, p, q, 1, 40), chemin(c, p, q, 2, 40); R[i, 2] = R[i, 0] + R[i, 1]
for n, v, j in (("hausse", A, 0), ("baisse", B, 1), ("somme", A + B, 2)): sortir(f"us_{n}", {f"{z}{h}": f for h in H for z, f in (("h", v[h]), ("bas", quantile(R[:, j, h], 0.025)), ("haut", quantile(R[:, j, h], 0.975)))})

d = np.genfromtxt("../donnees/algerie_petrole.csv", delimiter=",", names=True); q3 = lambda v: v.reshape(-1, 3); x, P, M2 = 100 * np.log(q3(d["brent"]).mean(axis=1)), 100 * np.log(q3(d["ipc"]).mean(axis=1)), 100 * np.log(q3(d["m2"])[:, 2])      # Algérie, par trimestre
h, b = couper(x); t = np.arange(92.0); sortir("alg", dict(hausses=h[-1], baisses=b[-1], n_hausses=(np.diff(x) > 0).sum(), corr_h=np.corrcoef(h, t)[0, 1], corr_b=np.corrcoef(b, t)[0, 1], corr_chemin=np.corrcoef(h - b, t)[0, 1], corr_x=np.corrcoef(x, t)[0, 1]))
for nom, y in (("prix", P), ("monnaie", M2)):
    p, *q = choisir(serie(y, x), 4); ecrire(nom, y, x, p, q, 4, 499); ecrire(f"{nom}_temps", y, x, p, q, 4, 499, 1)
    for j in (1, 2, 3, 4): resume(f"{nom}_{j}", y, x, j, 4); resume(f"{nom}_{j}_temps", y, x, j, 4, 1)

for k, pente in (("sans", 0), ("avec", 0.5)):                        # les seuils quand x est coupé en deux, sans aucun lien
    L = np.zeros((2000, 2))
    for i in range(2000): w = normales(400).reshape(200, 2); r = estimer(serie(w[:, 0].cumsum(), (w[:, 1] + pente).cumsum()), 1, [0, 0], 1); L[i] = r["F"], r["t"]
    L.sort(axis=0); sortir(f"bornes_{k}", dict(F=L[1899, 0], t=L[99, 1]))
def monde(nom, pente, lien, bh, bb):                                 # 92 dates : on compte les liens trouvés, et les fausses différences entre hausses et baisses
    C = np.zeros(5)
    for _ in range(1000):
        w = normales(184).reshape(92, 2); x = w[:, 1].cumsum(); u = bh * couper(x)[0] + bb * couper(x)[1]; y = np.zeros(92)
        for t in range(1, 92): y[t] = y[t - 1] + pente + w[t, 0] - lien * (y[t - 1] - u[t - 1])
        r, z = estimer(serie(y, x), 1, [1, 1], 1), estimer(serie(y, x), 1, [1, 1], 1, 1); l = estimer(np.column_stack([y, x]), 1, [1], 1); C += [r["F"] > 5.73 and r["t"] < -3.53, l["F"] > 5.73 and l["t"] < -3.22, abs(r["long"]) > 1.96, abs(z["long"]) > 1.96, abs(r["court"]) > 1.96]
    sortir(f"monde_{nom}", dict(lien=C[0] / 10, lien_droit=C[1] / 10, long=C[2] / 10, long_temps=C[3] / 10, court=C[4] / 10))
for nom, v in (("rien", (0, 0, 0, 0)), ("rien_monte", (0.5, 0, 0, 0)), ("rien_monte_vite", (1, 0, 0, 0)), ("egal", (0, 0.2, 1, 1)), ("inegal", (0, 0.2, 1, 0.5))): monde(nom, *v)
d = np.genfromtxt("../donnees/etats_unis.csv", delimiter=",", names=True); x, y = 100 * np.log(d["pib"]), d["chomage"]; p, *q = choisir(serie(y, x), 1); ecrire("us_temps_rejoue", y, x, p, q, 1, 499, 1)      # dernière vérification : le lien américain, avec le temps
