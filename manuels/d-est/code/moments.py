# Méthode des moments généralisés, équations (5.1) à (5.8) : deux enquêtes, loi gamma pour 48 wilayas, consommation américaine et simulation, NumPy
import math
import numpy as np

g0 = 20270415
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def digamma(x):                                                      # dérivée de ln Gamma : on monte jusqu'à 12, puis série
    s = 0.0
    while x < 12: s -= 1 / x; x += 1
    z = 1 / x**2; return s + math.log(x) - 0.5 / x - z * (1 / 12 - z * (1 / 120 - z * (1 / 252 - z * (1 / 240 - z / 132))))
def trigamma(x):
    s = 0.0
    while x < 12: s += 1 / x**2; x += 1
    z = 1 / x**2; return s + 1 / x + z / 2 + z / x * (1 / 6 - z * (1 / 30 - z * (1 / 42 - z * (1 / 30 - z * 5 / 66))))
def proba(x, q):                                                     # loi du khi-deux, 1, 2 ou 3 degrés
    if q == 2: return math.exp(-x / 2)
    p = math.erfc(math.sqrt(x / 2)); return p if q == 1 else p + math.sqrt(2 * x / math.pi) * math.exp(-x / 2)
def gmm(f, t, W, etapes):                                            # f(t) rend les conditions, ligne par ligne, et leurs dérivées moyennes G
    t = np.array(t); R = []
    for _ in range(etapes):
        for _ in range(300):
            F, G = f(t); pas = np.linalg.solve(G.T @ W @ G, G.T @ W @ F.mean(axis=0)); pas = pas / max(1, 2 * abs(pas).max()); t = t - pas      # minimum de (5.3)
            if abs(pas).max() < 1e-13: break
        F, G = f(t); n = len(F); S = F.T @ F / n; C = np.linalg.inv(G.T @ W @ G) @ G.T @ W; m = F.mean(axis=0); R.append((t, np.sqrt(np.diag(C @ S @ C.T) / n), n * m @ np.linalg.solve(S, m))); W = np.linalg.inv(S)      # (5.4), (5.6), puis W = 1/S (5.5)
    return R
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")

a, b, s, r = 10, 13, 1, 2; w = r**2 / (s**2 + r**2); m = w * a + (1 - w) * b                    # deux enquêtes : 10 % (1) et 13 % (2)
sortir("main", dict(poids=w, optimal=m, ecart_optimal=math.sqrt(1 / (1 / s**2 + 1 / r**2)), egal=(a + b) / 2, ecart_egal=math.sqrt(s**2 + r**2) / 2, J=(a - b)**2 / (s**2 + r**2), p_J=proba((a - b)**2 / (s**2 + r**2), 1)))

d = np.genfromtxt("../donnees/wilayas.csv", delimiter=",", names=True, encoding="utf-8", usecols=range(1, 7)); y = 1000 * d["creations"] / d["population"]
def gamma(y):                                                        # trois conditions pour deux paramètres : moyenne, carré, logarithme
    def f(t): k, m = t; return np.column_stack([y - m, y**2 - m**2 * (1 + 1 / k), np.log(y) - digamma(k) + math.log(k / m)]), np.array([[0, -1], [m**2 / k**2, -2 * m * (1 + 1 / k)], [-trigamma(k) + 1 / k, -1 / m]])
    return f
for nom, v in (("gamma", y), ("gamma_sans", y[y < y.max()])):        # la seconde ligne retire Tipaza
    t, e, J = gmm(gamma(v), [4., v.mean()], np.eye(3), 30)[-1]; sortir(nom, dict(forme=t[0], ecart_forme=e[0], moyenne=t[1], ecart_moyenne=e[1], J=J, p_J=proba(J, 1)))

d = np.genfromtxt("../donnees/euler.csv", delimiter=",", names=True); c = d["consommation"] / d["population"]; g = c[1:] / c[:-1]; R = (1 + d["taux"][:-1] / 400) * d["prix"][:-1] / d["prix"][1:]      # croissance de la consommation par tête ; rendement réel d'un bon du Trésor
def euler(g, R, Z):                                                  # (5.8)
    def f(t): h = g**-t[1] * R; return Z * (t[0] * h - 1)[:, None], np.column_stack([(Z * h[:, None]).mean(axis=0), -t[0] * (Z * (np.log(g) * h)[:, None]).mean(axis=0)])
    return f
sortir("euler", dict(croissance=100 * (g.mean() - 1), rendement=100 * (R.mean() - 1))); x, r = 100 * (g - 1), 100 * (R - 1)
for nom, L, V in (("croissance", 1, [x[:-1]]), ("taux", 1, [r[:-1]]), ("deux", 1, [x[:-1], r[:-1]]), ("retard2", 2, [x[:-2], r[:-2]]), ("quatre", 2, [x[1:-1], r[1:-1], x[:-2], r[:-2]])):
    Z = np.column_stack([np.ones(len(g) - L)] + V); q = gmm(euler(g[L:], R[L:], Z), [1., 1.], np.linalg.inv(Z.T @ Z / len(Z)), 30)
    for k, (t, e, J) in ((("", q[-1]),) if len(V) == 1 else (("1_", q[0]), ("2_", q[1]), ("", q[-1]))): sortir("euler_" + nom, {k + "beta": t[0], k + "ecart_beta": e[0], k + "gamma": t[1], k + "ecart_gamma": e[1], **({} if len(V) == 1 else {k + "J": J, k + "p": proba(J, len(V) - 1)})})

def normales(n): v = np.array([[u01(), u01()] for _ in range(n)]); a = np.sqrt(-2 * np.log(v[:, 0])); return np.concatenate([a * np.cos(2 * math.pi * v[:, 1]), a * np.sin(2 * math.pi * v[:, 1])])
seuil = {1: 3.841458820694124, 9: 16.918977604620448}; S = 2000      # simulation : y = x + u, avec L instruments ; la variance de u dépend du premier
for L in (2, 10):
    for n in (100, 500):
        F = np.zeros((S, 7))
        for i in range(S):
            N = normales(n * (L + 2) // 2).reshape(L + 2, n); Z = N[:L].T; e = N[L]; u = e * (0.5 + Z[:, 0]**2) / 1.5; x = math.sqrt(0.3 / L) * Z.sum(axis=1) + 0.6 * e + 0.8 * N[L + 1]; y = x + u
            a, c = Z.T @ x / n, Z.T @ y / n; W = np.linalg.inv(Z.T @ Z / n); v = np.zeros((2, 2))
            for k in range(2): b = a @ W @ c / (a @ W @ a); r = Z * (y - b * x)[:, None]; Q = r.T @ r / n; v[k] = b, math.sqrt(a @ W @ Q @ W @ a / n) / (a @ W @ a); W1, W = W, np.linalg.inv(Q)
            m = c - a * v[1, 0]; J = n * m @ W1 @ m; F[i] = v[0, 0], abs(v[0, 0] - 1) < 1.96 * v[0, 1], v[1, 0], abs(v[1, 0] - 1) < 1.96 * v[1, 1], J > seuil[L - 1], (v[0, 0] - 1)**2, (v[1, 0] - 1)**2
        f = F.mean(axis=0); sortir(f"sim_{L}_{n}", dict(dmc=f[0], couverture_dmc=100 * f[1], gmm=f[2], couverture_gmm=100 * f[3], rejet_J=100 * f[4], erreur_dmc=math.sqrt(f[5]), erreur_gmm=math.sqrt(f[6])))
