# Modèles ARMA, équations (3.1) à (3.12) : prix du poisson à Fulton et hausse des prix à Alger, NumPy
import math
import numpy as np

def arma(y, p, q, m):                                                # moindres carrés conditionnels par Gauss-Newton (3.9), (3.10)
    n = len(y); X = np.column_stack([np.ones(n - m)] + [y[m - i:n - i] for i in range(1, p + 1)])
    b = np.append(np.linalg.solve(X.T @ X, X.T @ y[m:]), np.zeros(q)); e = residus(y, b, p, q, m)
    for _ in range(500):
        Z = np.zeros((n, 1 + p + q))                                 # dérivées des résidus, filtrées par la partie MA
        for t in range(m, n):
            Z[t] = np.concatenate([[1], [y[t - i] for i in range(1, p + 1)], [e[t - j] for j in range(1, q + 1)]])
            for j in range(1, q + 1): Z[t] -= b[p + j] * Z[t - j]
        s = np.linalg.solve(Z.T @ Z, Z.T @ e); pas = 1.0; f = residus(y, b + s, p, q, m)
        while f @ f > (e @ e) * (1 + 1e-12) and pas > 1e-6: pas /= 2; f = residus(y, b + pas * s, p, q, m)
        b = b + pas * s; e = f
        if np.max(np.abs(s)) < 1e-12: break
    N = n - m; k = 1 + p + q; ssr = e @ e
    return dict(b=b, e=e[m:], s2=ssr / (N - k), se=np.sqrt(ssr / (N - k) * np.diag(np.linalg.inv(Z.T @ Z))), aic=N * math.log(ssr / N) + 2 * k, bic=N * math.log(ssr / N) + math.log(N) * k)

def residus(y, b, p, q, m):                                          # chocs reconstruits date par date, nuls avant m
    e = np.zeros(len(y))
    for t in range(m, len(y)):
        e[t] = y[t] - b[0] - sum(b[i] * y[t - i] for i in range(1, p + 1)) - sum(b[p + j] * e[t - j] for j in range(1, q + 1))
    return e

def psi(ar, ma, h):                                                  # poids des chocs passés (3.5)
    w = [1.0]
    for j in range(1, h): w.append((ma[j - 1] if j <= len(ma) else 0) + sum(ar[i - 1] * w[j - i] for i in range(1, min(j, len(ar)) + 1)))
    return np.array(w)

def acf(v, m):
    c = v - v.mean(); return np.array([c[l:] @ c[:-l] for l in range(1, m + 1)]) / (c @ c)

R = {}
x = np.array([4.0, 2, 2, 0]); f = x[:-1] @ x[1:] / (x[:-1] @ x[:-1]); u = x[1:] - f * x[:-1]; w = psi([0.5], [0.4], 4)                   # calcul à la main
R["main"] = dict(phi=f, s2=u @ u / 2, var3=1 + 0.5**2 + 0.5**4, limite=1 / (1 - 0.5**2), psi1=w[1], psi2=w[2], psi3=w[3])
y = np.log(np.genfromtxt("../donnees/poisson.csv", delimiter=",", names=True)["prix"])
d = np.genfromtxt("../donnees/algerie_mensuel.csv", delimiter=",", names=True); mois = d["mois"][1:].astype(int); a = 100 * np.diff(np.log(d["ipc"]))
a = a - np.array([a[mois == k].mean() for k in range(1, 13)])[mois - 1]                                                                    # sans la moyenne de chaque mois
for nom, v in {"poisson": y, "alger": a}.items():
    R[nom] = {}
    for p, q in ((0, 0), (1, 0), (2, 0), (0, 1), (0, 2), (1, 1)):
        g = arma(v, p, q, 2); R[nom][f"aic{p}{q}"] = g["aic"]; R[nom][f"bic{p}{q}"] = g["bic"]
def prevoir(b, p, z, h):                                             # prévision d'un AR(p) à 1, ..., h dates (3.7)
    z = list(z)
    for _ in range(h): z.append(b[0] + sum(b[i] * z[-i] for i in range(1, p + 1)))
    return np.array(z[-h:])

def ljung(e, m, k):                                                  # test global des résidus, m - k degrés, m - k pair
    n = len(e); q = n * (n + 2) * np.sum(acf(e, m)**2 / (n - np.arange(1, m + 1))); return q, math.exp(-q / 2) * sum((q / 2)**i / math.factorial(i) for i in range((m - k) // 2))

M = {"ar1": arma(y, 1, 0, 2), "ar2": arma(y, 2, 0, 2), "mixte": arma(y, 1, 1, 2)}
for nom, g in M.items():
    R[nom] = dict(b1=g["b"][1], se1=g["se"][1], sigma=math.sqrt(g["s2"]), r1=acf(g["e"], 1)[0]) | ({} if nom == "ar1" else dict(b2=g["b"][2], se2=g["se"][2], q10=ljung(g["e"], 10, 2)[0], p10=ljung(g["e"], 10, 2)[1]))
b = M["ar2"]["b"]; mu = b[0] / (1 - b[1] - b[2]); w = psi(b[1:], [], 10); s = np.sqrt(M["ar2"]["s2"] * np.cumsum(w**2)); g = prevoir(b, 2, [mu, math.log(1.5)], 10)
R["prevision"] = dict(habituel=math.exp(mu), psi1=w[1], psi2=w[2], psi5=w[5], limite=s[9]) | {f"{c}{k}": val for k in (1, 2, 5, 10) for c, val in zip(("prix", "bas", "haut"), np.exp(g[k - 1] + np.array([0, -1.96, 1.96]) * s[k - 1]))}
E1, E5 = [], []                                                      # hors échantillon : on réestime chaque jour, à partir du 61e
for t in range(60, len(y)):
    z = y[:t]; P = [prevoir(arma(z, p, 0, 2)["b"], p, z, 5) for p in (1, 2)] + [np.full(5, z[-1]), np.full(5, z.mean())]
    E1.append([y[t] - c[0] for c in P])
    if t + 4 < len(y): E5.append([y[t + 4] - c[4] for c in P])
for k, E in ((1, E1), (5, E5)):
    R[f"dehors{k}"] = dict(zip(("ar1", "ar2", "hier", "moyenne"), np.sqrt(np.mean(np.square(E), axis=0)))) | dict(n=len(E))
g0 = 20261230
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normale():
    return math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01())
for nom, f in (("simbruit", 0.0), ("simar1", 0.7)):                        # 2 000 séries de 97 dates : quel ordre p de 0 à 4 choisit-on ?
    A = np.zeros(5); B = np.zeros(5)
    for _ in range(2000):
        v = np.zeros(97); v[0] = normale() / math.sqrt(1 - f * f)
        for t in range(1, 97): v[t] = f * v[t - 1] + normale()
        r = acf(v, 4); c = np.array([]); s2 = [1.0]
        for k in range(4):
            b = (r[k] - c @ r[:k][::-1]) / (1 - c @ r[:k]); c = np.append(c - b * c[::-1], b); s2.append(s2[-1] * (1 - b * b))
        L = 97 * np.log(s2); K = np.arange(5); A[np.argmin(L + 2 * K)] += 1; B[np.argmin(L + math.log(97) * K)] += 1
    vrai = 0 if f == 0 else 1
    R[nom] = dict(aic_juste=A[vrai] / 2000, bic_juste=B[vrai] / 2000, aic_trop=A[vrai + 1:].sum() / 2000, bic_trop=B[vrai + 1:].sum() / 2000)
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<20} {val:.10g}")
