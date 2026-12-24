# Tests d'exogénéité et de suridentification, équations (5.3) à (5.9), NumPy
import numpy as np

d = np.genfromtxt("../donnees/etudes.csv", delimiter=",", names=True); m = np.genfromtxt("../donnees/poisson.csv", delimiter=",", names=True); ex = d["experience"] / 10; col = np.column_stack
W = col([ex, ex**2, d["noir"], d["sud"], d["ville"], d["ville66"], *[d["region66"] == r for r in range(2, 10)]])
q, p = np.log(m["quantite"]), np.log(m["prix"]); J = col([m[c] for c in ("lundi", "mardi", "mercredi", "jeudi")]); M = col([m[c] for c in ("vagues", "vent", "vagues_avant", "vent_avant")])

def reste(v, W):
    W = col([np.ones(len(v)), W]); return v - W @ np.linalg.solve(W.T @ W, W.T @ v)

def tests(y, x, Z, W=None):
    n = len(y); W = np.empty((n, 0)) if W is None else W; k = 2 + W.shape[1]; y, x, Z = reste(y, W), reste(x, W), reste(col([Z]), W)
    xh = Z @ np.linalg.solve(Z.T @ Z, Z.T @ x); v = x - xh; b, a = xh @ y / (xh @ xh), x @ y / (x @ x)
    s2 = ((y - a * x)**2).sum() / (n - k); H = (b - a)**2 / (s2 * (1 / (xh @ xh) - 1 / (x @ x)))            # Hausman (5.4)
    X = col([x, v]); A = np.linalg.inv(X.T @ X); g = A @ X.T @ y; e = (y - X @ g)[:, None]                  # régression augmentée (5.5)
    t = g[1] / np.sqrt((A @ (X * e).T @ (X * e) @ A)[1, 1] * n / (n - k - 1))
    s = {"mco": a, "iv": b, "H": H, "t": t, "ecart": g[1] * (v @ v) / (x @ x), "F": xh @ xh / Z.shape[1] / (v @ v / (n - k + 1 - Z.shape[1]))}                              # ecart = mco - iv (5.6)
    if Z.shape[1] > 1:
        u = y - b * x; s["S"] = ((Z @ np.linalg.solve(Z.T @ Z, Z.T @ u))**2).sum() / (u @ u / n)            # Sargan (5.7)
        R = Z[:, 1:]; R = R - np.outer(xh, xh @ R) / (xh @ xh); w = R.T @ u; T = R * u[:, None]
        s["SR"] = w @ np.linalg.solve(T.T @ T, w)                                                           # version robuste (5.9)
    return s

y, x = np.log(d["salaire"]), d["etudes"]
L = {"etude1": tests(y, x, d["universite"], W), "etude2": tests(y, x, col([d["universite"], d["cycle_court"]]), W), "vagues": tests(q, p, M[:, 0]), "mer4": tests(q, p, M),
     "mer4j": tests(q, p, M, J), "mixte": tests(q, p, col([M[:, 0], J])), "jours": tests(q, p, J)}
for nom, s in L.items():
    for c, val in s.items():
        print(f"{nom + '_' + c:<13} {val:.10g}")
