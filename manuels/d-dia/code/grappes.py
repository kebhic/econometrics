# Inférence par grappes, équations (5.3) à (5.6), NumPy
import numpy as np

d = np.genfromtxt("../donnees/star_maternelle.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
y = d["score"].astype(float); n = len(y)

def somme(z, g):
    s = np.zeros((g.max() + 1,) + z.shape[1:]); np.add.at(s, g, z); return s

def grappes(x, g):
    X = np.column_stack([np.ones(n), x]); A = np.linalg.inv(X.T @ X)
    b = A @ X.T @ y; e = y - X @ b
    S = somme(X * e[:, None], g); G, k = S.shape                       # une somme par grappe
    V = A @ (S.T @ S) @ A * G / (G - 1) * (n - 1) / (n - k)            # (5.6)
    return b[1], e, np.sqrt(e @ e / (n - k) * A[1, 1]), np.sqrt(V[1, 1])

def rho(e, g):                                                         # (5.5), analyse de la variance
    t = np.bincount(g); m = somme(e, g) / t; G = len(t)
    W = (e @ e - t @ m**2) / (n - G); B = t @ (m - e.mean())**2 / (G - 1)
    n0 = (n - t @ t / n) / (G - 1)
    return (B - W) / (B + (n0 - 1) * W)

def moulton(x, r, g):                                                  # (5.4)
    z = x - x.mean(); S = z @ z
    return np.sqrt(1 + r * ((somme(z, g)**2).sum() - S) / S)

g = np.unique(d["ecole"], return_inverse=True)[1]; petite = (d["classe"] == "petite").astype(int)
res = {"eleves": n, "ecoles": g.max() + 1, "rho": rho(y - y.mean(), g)}
for nom, x in {"fille": d["fille"], "petite": petite, "rural": d["rural"]}.items():
    b, e, cl, gr = grappes(x, g)
    res |= {nom: b, nom + "_cl": cl, nom + "_gr": gr, nom + "_rapport": gr / cl, nom + "_moulton": moulton(x, rho(e, g), g)}
res["t_rural_cl"] = res["rural"] / res["rural_cl"]; res["t_rural_gr"] = res["rural"] / res["rural_gr"]
res["petite_classe"] = grappes(petite, np.unique(2 * g + petite, return_inverse=True)[1])[3]
for nom, val in res.items():
    print(f"{nom:<16} {val:.10g}")
