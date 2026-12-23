# Forme fonctionnelle et prévision, équations (8.3) à (8.10), NumPy
import numpy as np

p = np.genfromtxt("../donnees/pays_2019.csv", delimiter=",", names=True,
                  dtype=None, encoding="utf-8")
x, y = p["pib_hab"], p["conso_hab"]
n, un = len(y), np.ones(len(y))

def mco(X, y):                                    # décomposition QR
    Q, R = np.linalg.qr(X)
    b = np.linalg.solve(R, Q.T @ y)
    e = y - X @ b
    Ri = np.linalg.inv(R)
    return {"b": b, "e": e, "h": np.sum(Q**2, axis=1), "SCR": e @ e, "A": Ri @ Ri.T,
            "nu": X.shape[0] - X.shape[1], "a": y - e}

def reset(X, y):                                  # (8.4)
    m = mco(X, y)
    a = m["a"] / m["a"].std(ddof=1)
    g = mco(np.column_stack([X, a**2, a**3]), y)
    return ((m["SCR"] - g["SCR"]) / 2) / (g["SCR"] / g["nu"])

def queue(f, q, nu, N=4000):                      # P(F > f), chapitre 6
    def aire(a):
        t = np.linspace(a, np.pi / 2, N + 1)
        g = np.sin(t)**(q - 1) * np.abs(np.cos(t))**(nu - 1)
        return (t[1] - t[0]) / 3 * (g[0] + g[-1] + 4 * g[1:-1:2].sum() + 2 * g[2:-1:2].sum())
    return aire(np.arctan(np.sqrt(q * f / nu))) / aire(0.0)

def critique(alpha, nu):
    a, b = 0.0, 1000.0
    for _ in range(80):
        c = (a + b) / 2
        a, b = (c, b) if queue(c * c, 1, nu) > alpha else (a, c)
    return (a + b) / 2

def bande(m, x0):                                 # (8.6)
    x0 = np.array(x0)
    d = critique(0.05, m["nu"]) * np.sqrt(m["SCR"] / m["nu"] * (1 + x0 @ m["A"] @ x0))
    return x0 @ m["b"] - d, x0 @ m["b"] + d

Xl, Xq = np.column_stack([un, x]), np.column_stack([un, x, x**2])
Xg = np.column_stack([un, np.log(x)])
lin, qua, lg = mco(Xl, y), mco(Xq, y), mco(Xg, np.log(y))
r = x <= 60                                       # sans les 12 pays les plus riches

# Prévision de chaque pays par les 174 autres : (8.7) et (8.8)
P = np.column_stack([y - lin["e"] / (1 - lin["h"]), y - qua["e"] / (1 - qua["h"]),
                     np.exp(np.log(y) - lg["e"] / (1 - lg["h"]))])
ecart = y[:, None] - P
eqm = np.sqrt(np.mean(ecart**2, axis=0))          # en milliers de dollars
rel = 100 * np.median(np.abs(ecart) / y[:, None], axis=0)   # en % de la vraie valeur

dz = x[p["iso"] == "DZA"][0]
a, b = bande(lin, [1, dz]), np.exp(bande(lg, [1, np.log(dz)]))
c, d = bande(lin, [1, 1]), np.exp(bande(lg, [1, 0]))
res = {"pente": lin["b"][1], "pente_163": mco(Xl[r], y[r])["b"][1],
       "elasticite": lg["b"][1], "elasticite_163": mco(Xg[r], np.log(y[r]))["b"][1],
       "sommet": -qua["b"][1] / (2 * qua["b"][2]),          # (8.3)
       "reset_lin": reset(Xl, y), "reset_log": reset(Xg, np.log(y)),
       "eqm_lin": eqm[0], "eqm_qua": eqm[1], "eqm_log": eqm[2],
       "rel_lin": rel[0], "rel_qua": rel[1], "rel_log": rel[2],
       "correction": np.mean(np.exp(lg["e"])),    # (8.10)
       "dz_lin1": a[0], "dz_lin2": a[1], "dz_log1": b[0], "dz_log2": b[1],
       "pauvre_lin1": c[0], "pauvre_lin2": c[1], "pauvre_log1": d[0], "pauvre_log2": d[1]}
for nom, val in res.items():
    print(f"{nom:<16} {val:.10g}")
