# Multicolinéarité, équations (1.2) à (1.6), NumPy
import numpy as np

d = np.genfromtxt("../donnees/longley.csv", delimiter=",", names=True)
y = d["emploi"]
X = np.column_stack([d[c] for c in ("pnb", "deflateur", "chomeurs", "armee", "population", "annee")])

def mco(X, y):                                    # variables centrées, décomposition QR
    Xc, yc = X - X.mean(axis=0), y - y.mean()
    Q, R = np.linalg.qr(Xc)
    b = np.linalg.solve(R, Q.T @ yc)
    e, nu, Ri = yc - Xc @ b, len(y) - X.shape[1] - 1, np.linalg.inv(R)
    return b, e @ e, nu, e @ e / nu * Ri @ Ri.T

def vif(X):                                       # (1.4)
    return np.diag(np.linalg.inv(np.corrcoef(X, rowvar=False)))

def queue(f, q, nu, N=4000):                      # P(F > f), volume D-REG, chapitre 6
    def aire(a):
        t = np.linspace(a, np.pi / 2, N + 1)
        g = np.sin(t)**(q - 1) * np.abs(np.cos(t))**(nu - 1)
        return (t[1] - t[0]) / 3 * (g[0] + g[-1] + 4 * g[1:-1:2].sum() + 2 * g[2:-1:2].sum())
    return aire(np.arctan(np.sqrt(q * f / nu))) / aire(0.0)

b, SCR, nu, W = mco(X, y)
v = vif(X)
l = np.linalg.eigvalsh(np.corrcoef(X, rowvar=False))   # valeurs propres
trois = [0, 2, 3]                                 # PNB, chômeurs, armée
b3, SCR3, _, W3 = mco(X[:, trois], y)
F3 = ((SCR3 - SCR) / 3) / (SCR / nu)              # faut-il garder les trois autres ?
b62 = mco(X[:-1], y[:-1])[0]                      # sans l'année 1962

# Production de 144 pays : l'effet total est plus précis que chaque effet
p = np.genfromtxt("../donnees/production_2019.csv", delimiter=",", names=True,
                  dtype=None, encoding="utf-8")
P = np.column_stack([np.log(p[c]) for c in ("capital", "emploi", "capital_humain")])
g, _, _, G = mco(P, np.log(p["pib"]))
a, w = np.array([1, 1, 0]), np.array([1, -1, 0])

res = {"vif_pnb": v[0], "vif_annee": v[5], "vif_armee": v[3],
       "kappa": np.sqrt(l.max() / l.min()),       # (1.6)
       "pnb_6": b[0], "et_6": np.sqrt(W[0, 0]), "pnb_3": b3[0], "et_3": np.sqrt(W3[0, 0]),
       "vif_3": vif(X[:, trois])[0],
       "F_trois": F3, "p_trois": queue(F3, 3, nu),
       "popul": b[4], "popul_62": b62[4],
       "vif_capital": vif(P)[0], "capital": g[0], "et_capital": np.sqrt(G[0, 0]),
       "et_emploi": np.sqrt(G[1, 1]), "somme": a @ g,
       "et_somme": np.sqrt(a @ G @ a),            # (1.5)
       "et_ecart": np.sqrt(w @ G @ w)}
for nom, val in res.items():
    print(f"{nom:<16} {val:.10g}")
