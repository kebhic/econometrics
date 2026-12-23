# Théorème de Gauss-Markov, équations (5.3) à (5.7), NumPy
import numpy as np

m = np.genfromtxt("../donnees/engel.csv", delimiter=",", names=True)
m = m[np.argsort(m["revenu"], kind="stable")]
x, y = m["revenu"], m["alimentation"]
n = len(x)

# Trois pentes linéaires en y : trois listes de poids
w_mco = (x - x.mean()) / np.sum((x - x.mean())**2)
w_extreme = np.zeros(n)
w_extreme[0], w_extreme[-1] = -1, 1
w_extreme /= x[-1] - x[0]
h = n // 2
w_groupes = np.zeros(n)
w_groupes[-h:], w_groupes[:h] = 1, -1
w_groupes /= x[-h:].sum() - x[:h].sum()
W = np.column_stack([w_mco, w_extreme, w_groupes])

pente = W.T @ y                                   # estimations
assert np.all(abs(W.sum(axis=0)) < 1e-9) and np.all(abs(W.T @ x - 1) < 1e-9)   # (5.3)
v = np.sum(W**2, axis=0)                          # variance / sigma^2
d = w_groupes - w_mco

# Si V(u_i | x) est proportionnelle à x_i^2 : moindres carrés pondérés
X, P = np.column_stack([np.ones(n), x]), 1 / x**2
A = np.linalg.inv(X.T @ X)
V_mco = A @ (X.T * x**2) @ X @ A                  # (5.6)
V_mcp = np.linalg.inv((X.T * P) @ X)              # (5.7)
b_mcp = V_mcp @ (X.T * P) @ y

res = {"pente_mco": pente[0], "pente_extreme": pente[1], "pente_groupes": pente[2],
       "rapport_extreme": v[1] / v[0], "rapport_groupes": v[2] / v[0],
       "pythagore": (v[0] + d @ d) / v[2],        # (5.5)
       "constante_mcp": b_mcp[0], "pente_mcp": b_mcp[1],
       "rapport_mco_mcp": V_mco[1, 1] / V_mcp[1, 1]}
for nom, val in res.items():
    print(f"{nom:<16} {val:.10g}")
