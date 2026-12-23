# Régression multiple, équations (4.4) à (4.9), NumPy
import numpy as np

p = np.genfromtxt("../donnees/production_2019.csv", delimiter=",", names=True,
                  dtype=None, encoding="utf-8")
y = np.log(p["pib"] / p["emploi"])                # production par travailleur
x1 = np.log(p["capital"] / p["emploi"])           # capital par travailleur
x2 = np.log(p["capital_humain"])                  # indice de capital humain
n, un = len(y), np.ones(len(y))

def mco(X, y):                                    # coefficients, résidus
    b = np.linalg.solve(X.T @ X, X.T @ y)
    return b, y - X @ b

X = np.column_stack([un, x1, x2]); k = X.shape[1]
b, e = mco(X, y)                                  # les deux variables
seul, _ = mco(np.column_stack([un, x2]), y)       # capital humain seul
aux, _ = mco(np.column_stack([un, x2]), x1)       # capital sur capital humain

_, r = mco(np.column_stack([un, x1]), x2)         # ce que x1 n'explique pas de x2
_, ry = mco(np.column_stack([un, x1]), y)         # ce que x1 n'explique pas de y

s2 = e @ e / (n - k)
A = np.linalg.inv(X.T @ X)
HC1 = n / (n - k) * A @ (X.T * e**2) @ X @ A
SCT = np.sum((y - y.mean())**2)
v = p["iso"] != "VEN"

res = {"constante": b[0], "capital": b[1], "humain": b[2],
       "humain_fwl": (r @ ry) / (r @ r),          # (4.4)
       "et_humain": np.sqrt(s2 / (r @ r)),        # (4.6)
       "hc1_humain": np.sqrt(HC1[2, 2]),
       "humain_seul": seul[1],
       "delta": aux[1],
       "decomposition": b[2] + b[1] * aux[1],     # (4.7)
       "vif": np.sum((x2 - x2.mean())**2) / (r @ r),
       "R2": 1 - e @ e / SCT,
       "R2_ajuste": 1 - s2 / (SCT / (n - 1)),     # (4.9)
       "humain_sans_ven": mco(X[v], y[v])[0][2],
       "residu_algerie": e[p["iso"] == "DZA"][0]}
for nom, val in res.items():
    print(f"{nom:<16} {val:.10g}")
