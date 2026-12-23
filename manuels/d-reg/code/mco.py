# Moindres carrés avec NumPy, équations (2.6) à (2.10)
import numpy as np

d = np.genfromtxt("../donnees/engel.csv", delimiter=",", names=True)
y = d["alimentation"]
X = np.column_stack([np.ones(len(y)), d["revenu"]])
n, k = X.shape

Q, R = np.linalg.qr(X)                    # X = QR
b = np.linalg.solve(R, Q.T @ y)           # coefficients
e = y - X @ b                             # résidus
s2 = e @ e / (n - k)                      # variance estimée
Ri = np.linalg.inv(R)
A = Ri @ Ri.T                             # (X'X)^{-1}
V = s2 * A                                # variance classique
Xe = X * e[:, None]
W = n / (n - k) * A @ (Xe.T @ Xe) @ A     # variance HC1
R2 = 1 - e @ e / np.sum((y - y.mean())**2)

res = {"constante": b[0], "pente": b[1],
       "et_constante": np.sqrt(V[0, 0]), "et_pente": np.sqrt(V[1, 1]),
       "hc1_pente": np.sqrt(W[1, 1]), "R2": R2,
       "orthogonalite": np.abs(X.T @ e).max() / np.abs(X * y[:, None]).sum()}
for nom, v in res.items():
    print(f"{nom:<14} {v:.10g}")
