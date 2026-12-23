# Inférence, équations (6.4) à (6.11), NumPy
import numpy as np

p = np.genfromtxt("../donnees/production_2019.csv", delimiter=",", names=True,
                  dtype=None, encoding="utf-8")
y = np.log(p["pib"])
X = np.column_stack([np.ones(len(y)), np.log(p["capital"]), np.log(p["emploi"]),
                     np.log(p["capital_humain"])])
n, k = X.shape
nu = n - k

def queue(f, q, nu, N=4000):                      # P(F > f), équation (6.9)
    def aire(a):                                  # méthode de Simpson
        t = np.linspace(a, np.pi / 2, N + 1)
        g = np.sin(t)**(q - 1) * np.abs(np.cos(t))**(nu - 1)
        return (t[1] - t[0]) / 3 * (g[0] + g[-1] + 4 * g[1:-1:2].sum() + 2 * g[2:-1:2].sum())
    return aire(np.arctan(np.sqrt(q * f / nu))) / aire(0.0)

def critique(alpha, nu):                          # seuil bilatéral, par dichotomie
    a, b = 0.0, 1000.0
    for _ in range(80):
        c = (a + b) / 2
        a, b = (c, b) if queue(c * c, 1, nu) > alpha else (a, c)
    return (a + b) / 2

def mco(X, y):
    A = np.linalg.inv(X.T @ X)
    b = A @ X.T @ y
    e = y - X @ b
    return A, b, e, e @ e, np.sqrt(e @ e / (X.shape[0] - X.shape[1]) * np.diag(A))

A, b, e, SCR, et = mco(X, y)
s2 = SCR / nu
HC1 = n / nu * A @ (X.T * e**2) @ X @ A

# Student : le capital humain a-t-il un effet ?
t_cl = b[3] / et[3]                               # (6.4)
t_rb = b[3] / np.sqrt(HC1[3, 3])                  # (6.11)
crit = critique(0.05, nu)

# Rendements constants : capital + emploi = 1
a = np.array([0, 1, 1, 0])
som, et_s = a @ b, np.sqrt(s2 * a @ A @ a)

# Fisher : rendements constants ET aucun effet du capital humain
SCR0 = mco(np.column_stack([np.ones(n), X[:, 1] - X[:, 2]]), y - X[:, 2])[3]
F2 = ((SCR0 - SCR) / 2) / s2                      # (6.6)
R = np.array([a, [0, 0, 0, 1]])
d = R @ b - np.array([1, 0])
Fw = d @ np.linalg.solve(s2 * R @ A @ R.T, d) / 2 # (6.7)

v = p["iso"] != "VEN"                             # sans le Venezuela
sv = mco(X[v], y[v])
res = {"humain": b[3], "et": et[3], "t": t_cl, "p_valeur": queue(t_cl**2, 1, nu),
       "critique": crit, "ic_bas": b[3] - crit * et[3], "ic_haut": b[3] + crit * et[3],
       "t_robuste": t_rb, "p_robuste": queue(t_rb**2, 1, nu),
       "somme": som, "et_somme": et_s, "p_somme": queue(((som - 1) / et_s)**2, 1, nu),
       "F_scr": F2, "F_wald": Fw, "p_F": queue(F2, 2, nu),
       "humain_sans_ven": sv[1][3], "et_sans_ven": sv[4][3]}
for nom, val in res.items():
    print(f"{nom:<16} {val:.10g}")
