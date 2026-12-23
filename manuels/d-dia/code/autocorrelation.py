# Autocorrélation, équations (3.4) à (3.8), NumPy
import numpy as np

d = np.genfromtxt("../donnees/algerie_mensuel.csv", delimiter=",", names=True)
annuel = lambda v: 100 * (np.log(v[12:]) - np.log(v[:-12]))    # variation sur douze mois, en %
infl, monnaie = annuel(d["ipc"]), annuel(d["m2"])
n = len(infl)

def hac(X, e, L):                                              # (3.6), Newey et West
    A, z = np.linalg.inv(X.T @ X), X * e[:, None]
    S = z.T @ z
    for l in range(1, L + 1):
        G = z[l:].T @ z[:-l]
        S += (1 - l / (L + 1)) * (G + G.T)
    return A @ S @ A

retard = lambda e, l: np.concatenate([np.zeros(l), e[:-l]])

X = np.column_stack([np.ones(n), monnaie])
b = np.linalg.solve(X.T @ X, X.T @ infl)
e = infl - X @ b
SCR = e @ e
et_cl = np.sqrt(SCR / (n - 2) * np.linalg.inv(X.T @ X)[1, 1])
et = [np.sqrt(hac(X, e, L)[1, 1]) for L in (0, 4, 12, 24)]
rho = [e @ retard(e, l) / SCR for l in (1, 6, 12)]             # (3.7)
Z = np.column_stack([X, retard(e, 1), retard(e, 2)])
r = e - Z @ np.linalg.solve(Z.T @ Z, Z.T @ e)

un, m = np.ones((n, 1)), infl.mean()                           # inflation moyenne
res = {"obs": n, "pente": b[1], "et_classique": et_cl, "et_hc0": et[0], "et_nw4": et[1],
       "et_nw12": et[2], "et_nw24": et[3], "t_classique": b[1] / et_cl, "t_nw12": b[1] / et[2],
       "rho1": rho[0], "rho6": rho[1], "rho12": rho[2],
       "durbin_watson": np.sum(np.diff(e)**2) / SCR,
       "breusch_godfrey": n * (1 - r @ r / SCR),               # (3.8)
       "moyenne": m, "et_moy_cl": np.std(infl, ddof=1) / np.sqrt(n),
       "et_moy_nw12": np.sqrt(hac(un, infl - m, 12)[0, 0])}
for nom, val in res.items():
    print(f"{nom:<16} {val:.10g}")
