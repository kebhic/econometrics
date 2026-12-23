# Variables omises et erreurs de mesure, équations (6.2) à (6.9), NumPy
import numpy as np

d = np.genfromtxt("../donnees/star_suite.csv", delimiter=",", names=True); n = len(d)
s = lambda v: (v - v.mean()) / v.std(ddof=1)                           # note centrée et réduite
y, lec, mat, cant = s(d["score_an1"]), s(d["lecture"]), s(d["maths"]), d["cantine"]
g = np.unique(d["ecole"], return_inverse=True)[1]
cor = lambda a, b: np.corrcoef(a, b)[0, 1]

def estime(X, Z=None):                                                 # (6.9) ; Z = X donne les moindres carrés
    Z = X if Z is None else Z
    X, Z = np.column_stack([np.ones(n), *X]), np.column_stack([np.ones(n), *Z])
    A = np.linalg.inv(Z.T @ X); b = A @ Z.T @ y; e = y - X @ b
    S = np.zeros((g.max() + 1, X.shape[1])); np.add.at(S, g, Z * e[:, None]); G, k = S.shape
    V = A @ (S.T @ S) @ A.T * G / (G - 1) * (n - 1) / (n - k)          # par école, (5.6)
    return b[1:], np.sqrt(np.diag(V))[1:], np.sqrt(np.abs(e @ e / (n - k) * np.diag(A)))[1:], n - k

def residu(v, w):
    W = np.column_stack([np.ones(n), w]); return v - W @ np.linalg.solve(W.T @ W, W.T @ v)

m0 = estime([cant]); m1 = estime([cant, lec])
b2, et2 = estime([cant, lec], [cant, mat])[:2]
p0, p1, p2 = (estime(X)[0][0] for X in ([d["petite"]], [d["petite"], cant], [d["petite"], lec]))
r2y = cor(residu(y, cant), residu(lec, cant))**2; r2d = cor(cant, lec)**2   # R2 partiels de la variable omise
biais = -m0[2][0] * np.sqrt(m0[3] * r2y * r2d / (1 - r2d))             # (6.4), signe donné par (6.3)
f2 = (m1[0][0] / m1[2][0])**2 / m1[3]; rv = (np.sqrt(f2**2 + 4 * f2) - f2) / 2       # (6.5)
l1 = estime([lec]); l2 = estime([lec], [mat])[:2]
res = {"eleves": n, "cant_seul": m0[0][0], "cant_seul_et": m0[1][0], "cant_lec": m1[0][0], "cant_lec_et": m1[1][0],
       "cant_corr": b2[0], "cant_corr_et": et2[0], "niv_lec": m1[0][1], "niv_corr": b2[1],
       "biais": m0[0][0] - m1[0][0], "biais_formule": biais, "r2_note": r2y, "r2_cantine": r2d, "robustesse": rv,
       "fiabilite": cor(lec, mat), "pente": l1[0][0], "pente_corr": l2[0][0], "pente_corr_et": l2[1][0],
       "petite": p0, "petite_cant": p1, "petite_lec": p2}
for nom, val in res.items():
    print(f"{nom:<16} {val:.10g}")
