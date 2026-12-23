# Identification par instruments, équations (2.3) à (2.10), NumPy
import numpy as np

d = np.genfromtxt("../donnees/poisson.csv", delimiter=",", names=True); n = len(d)
y, x, mer = np.log(d["quantite"]), np.log(d["prix"]), d["vagues"]
J = np.column_stack([d[j] for j in ("lundi", "mardi", "mercredi", "jeudi")]); forte = (mer > 4.5).astype(float)

def estime(y, x, z=None, W=np.empty((n, 0))):                  # (2.6) et (2.10) ; z = x donne les moindres carrés
    z = x if z is None else z
    X, Z = np.column_stack([np.ones(n), x, W]), np.column_stack([np.ones(n), z, W])
    A = np.linalg.inv(Z.T @ X); b = A @ Z.T @ y; e = y - X @ b; S = Z * e[:, None]
    V = A @ (S.T @ S) @ A.T * n / (n - X.shape[1])
    return b[1], np.sqrt(V[1, 1]), e

mco, vague = estime(y, x), estime(y, x, mer); jours, mj = estime(y, x, mer, J), estime(y, x, W=J)
dx = x[forte == 1].mean() - x[forte == 0].mean(); dy = y[forte == 1].mean() - y[forte == 0].mean(); w = estime(y, x, forte)   # (2.5)
p1, r1 = estime(x, mer), estime(y, mer)                        # effets de la mer sur le prix, puis sur la quantité
f1, f2 = estime(x, forte), estime(y, forte)
cor = lambda a, b: np.corrcoef(a, b)[0, 1]

def r2(v, W):
    W = np.column_stack([np.ones(n), W]); e = v - W @ np.linalg.solve(W.T @ W, W.T @ v); return 1 - e @ e / ((v - v.mean())**2).sum()

res = {"jours": n, "forte": forte.sum(), "mco": mco[0], "mco_et": mco[1], "mco_jours": mj[0], "mco_jours_et": mj[1],
       "prix": dx, "prix_et": f1[1], "quantite": dy, "quantite_et": f2[1], "wald": dy / dx, "wald_iv": w[0], "wald_et": w[1],
       "vague_prix": p1[0], "vague_prix_et": p1[1], "vague_qte": r1[0], "vague_qte_et": r1[1], "rapport": r1[0] / p1[0], "iv": vague[0], "iv_et": vague[1],
       "iv_jours": jours[0], "iv_jours_et": jours[1], "cor_zx": cor(x, mer), "cor_forte": cor(x, forte), "cor_ze": round(cor(mer, vague[2]), 8) + 0.0,
       "r2_mer_jours": r2(mer, J)}
for nom, val in res.items():
    print(f"{nom:<14} {val:.10g}")
