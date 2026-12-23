# Moindres carrés généralisés, équations (4.5) à (4.10), NumPy
import numpy as np

def mcp(X, y, v):                                              # (4.5) : variances proportionnelles à v
    w = 1 / v
    A = np.linalg.inv((X.T * w) @ X)
    b = A @ X.T @ (w * y)
    e, h = y - X @ b, w * np.sum((X @ A) * X, axis=1)
    z = X * (w * e / (1 - h))[:, None]
    return {"b": b[1], "tous": b, "e": e, "et": np.sqrt(np.sum(w * e**2) / (len(y) - X.shape[1]) * A[1, 1]),
            "hc3": np.sqrt((A @ z.T @ z @ A)[1, 1])}           # (4.9)

cste = lambda x: np.column_stack([np.ones(len(x)), x])
# Ménages d'Engel : dispersion liée au revenu
d = np.genfromtxt("../donnees/engel.csv", delimiter=",", names=True)
x, y = d["revenu"], d["alimentation"]
X, un, k = cste(x), np.ones(len(y)), x < x.max()               # k : sans le revenu le plus élevé
m0, m1 = mcp(X, y, un), mcp(X, y, x**2)
g = np.linalg.lstsq(cste(np.log(x)), np.log(m0["e"]**2), rcond=None)[0][1]   # (4.7)
m2 = mcp(X, y, x**g)
haus = (m0["b"] - m1["b"]) / np.sqrt(m0["hc3"]**2 - m1["hc3"]**2)            # (4.10)

# 48 wilayas : faut-il pondérer par la population ?
w = np.genfromtxt("../donnees/wilayas_2008.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
U = cste(w["urbanisation"])
w0, w1 = mcp(U, w["analphabetisme"], np.ones(48)), mcp(U, w["analphabetisme"], 1 / w["population"])

# Algérie, prix et monnaie : erreur autorégressive
a = np.genfromtxt("../donnees/algerie_mensuel.csv", delimiter=",", names=True)
an = lambda v: 100 * (np.log(v[12:]) - np.log(v[:-12]))
p, M, f = an(a["ipc"]), cste(an(a["m2"])), 0.0
quasi = lambda z, f: np.concatenate([np.sqrt(1 - f**2) * z[:1], z[1:] - f * z[:-1]])   # (4.6)
for _ in range(100):
    s = mcp(quasi(M, f), quasi(p, f), np.ones(len(p)))
    u = p - M @ s["tous"]
    f = u[1:] @ u[:-1] / (u[:-1] @ u[:-1])                     # (4.8)

res = {"mco": m0["b"], "mco_hc3": m0["hc3"], "mcp": m1["b"], "mcp_et": m1["et"], "mcp_hc3": m1["hc3"],
       "puissance": g, "mcgf": m2["b"], "mcgf_hc3": m2["hc3"], "hausman": haus,
       "mco_sans": mcp(X[k], y[k], un[k])["b"], "mcp_sans": mcp(X[k], y[k], x[k]**2)["b"],
       "wil_mco": w0["b"], "wil_mco_hc3": w0["hc3"], "wil_mcp": w1["b"], "wil_mcp_hc3": w1["hc3"],
       "phi": f, "dz_pente": s["b"], "dz_et": s["et"], "dz_t": s["b"] / s["et"],
       "rho_residus": s["e"][1:] @ s["e"][:-1] / (s["e"] @ s["e"])}
for nom, val in res.items():
    print(f"{nom:<16} {val:.10g}")
