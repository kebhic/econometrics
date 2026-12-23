# Hétéroscédasticité, équations (2.4) à (2.8), NumPy
import numpy as np

d = np.genfromtxt("../donnees/engel.csv", delimiter=",", names=True)

def analyse(x, y):
    X, n, k = np.column_stack([np.ones(len(x)), x]), len(y), 2
    A = np.linalg.inv(X.T @ X)
    b = A @ X.T @ y
    e, h = y - X @ b, np.sum((X @ A) * X, axis=1)
    sandwich = lambda w: A @ (X.T * w) @ X @ A                 # (2.4)
    V = {"cl": e @ e / (n - k) * A, "hc0": sandwich(e**2),
         "hc1": n / (n - k) * sandwich(e**2),
         "hc2": sandwich(e**2 / (1 - h)), "hc3": sandwich(e**2 / (1 - h)**2)}   # (2.6)
    def r2(*Z):                                                # R2 de e^2 sur Z
        v = e**2 - np.mean(e**2)
        Q = np.linalg.qr(np.column_stack([np.ones(n)] + [(z - z.mean()) / z.std() for z in Z]))[0]
        r = v - Q @ (Q.T @ v)
        return 1 - r @ r / (v @ v)
    return {"b": b[1], "et": {c: np.sqrt(v[1, 1]) for c, v in V.items()},
            "bp": n * r2(x), "blanc": n * r2(x, x**2), "e": e}   # (2.7) et (2.8)

m = analyse(d["revenu"], d["alimentation"])
g = analyse(np.log(d["revenu"]), np.log(d["alimentation"]))

i = np.argsort(d["revenu"], kind="stable")
q = len(i) // 4                                                # quart pauvre, quart riche
s = lambda e, j: np.std(e[j], ddof=1)
res = {"pente": m["b"], **{f"et_{c}": v for c, v in m["et"].items()},
       "breusch_pagan": m["bp"], "white": m["blanc"], "p_white": np.exp(-m["blanc"] / 2),
       "disp_pauvres": s(m["e"], i[:q]), "disp_riches": s(m["e"], i[-q:]),
       "elasticite": g["b"], "log_cl": g["et"]["cl"], "log_hc3": g["et"]["hc3"],
       "log_bp": g["bp"], "log_white": g["blanc"],
       "log_pauvres": s(g["e"], i[:q]), "log_riches": s(g["e"], i[-q:])}
for nom, val in res.items():
    print(f"{nom:<16} {val:.10g}")
