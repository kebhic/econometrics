# Doubles moindres carrés, équations (3.2) à (3.9), NumPy
import numpy as np

d = np.genfromtxt("../donnees/etudes.csv", delimiter=",", names=True); y, x, ex = np.log(d["salaire"]), d["etudes"], d["experience"] / 10
G = np.column_stack([d["noir"], d["sud"], d["ville"], d["ville66"], *[d["region66"] == r for r in range(2, 10)]])
W = np.column_stack([ex, ex**2, G]); z4, z2, age = d["universite"], d["cycle_court"], d["age"] / 10
col = np.column_stack

def dmc(y, X, Z):                                              # une constante est ajoutée ; sortie : coefficient et écart-type de la première variable
    n = len(y); X, Z = col([np.ones(n), X]), col([np.ones(n), Z])
    Xh = Z @ np.linalg.solve(Z.T @ Z, Z.T @ X)                 # première étape (3.2)
    A = np.linalg.inv(Xh.T @ Xh); b = A @ Xh.T @ y             # seconde étape (3.3)
    e, f = y - X @ b, y - Xh @ b; S = Xh * e[:, None]          # bons résidus, avec X ; mauvais résidus, avec X chapeau
    V = A @ (S.T @ S) @ A * n / (n - X.shape[1])               # (3.6)
    s = lambda r: np.sqrt(r @ r / (n - X.shape[1]) * A[1, 1])
    return {"b": b[1], "et": np.sqrt(V[1, 1]), "juste": s(e), "faux": s(f), "Xh": Xh, "bb": b}

moindres = lambda y, X: dmc(y, X, X)
mco, un, deux = moindres(y, col([x, W])), dmc(y, col([x, W]), col([z4, W])), dmc(y, col([x, W]), col([z4, z2, W]))
p, r = moindres(x, col([z4, W])), moindres(y, col([z4, W]))                                 # première étape et forme réduite
main = moindres(y, col([deux["Xh"][:, 1], W]))                                              # deux régressions à la suite
v = x - deux["Xh"][:, 1]; fc = moindres(y, col([x, W, v]))                                  # fonction de contrôle (3.9)
x0 = moindres(x, z4)["bb"]; oubli = moindres(y, col([x0[0] + x0[1] * z4, W]))               # contrôles oubliés à la première étape
ages = dmc(y, col([x, W]), col([z4, z2, age, age**2, G]))                                   # l'expérience aussi est endogène
m = np.genfromtxt("../donnees/poisson.csv", delimiter=",", names=True); q, pr = np.log(m["quantite"]), np.log(m["prix"])
mer = [dmc(q, pr, col([m[c] for c in l])) for l in (["vagues"], ["vent"], ["vagues", "vent"], ["vagues", "vent", "vagues_avant", "vent_avant"])]
res = {"n": len(y), "mco": mco["b"], "mco_et": mco["et"], "etape": p["b"], "etape_et": p["et"], "reduite": r["b"], "reduite_et": r["et"], "un": un["b"], "un_et": un["et"],
       "deux": deux["b"], "deux_et": deux["et"], "deux_juste": deux["juste"], "deux_faux": main["faux"], "a_la_main": main["b"], "controle": fc["b"], "controle_v": fc["bb"][-1],
       "oubli": oubli["b"], "ages": ages["b"], "ages_et": ages["et"]}
for nom, t in zip(("vagues", "vent", "mer2", "mer4"), mer):
    res[nom], res[nom + "_et"] = t["b"], t["et"]
for nom, val in res.items():
    print(f"{nom:<11} {val:.10g}")
