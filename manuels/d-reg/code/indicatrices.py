# Variables indicatrices et interactions, équations (7.2) à (7.8), NumPy
import numpy as np

p = np.genfromtxt("../donnees/continents_2019.csv", delimiter=",", names=True,
                  dtype=None, encoding="utf-8")
y = np.log(p["pib"] / p["emploi"])                # production par travailleur
x = np.log(p["capital"] / p["emploi"])            # capital par travailleur
D = (p["continent"] == "Afrique").astype(float)   # (7.1)
n, un = len(y), np.ones(len(y))

def mco(cols, y):
    X = np.column_stack(cols)
    A = np.linalg.inv(X.T @ X)
    b = A @ X.T @ y
    e = y - X @ b
    nu = len(y) - X.shape[1]
    return b, e @ e / nu * A, e @ e, nu

def queue(f, q, nu, N=4000):                      # P(F > f), chapitre 6
    def aire(a):
        t = np.linspace(a, np.pi / 2, N + 1)
        g = np.sin(t)**(q - 1) * np.abs(np.cos(t))**(nu - 1)
        return (t[1] - t[0]) / 3 * (g[0] + g[-1] + 4 * g[1:-1:2].sum() + 2 * g[2:-1:2].sum())
    return aire(np.arctan(np.sqrt(q * f / nu))) / aire(0.0)

b_b, V_b, _, _ = mco([un, D], y)                  # (7.2)
b_n, V_n, _, nu_n = mco([un, x, D], y)            # (7.3)
b_l, V_l, SCR, nu = mco([un, x, D, D * x], y)     # (7.4)
SCR0 = mco([un, x], y)[2]                         # une seule droite
a = D == 1
b_a = mco([un[a], x[a]], y[a])[0]                 # Afrique seule

g = np.array([0, 0, 1, x[a].mean()])              # écart au capital moyen de l'Afrique
ec, et_e = g @ b_l, np.sqrt(g @ V_l @ g)          # (7.5) et (7.6)
chow = ((SCR0 - SCR) / 2) / (SCR / nu)            # (7.7)

C = [(p["continent"] == c).astype(float) for c in ("Amérique", "Asie", "Europe", "Océanie")]
b_c, _, SCR_c, nu_c = mco([un, *C], y)            # (7.2), référence : Afrique
Fc = ((np.sum((y - y.mean())**2) - SCR_c) / 4) / (SCR_c / nu_c)

et_n = np.sqrt(V_n[2, 2])
res = {"moy_autres": b_b[0], "moy_afrique": y[a].mean(),
       "ecart_brut": b_b[1], "et_brut": np.sqrt(V_b[1, 1]),
       "pourcent": 100 * (np.exp(b_b[1]) - 1),    # (7.8)
       "ecart_net": b_n[2], "et_net": et_n, "p_net": queue((b_n[2] / et_n)**2, 1, nu_n),
       "delta0": b_l[2], "delta1": b_l[3],
       "pente_afrique": b_l[1] + b_l[3], "pente_separee": b_a[1],
       "ecart_moyen": ec, "et_ecart": et_e,
       "F_chow": chow, "p_chow": queue(chow, 2, nu),
       "europe": b_c[3], "F_continents": Fc}
for nom, val in res.items():
    print(f"{nom:<16} {val:.10g}")
