# Moyennes conditionnelles et droite, équations (1.13) à (1.16), NumPy
import numpy as np

w = np.genfromtxt("../donnees/wilayas_2008.csv", delimiter=",", names=True,
                  dtype=None, encoding="utf-8")
y, x, zone, pop = w["analphabetisme"], w["urbanisation"], w["zone"], w["population"]
zones = ["Nord", "Hauts-Plateaux", "Sud"]

D = np.column_stack([(zone == z).astype(float) for z in zones])   # indicatrices, 48 x 3
m = np.linalg.solve(D.T @ D, D.T @ y)                             # (D'D)^{-1} D'y
u = y - D @ m                                                     # écart à la moyenne de sa zone

SCT = np.sum((y - y.mean())**2)                                   # dispersion totale
SCI = np.sum(u**2)                                                # dispersion dans les zones


def pente(a, b):
    return np.sum((a - a.mean()) * (b - b.mean())) / np.sum((a - a.mean())**2)


res = {"moyenne": y.mean(), "moyenne_pop": np.sum(pop * y) / np.sum(pop),
       "m_nord": m[0], "m_plateaux": m[1], "m_sud": m[2],
       "SCT": SCT, "SCI": SCI, "part_zones": 1 - SCI / SCT,
       "orthogonalite": np.abs(D.T @ u).max() / np.abs(y).sum(),
       "pente": pente(x, y), "constante": y.mean() - pente(x, y) * x.mean(),
       "pente_nord": pente(x[zone == "Nord"], y[zone == "Nord"]),
       "pente_plateaux": pente(x[zone == "Hauts-Plateaux"], y[zone == "Hauts-Plateaux"]),
       "pente_sud": pente(x[zone == "Sud"], y[zone == "Sud"])}
for nom, v in res.items():
    print(f"{nom:<15} {v:.10g}")
