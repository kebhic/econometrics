# Régression simple, équations (3.3) à (3.12), NumPy
import numpy as np

p = np.genfromtxt("../donnees/pays_2019.csv", delimiter=",", names=True,
                  dtype=None, encoding="utf-8")
x, y, iso = p["pib_hab"], p["conso_hab"], p["iso"]
n = len(y)

Sxx = np.sum((x - x.mean())**2)
Syy = np.sum((y - y.mean())**2)
Sxy = np.sum((x - x.mean()) * (y - y.mean()))

b1 = Sxy / Sxx                                    # (3.3)
b0 = y.mean() - b1 * x.mean()
e = y - b0 - b1 * x                               # résidus
s2 = np.sum(e**2) / (n - 2)                       # (3.8)

reste = x <= 60                                   # sans les 12 pays les plus riches
xr, yr = x[reste], y[reste]

res = {"constante": b0, "pente": b1,
       "et_constante": np.sqrt(s2 * (1 / n + x.mean()**2 / Sxx)),
       "et_pente": np.sqrt(s2 / Sxx),             # (3.9)
       "hc1_pente": np.sqrt(n / (n - 2) * np.sum((x - x.mean())**2 * e**2) / Sxx**2),
       "s": np.sqrt(s2), "R2": 1 - np.sum(e**2) / Syy,
       "r_carre": Sxy**2 / (Sxx * Syy),           # (3.10)
       "pente_inverse": Sxy / Syy,                # (3.11)
       "elasticite": b1 * x.mean() / y.mean(),    # (3.12)
       "pente_163": np.sum((xr - xr.mean()) * (yr - yr.mean())) / np.sum((xr - xr.mean())**2),
       "ajuste_algerie": (b0 + b1 * x[iso == "DZA"])[0],
       "residu_algerie": e[iso == "DZA"][0]}
for nom, v in res.items():
    print(f"{nom:<15} {v:.10g}")
