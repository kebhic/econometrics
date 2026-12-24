# Instruments faibles, équations (4.2) à (4.10), NumPy
import numpy as np

d = np.genfromtxt("../donnees/etudes.csv", delimiter=",", names=True); y, x, ex = np.log(d["salaire"]), d["etudes"], d["experience"] / 10
W = np.column_stack([ex, ex**2, d["noir"], d["sud"], d["ville"], d["ville66"], *[d["region66"] == r for r in range(2, 10)]])
m = np.genfromtxt("../donnees/poisson.csv", delimiter=",", names=True); c95 = 1.959963984540054**2; rien = lambda v: np.empty((len(v), 0))

def reste(v, W):
    W = np.column_stack([np.ones(len(v)), W]); return v - W @ np.linalg.solve(W.T @ W, W.T @ v)

def un(y, x, z, W=None):                                       # un instrument : F robuste (4.2), intervalles (4.8) et (4.10)
    W = rien(y) if W is None else W; n, k = len(y), 2 + W.shape[1]; z, x, y = reste(z, W), reste(x, W), reste(y, W); zz = z @ z
    pi, r, g = z @ x / zz, z @ y / zz, n / (n - k) / zz**2; e, f = x - pi * z, y - r * z
    Vp, Vr, C = g * (z**2 * e**2).sum(), g * (z**2 * f**2).sum(), g * (z**2 * e * f).sum(); b = r / pi
    et = np.sqrt(Vr - 2 * b * C + b**2 * Vp) / abs(pi)
    a2, a1, a0 = pi**2 - c95 * Vp, r * pi - c95 * C, r**2 - c95 * Vr; D = a1**2 - a2 * a0                      # (4.9)
    return {"b": b, "et": et, "F": pi**2 / Vp, "a": a2, "bas": (a1 - np.sqrt(D)) / a2, "haut": (a1 + np.sqrt(D)) / a2}

q, p = np.log(m["quantite"]), np.log(m["prix"])
tableaux = {"long": un(y, x, d["universite"], W), "court": un(y, x, d["cycle_court"], W), "vagues": un(q, p, m["vagues"]), "vent": un(q, p, m["vent"])}
h = 20261224
def u():
    global h
    h = (h * 1664525 + 1013904223) % 4294967296; return (h + 0.5) / 4294967296
# Des instruments inventés : 200 colonnes de hasard ajoutées à la proximité d'une université
n = len(y); H = np.array([[u() - 0.5 for _ in range(n)] for _ in range(200)]).T
Zr = reste(np.column_stack([d["universite"], H]), W); xr, yr = reste(x, W), reste(y, W)
def beaucoup(l):
    Z = Zr[:, :1 + l]; xh = Z @ np.linalg.solve(Z.T @ Z, Z.T @ xr); k = Z.shape[1]
    return xh @ yr / (xh @ xr), (xh @ xh / k) / (((xr - xh)**2).sum() / (n - 15 - k))
hasard = {l: beaucoup(l) for l in (0, 10, 50, 200)}
# Couverture des intervalles à 95 %, 20 000 tirages de la loi limite (4.5), corrélation 0,9
def z():
    a = u(); return np.sqrt(-2 * np.log(a)) * np.cos(2 * np.pi * u())
T = np.array([[z(), z()] for _ in range(20000)])
def couv(mu, rho=0.9):
    v = T[:, 0]; w = rho * v + np.sqrt(1 - rho**2) * T[:, 1]; dl = w / (mu + v)
    return np.median(dl), (abs(dl * (mu + v)) <= np.sqrt(c95 * (1 - 2 * rho * dl + dl**2))).mean(), (w**2 <= c95).mean()
res = {f"{t}_{c}": v for t, l in tableaux.items() for c, v in l.items()}; res["mco"] = xr @ yr / (xr @ xr)
for l, (b, F) in hasard.items():
    res[f"hasard{l}"], res[f"hasard{l}_F"] = b, F
for mu in (1, 2, 3, 5, 10):
    res[f"mu{mu}"], res[f"mu{mu}_couv"], ar = couv(mu)
res["ar_couv"] = ar
for nom, val in res.items():
    print(f"{nom:<13} {val:.10g}")
