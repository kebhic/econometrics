# Observations influentes et estimation robuste, équations (7.1) à (7.9), NumPy
import numpy as np

def diagnostic(x, y):
    X = np.column_stack([np.ones(len(x)), x]); n, k = X.shape; A = np.linalg.inv(X.T @ X)
    b = A @ X.T @ y; e = y - X @ b; h = ((X @ A) * X).sum(1); s2 = e @ e / (n - k)          # (7.1)
    dep = (X @ A)[:, 1] * e / (1 - h)                                                       # (7.2)
    si2 = (e @ e - e**2 / (1 - h)) / (n - k - 1)
    return {"b": b, "et": np.sqrt(s2 * A[1, 1]), "hc3": np.sqrt(dep @ dep), "h": h, "sans": b[1] - dep,
            "t": e / np.sqrt(si2 * (1 - h)), "cook": e**2 * h / (k * s2 * (1 - h)**2)}      # (7.3), (7.4)

def echelle(e):                                                                             # (7.8)
    return np.median(abs(e - np.median(e))) / 0.6744897501960817

def theil(x, y):                                                                            # (7.9)
    i, j = np.triu_indices(len(x), 1); dx, dy = x[j] - x[i], y[j] - y[i]
    b = np.median(dy[dx != 0] / dx[dx != 0]); return np.array([np.median(y - b * x), b])

def mestim(x, y, b, poids, s=None):                                                         # (7.5), pondérations répétées
    X = np.column_stack([np.ones(len(x)), x])
    for _ in range(2000):
        e = y - X @ b; w = poids(e / (s or echelle(e)))
        a = np.linalg.solve(X.T @ (X * w[:, None]), X.T @ (w * y)); fini = abs(a - b).max() < 1e-13; b = a
        if fini: break
    return b, w

huber = lambda u: np.minimum(1, 1.345 / np.maximum(abs(u), 1e-300))                         # (7.6)
tukey = lambda u: np.where(abs(u) < 4.685, (1 - (u / 4.685)**2)**2, 0)                      # (7.7)

def robustes(x, y):
    t0 = theil(x, y); s = echelle(y - t0[0] - t0[1] * x); b, w = mestim(x, y, t0, tukey, s)
    return {"theil": t0[1], "huber": mestim(x, y, diagnostic(x, y)["b"], huber)[0][1], "tukey": b[1], "w": w}

lire = lambda f: np.genfromtxt(f, delimiter=",", names=True, dtype=None, encoding="utf-8")
d = lire("../donnees/pays_2019.csv"); x, y, iso = d["pib_hab"], d["conso_hab"], d["iso"]
m, r = diagnostic(x, y), robustes(x, y); q, i = (int(np.argmax(iso == c)) for c in ("QAT", "IRL"))
reste = ~np.isin(iso, ["QAT", "IRL", "MAC"])
l, rl = diagnostic(np.log(x), np.log(y)), robustes(np.log(x), np.log(y))
w = lire("../donnees/wilayas_2008.csv"); u, a = w["urbanisation"], w["analphabetisme"]
mw, rw = diagnostic(u, a), robustes(u, a)
res = {"pente": m["b"][1], "pente_et": m["et"], "pente_hc3": m["hc3"], "qatar_levier": m["h"][q], "qatar_t": m["t"][q],
       "qatar_cook": m["cook"][q], "sans_qatar": m["sans"][q], "irlande_cook": m["cook"][i], "sans_irlande": m["sans"][i],
       "sans_trois": diagnostic(x[reste], y[reste])["b"][1], "theil": r["theil"], "huber": r["huber"], "tukey": r["tukey"],
       "poids_faibles": (r["w"] < 0.05).sum(), "log_mco": l["b"][1], "log_sans_trois": diagnostic(np.log(x[reste]), np.log(y[reste]))["b"][1],
       "log_tukey": rl["tukey"], "wil_mco": mw["b"][1], "wil_cook": mw["cook"].max(), "wil_huber": rw["huber"], "wil_tukey": rw["tukey"]}
for nom, val in res.items():
    print(f"{nom:<16} {val:.10g}")
