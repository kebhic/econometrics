# Cointégration, méthode d'Engle et Granger, équations (5.1) à (5.10) : deux séries à la main, Brent et WTI, puis monnaie, prix et pétrole en Algérie, et quatre simulations, NumPy
import math
import numpy as np

g0 = 20270505
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n): v = np.array([[u01(), u01()] for _ in range((n + 1) // 2)]); a = np.sqrt(-2 * np.log(v[:, 0])); return np.concatenate([a * np.cos(2 * math.pi * v[:, 1]), a * np.sin(2 * math.pi * v[:, 1])])[:n]
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")
def carres(X, y): I = np.linalg.inv(X.T @ X); b = I @ (X.T @ y); e = y - X @ b; return b, e, I
def fixes(n, k): return np.column_stack([np.ones(n), np.arange(n) - (n - 1) / 2])[:, :k]      # rien, constante, constante et tendance
def adf(y, k, p, m=None):                                            # (5.5) : p variations passées ; m : première date commune, pour comparer les p
    d = np.diff(y); m = p if m is None else m; n = len(d); X = np.column_stack([y[m:-1], fixes(n - m, k)] + [d[m - i:n - i] for i in range(1, p + 1)]); b, e, I = carres(X, d[m:]); N, q = X.shape
    return dict(rho=b[0], t=b[0] / math.sqrt(e @ e / (N - q) * I[0, 0]), bic=N * math.log(e @ e / N) + q * math.log(N))
def choisir(y, k, P): return min(range(P + 1), key=lambda p: adf(y, k, p, P)["bic"])
def corde(y, X, k=1):                                                # (5.3) : première étape, la relation de long terme
    X = X.reshape(len(y), -1); b, z, I = carres(np.column_stack([fixes(len(y), k), X]), y); n = len(y); c = y - y.mean(); return dict(b=b[k:], z=z, r2=1 - z @ z / (c @ c), t=b[k] / math.sqrt(z @ z / (n - len(b)) * I[k, k]))
SURFACE = {(1, 1): (-2.86154, -2.8903, -4.234, -40.04), (1, 2): (-3.41049, -4.3904, -9.036, -45.374), (2, 1): (-3.33613, -6.1101, -6.823, 0), (2, 2): (-3.78057, -9.5106, -12.074, 0), (3, 1): (-3.74066, -8.5632, -10.852, 27.982), (3, 2): (-4.1189, -11.8922, -19.031, 77.332)}
def seuil(N, k, n): return sum(c / (n - 1)**i for i, c in enumerate(SURFACE[N, k]))                                      # (5.6) : seuil à 5 % de MacKinnon, N séries
def ecm(y, x, z, p=1):                                               # (5.7) : que fait chaque série quand la corde est tendue ?
    dy, dx = np.diff(y), np.diff(x); n = len(dy); X = np.column_stack([z[p:-1], np.ones(n - p)] + [d[p - i:n - i] for i in range(1, p + 1) for d in (dy, dx)]); r = {}
    for a, d in (("y", dy), ("x", dx)): b, e, I = carres(X, d[p:]); r[a] = b[0]; r["t_" + a] = b[0] / math.sqrt(e @ e / (len(e) - X.shape[1]) * I[0, 0])
    return r
def dols(y, x, q=2):                                                 # (5.10) : variations passées, présentes et futures de x ; écart-type de Newey et West
    d = np.diff(x); n = len(y); t = np.arange(q + 1, n - q); X = np.column_stack([x[t], np.ones(len(t))] + [d[t - 1 + j] for j in range(-q, q + 1)]); b, e, I = carres(X, y[t]); s = (X @ I[:, 0]) * e; N = len(t); L = int(N**(1 / 3) + 1e-9)
    return b[0], math.sqrt((s @ s + 2 * sum((1 - l / (L + 1)) * (s[l:] @ s[:-l]) for l in range(1, L + 1))) * N / (N - X.shape[1]))
def demi(r, b): return math.log(0.5) / math.log(1 + r["y"] - b * r["x"])                                                  # (5.8) : temps pour perdre la moitié de l'écart

x = np.array([1, 2, 4, 3, 5, 7, 6, 8.0]); y = np.array([3, 4, 7, 5, 10, 14, 13, 16.0]); c = corde(y, x); a = adf(c["z"], 0, 0); sortir("main", dict(beta=c["b"][0], rho=a["rho"], t=a["t"], r2=c["r2"]))      # huit dates, à la main
A = np.array([[0.6, 0.5], [0.4, 0.5]]); l = np.sort(np.linalg.eigvals(A).real); sortir("matrice", dict(petite=l[0], grande=l[1], a1=A[0, 0] - 1, a2=A[1, 0], b2=A[0, 1] / (A[0, 0] - 1)))      # (5.9)

d = np.genfromtxt("../donnees/petroles.csv", delimiter=",", names=True); B, W = np.log(d["brent"]), np.log(d["wti"]); an = d["annee"]      # Brent et WTI, par mois
def etude(nom, y, X, k, P=6):                                        # la méthode en deux étapes, avec p choisi par le BIC, puis 1 et 4, et le résultat le plus net
    c = corde(y, X, k); p = choisir(c["z"], 0, P); N = 1 + X.reshape(len(y), -1).shape[1]; sortir(nom, dict(beta=c["b"][0], r2=c["r2"], t_naif=c["t"], retards=p, t=adf(c["z"], 0, p)["t"], t1=adf(c["z"], 0, 1)["t"], t4=adf(c["z"], 0, 4)["t"], seuil=seuil(N, k, len(y)), plus_net=min(adf(c["z"], 0, i)["t"] for i in range(P + 1)))); return c
def seule(nom, y, k): p, q = choisir(y, k, 6), choisir(np.diff(y), 1, 6); sortir("seule_" + nom, dict(niveau=adf(y, k, p)["t"], seuil=seuil(1, k, len(y)), hausse=adf(np.diff(y), 1, q)["t"]))
seule("brent", B, 1); seule("wti", W, 1)
for a, g in (("tout", an > 0), ("avant_2011", an < 2011), ("depuis_2011", an >= 2011)):
    c = etude("petroles_" + a, B[g], W[g], 1); r = ecm(B[g], W[g], c["z"]); b, s = dols(B[g], W[g]); sortir("petroles_" + a, dict(n=g.sum(), brent=r["y"], t_brent=r["t_y"], wti=r["x"], t_wti=r["t_x"], demi_vie=demi(r, c["b"][0]), dols=b, ecart=s))
etude("petroles_inverse", W, B, 1)
c = corde(B, W); z = 100 * c["z"]; i = int(np.argmin(z)); j = int(np.argmax(z)); sortir("ecart", dict(type=z.std(), max=z[j], max_annee=an[j], max_mois=d["mois"][j], dernier=z[-1], douze=adf(z, 0, 12)["t"]))

d = np.genfromtxt("../donnees/algerie_petrole.csv", delimiter=",", names=True); q3 = lambda v: v.reshape(-1, 3); P_, M, C = np.log(q3(d["brent"]).mean(axis=1)), np.log(q3(d["m2"])[:, 2]), np.log(q3(d["ipc"]).mean(axis=1))      # Algérie, par trimestre
seule("petrole", P_, 1); seule("monnaie", M, 2); seule("prix", C, 2)
for k, a in ((1, "constante"), (2, "tendance")):
    for nom, y, X in (("monnaie_prix", M, C), ("prix_monnaie", C, M), ("monnaie_petrole", M, P_), ("prix_petrole", C, P_), ("les_trois", M, np.column_stack([C, P_]))): etude(f"{nom}_{a}", y, X, k)

for n, m in ((92, 5000), (475, 2000)):                               # deux marches sans aucun lien : lois et faux liens
    T, R, F = np.zeros(m), np.zeros(m), np.zeros(m)
    for i in range(m): w = normales(2 * n).reshape(-1, 2).cumsum(axis=0); c = corde(w[:, 0], w[:, 1]); T[i] = adf(c["z"], 0, 0)["t"]; R[i] = c["r2"]; F[i] = abs(c["t"])
    T.sort(); sortir(f"sans_lien_{n}", dict(seuil=T[m // 20 - 1], mackinnon=seuil(2, 1, n), faux_student=100 * np.mean(F > 1.96), r2=R.mean(), faux_df=100 * np.mean(T < seuil(1, 1, n)), faux_eg=100 * np.mean(T < seuil(2, 1, n))))
for n in (92, 475):                                                  # une vraie corde, plus ou moins molle : la voit-on ?
    for l in (0.95, 0.9, 0.8, 0.6):
        h = 0
        for _ in range(500):
            v = normales(2 * n).reshape(-1, 2); w = v[:, 0].cumsum(); z = v[:, 1].copy()
            for t in range(1, n): z[t] += l * z[t - 1]
            h += adf(corde(w + z, w)["z"], 0, 0)["t"] < seuil(2, 1, n)
        sortir(f"puissance_{n}_{l}", dict(trouve=100 * h / 500))
for n in (50, 100, 200, 400):                                        # la pente de long terme : vitesse, et intervalles
    S = []
    for _ in range(1000):
        v = normales(2 * n).reshape(-1, 2); w = v[:, 0].cumsum(); z = 0.5 * v[:, 0] + math.sqrt(0.75) * v[:, 1]
        for t in range(1, n): z[t] += 0.5 * z[t - 1]
        c = corde(w + z, w); b, s = dols(w + z, w); e = c["b"][0] - 1; S.append([e, abs(e / (c["b"][0] / c["t"])) < 1.96, b - 1, abs(b - 1) < 1.96 * s])
    S = np.array(S); sortir(f"pente_{n}", dict(erreur=math.sqrt((S[:, 0]**2).mean()), moyenne=S[:, 0].mean(), couverture=100 * S[:, 1].mean(), dols_erreur=math.sqrt((S[:, 2]**2).mean()), dols_moyenne=S[:, 2].mean(), dols_couverture=100 * S[:, 3].mean()))
