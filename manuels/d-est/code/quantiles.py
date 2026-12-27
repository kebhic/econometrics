# Régression quantile, équations (7.1) à (7.10) : méthode exacte du simplexe, courbe d'Engel, plan d'épargne, wilayas et simulation, NumPy
import math
import numpy as np

g0 = 20270417
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n): v = np.array([[u01(), u01()] for _ in range(n // 2)]); a = np.sqrt(-2 * np.log(v[:, 0])); return np.concatenate([a * np.cos(2 * math.pi * v[:, 1]), a * np.sin(2 * math.pi * v[:, 1])])
def mco(X, y, w=None): W = X if w is None else X * w[:, None]; return np.linalg.solve(W.T @ X, W.T @ y)
def depart(X, y, w):                                                 # p points proches de la droite des moindres carrés, sans répétition
    r = np.where(w > 0, abs(y - X @ mco(X, y, w)), np.inf); h, Q = [], []
    for i in np.argsort(r, kind="stable"):
        z = X[i].copy()
        for q in Q: z = z - (q @ z) * q
        if math.sqrt(z @ z) > 1e-6 * math.sqrt(X[i] @ X[i]): h.append(i); Q.append(z / math.sqrt(z @ z))
        if len(h) == X.shape[1]: return np.array(h)
def quantile(X, y, tau, w=None):                                     # minimum exact de (7.4) : la solution passe par p points ; on en change un à la fois
    w = np.ones(len(y)) if w is None else w; h = depart(X, y, w); petit = 1e-10 * (1 + abs(y).max())
    for _ in range(5000):
        I = np.linalg.inv(X[h]); b = I @ y[h]; u = y - X @ b; Z = X @ I; v = abs(u) <= petit; v[h] = False; s = w * (tau - (u < 0)); s[h] = 0; s[v] = 0; g = s @ Z
        haut = w[h] * (1 - tau) - g + (w[v][:, None] * ((1 - tau) * np.maximum(Z[v], 0) + tau * np.maximum(-Z[v], 0))).sum(axis=0)       # pente de la perte si la droite monte au point j
        bas = w[h] * tau + g + (w[v][:, None] * (tau * np.maximum(Z[v], 0) + (1 - tau) * np.maximum(-Z[v], 0))).sum(axis=0)               # et si elle descend
        m = np.minimum(haut, bas); j = m.argmin()
        if m[j] > -1e-9: return b
        z = Z[:, j] if haut[j] <= bas[j] else -Z[:, j]; k = (u * z > 0) & (w > 0) & ~v; k[h] = False; k = np.flatnonzero(k); t = u[k] / z[k]; o = np.argsort(t, kind="stable"); k = k[o]
        h[j] = k[np.flatnonzero(m[j] + np.cumsum(w[k] * abs(z[k])) >= 0)[0]]          # on avance tant que la perte baisse
z_ = {0.1: 1.2815515655446004, 0.25: 0.6744897501960817, 0.5: 0.0, 0.75: 0.6744897501960817, 0.9: 1.2815515655446004}
def bord(X, y, tau, j, cote): return quantile(np.vstack([X, np.eye(X.shape[1])[j]]), np.append(y, cote * 10), tau, np.append(np.ones(len(y)), 1e-6))[j]      # s'il y a plusieurs solutions, la plus petite (cote = -1) ou la plus grande (cote = 1) pour le coefficient j
def largeur(n, tau): z = z_[tau]; f = math.exp(-z * z / 2) / math.sqrt(2 * math.pi); return min(n**(-1 / 3) * 1.959963985**(2 / 3) * (1.5 * f * f / (2 * z * z + 1))**(1 / 3), 0.75 * min(tau, 1 - tau))
def estimer(X, y, tau):                                              # coefficients, écarts-types (7.6) et inverse de D
    h = largeur(len(y), tau); g = X @ (quantile(X, y, tau + h) - quantile(X, y, tau - h)); f = np.where(g > 0, 2 * h / np.where(g > 0, g, 1), 0); D = np.linalg.inv(X.T @ (X * f[:, None])); return quantile(X, y, tau), np.sqrt(tau * (1 - tau) * np.diag(D @ X.T @ X @ D)), D
def perte(u, tau): return (u * (tau - (u < 0))).sum()
def comparer(X, a, b, s, t, j): return (b[0][j] - a[0][j]) / math.sqrt(a[1][j]**2 + b[1][j]**2 - 2 * (s - s * t) * (a[2] @ X.T @ X @ b[2])[j, j])      # (7.8), s < t
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")
T = (0.1, 0.25, 0.5, 0.75, 0.9); nom_ = lambda t: f"{100 * t:.0f}"

y = np.array([1., 2, 3, 4, 20])                                      # cinq nombres : la perte (7.3) selon le prix d'une erreur
for tau in (0.5, 0.75): sortir("nombres_" + nom_(tau), {f"en_{q}": perte(y - q, tau) for q in (2, 3, 4, 20)})
x, y = np.arange(1, 5.), np.array([1., 2, 6, 4]); X = np.column_stack([np.ones(4), x]); b = mco(X, y); sortir("main", dict(mco_pente=b[1]))      # quatre points
for i in range(4):
    for j in range(i + 1, 4): b = np.linalg.solve(X[[i, j]], y[[i, j]]); sortir(f"main_{i + 1}{j + 1}", dict(pente=b[1], perte=perte(y - X @ b, 0.5)))
for tau in (0.5, 0.75): b = quantile(X, y, tau); sortir("main_" + nom_(tau) + "_solution", dict(pente=b[1], en_4=b[0] + 4 * b[1], perte=perte(y - X @ b, tau)))

d = np.genfromtxt("../donnees/engel.csv", delimiter=",", names=True); x, y = d["revenu"], d["alimentation"]; n = len(y); X = np.column_stack([np.ones(n), x]); b = mco(X, y); sortir("engel", dict(moyenne=b[1])); E = {}      # 235 ménages
for t in T: b, s, D = E[t] = estimer(X, y, t); sortir("engel_" + nom_(t), dict(constante=b[0], pente=b[1], ecart=s[1], sous=100 * (y < X @ b - 1e-6).mean(), revenu_500=b[0] + 500 * b[1], revenu_2000=b[0] + 2000 * b[1], elasticite=quantile(np.column_stack([np.ones(n), np.log(x)]), np.log(y), t)[1]))
sortir("engel", dict(difference=E[0.9][0][1] - E[0.1][0][1], z=comparer(X, E[0.1], E[0.9], 0.1, 0.9, 1)))
B = np.zeros((400, 3))                                               # bootstrap : on retire des ménages au hasard, avec remise
for r in range(400): w = np.bincount([int(u01() * n) for _ in range(n)], minlength=n).astype(float); B[r] = [quantile(X, y, t, w)[1] for t in (0.1, 0.5, 0.9)]
e = B.std(axis=0, ddof=1); sortir("engel_bootstrap", dict(ecart_10=e[0], ecart_50=e[1], ecart_90=e[2], ecart_difference=(B[:, 2] - B[:, 0]).std(ddof=1)))

d = np.genfromtxt("../donnees/epargne.csv", delimiter=",", names=True); y = d["patrimoine"]; n = len(y); X = np.column_stack([np.ones(n), d["eligible"], d["revenu"] / 10, d["revenu"]**2 / 1000, d["age"] / 10, d["age"]**2 / 100, d["marie"], d["taille"]]); sortir("plan", dict(moyenne=mco(X, y)[1])); E = {}      # 9 275 ménages
y = y + 1e-4 * np.array([u01() - 0.5 for _ in range(n)])             # au plus 5 cents par ménage, pour séparer les montants égaux
for t in T: b, s, D = E[t] = estimer(X, y, t); sortir("plan_" + nom_(t), dict(effet=b[1], ecart=s[1]))
sortir("plan", dict(z_10_90=comparer(X, E[0.1], E[0.9], 0.1, 0.9, 1), z_50_90=comparer(X, E[0.5], E[0.9], 0.5, 0.9, 1)))

d = np.genfromtxt("../donnees/wilayas.csv", delimiter=",", names=True, encoding="utf-8", usecols=range(1, 7)); y = 1000 * d["creations"] / d["population"]; X = np.column_stack([np.ones(48), d["analphabetisme"], d["littoral"], d["sud"]]); m = y < y.max(); y2 = y + 10 * (y == y.max())      # 48 wilayas, avec et sans Tipaza
b, s, D = estimer(X, y, 0.5); sortir("wilayas", dict(moyenne=mco(X, y)[2], moyenne_sans=mco(X[m], y[m])[2], moyenne_erreur=mco(X, y2)[2], mediane_min=bord(X, y, 0.5, 2, -1), mediane_max=bord(X, y, 0.5, 2, 1), ecart=s[2], mediane_sans_min=bord(X[m], y[m], 0.5, 2, -1), mediane_sans_max=bord(X[m], y[m], 0.5, 2, 1), mediane_erreur_min=bord(X, y2, 0.5, 2, -1), mediane_erreur_max=bord(X, y2, 0.5, 2, 1), analphabetisme=b[1], ecart_analphabetisme=s[1]))

R = 1000                                                             # simulation : y = 1 + x + hasard ; pente moyenne et pente médiane égales à 1
for monde, vrai in (("eventail", 1 + 0.5 * z_[0.9]), ("extremes", 1.0)):
    for n in (50, 200):
        F = np.zeros((R, 8))
        for i in range(R):
            x = np.array([2 * u01() for _ in range(n)]); e = normales(n); y = 1 + x + (0.5 * (1 + x) * e if monde == "eventail" else e * np.array([5 if u01() < 0.1 else 1 for _ in range(n)])); X = np.column_stack([np.ones(n), x]); b = mco(X, y)[1]; q, s, _ = estimer(X, y, 0.5); q9, s9, _ = estimer(X, y, 0.9)
            F[i] = b, (b - 1)**2, q[1], (q[1] - 1)**2, abs(q[1] - 1) < 1.96 * s[1], q9[1], (q9[1] - vrai)**2, abs(q9[1] - vrai) < 1.96 * s9[1]
        f = F.mean(axis=0); sortir(f"{monde}_{n}", dict(moyenne=f[0], erreur_moyenne=math.sqrt(f[1]), mediane=f[2], erreur_mediane=math.sqrt(f[3]), couverture_mediane=100 * f[4], quantile_90=f[5], erreur_90=math.sqrt(f[6]), couverture_90=100 * f[7]))
