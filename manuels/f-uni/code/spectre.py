# Analyse spectrale, équations (7.1) à (7.12) : cycles cachés, année solaire et année lunaire dans les prix à Alger, NumPy
import math
from datetime import date
import numpy as np

def base(P, n):                                                      # cosinus et sinus de périodes P, dates 0 à n - 1 (7.1)
    w = 2 * math.pi * np.outer(np.arange(n), 1 / np.atleast_1d(P)); return np.cos(w), np.sin(w)

def periodogramme(y):                                                # (7.2) et (7.3), aux fréquences j / n
    n = len(y); C, S = base(n / np.arange(1, n // 2 + 1), n); e = y - y.mean(); return ((C.T @ e)**2 + (S.T @ e)**2) / n

def fisher(I, n):                                                    # (7.7) : la plus haute barre, et sa probabilité sous le bruit blanc
    I = I[:(n - 1) // 2]; m = len(I); g = I.max() / I.sum(); return g, sum((-1)**k * math.comb(m, k + 1) * (1 - (k + 1) * g)**(m - 1) for k in range(m) if (k + 1) * g < 1)

g0 = 20270103
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n):
    return np.array([math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01()) for _ in range(n)])

R = {}; y = np.array([7.0, 2, 3, 4]); I = periodogramme(y); C, S = base(4, 4); R["main"] = dict(I1=I[0], I2=I[1], a=(C[:, 0] @ y) / 2, b=(S[:, 0] @ y) / 2)  # calcul à la main
d = np.genfromtxt("../donnees/algerie_mensuel.csv", delimiter=",", names=True); mois = d["mois"].astype(int); n = 275; an = 354.367 / (365.2425 / 12)
Z = np.column_stack([np.ones(n)] + [(mois[1:] == j) * 1.0 for j in range(2, 13)]); hors = lambda X: X - Z @ np.linalg.solve(Z.T @ Z, Z.T @ X)                       # retirer les mois du calendrier
def harmoniques(q, J):                                               # cycles de l'année de q mois : périodes q / j (7.8)
    C, S = base(q / np.array(J), n); return np.column_stack([C, S])
def test(e, X):                                                      # F des colonnes X, une fois les mois du calendrier retirés (7.9)
    A = hors(X); b = np.linalg.solve(A.T @ A, A.T @ e); g = b @ (A.T @ e); k = X.shape[1]; r = e @ e - g; return g / k / (r / (n - 12 - k)), r
Q = np.concatenate([np.arange(1060, 1181, 2), np.arange(1220, 1341, 2)]) / 100; O = np.array([np.linalg.inv(np.linalg.cholesky(A.T @ A)) @ A.T for A in (hors(harmoniques(q, [2, 3, 4, 5])) for q in Q)])
balai = lambda e: (lambda g: g / 8 / ((e @ e - g) / (n - 20)))(((O @ e)**2).sum(axis=1))                                                # le même F, pour 122 longueurs d'année
sup = np.array([balai(hors(normales(n))).max() for _ in range(2000)]); q = np.sort(sup); R["loi"] = dict(annee=an, s5=q[1899], s1=q[1979])
lune = lambda a, m: 1 + (59 * (m - 1) + 1) // 2 + 354 * (a - 1) + (3 + 11 * a) // 30 + 1948439                                       # calendrier musulman arithmétique (4.10)
jour = lambda a, m: date(a + m // 12, m % 12 + 1, 1).toordinal() + 1721425; ram = np.zeros(276)
for t in range(276):
    for a in range(1420, 1450): i, j = lune(a, 9), lune(a, 10); ram[t] += max(0, min(jour(2002, t + 1), j) - max(jour(2002, t), i)) / (j - i)
ram = np.diff(ram)                                                   # effet du Ramadan sur la hausse, comme au chapitre 4
for nom, c in (("prix", "ipc"), ("monnaie", "m2")):
    x = 100 * np.diff(np.log(d[c])); I = periodogramme(x); v = x - x.mean(); T = v @ v; P = n / np.arange(1, 138); o = np.argsort(-I)[:3]; g, p = fisher(I, n)
    R[nom] = dict(parseval=2 * I.sum() / T, g=g, p=p, P1=P[o[0]], P2=P[o[1]], P3=P[o[2]], part1=200 * I[o[0]] / T, long=200 * I[P > 18].sum() / T, annuel=200 * I[(P <= 18) & (P > 7)].sum() / T, semestre=200 * I[(P <= 7) & (P > 5)].sum() / T, court=200 * I[P <= 5].sum() / T)
    e = hors(x); X = harmoniques(an, [1, 2, 3, 4, 5]); F, r = test(e, X); A = np.column_stack([np.ones(n), X]); w = x - A @ np.linalg.solve(A.T @ A, A.T @ x)           # solaire, lunaire, les deux
    R[nom] |= dict(F=F, R2_mois=1 - e @ e / T, R2_lune=1 - w @ w / T, R2_deux=1 - r / T, reste1=(e[1:] @ e[:-1]) / (e @ e)); R[nom] |= {f"F{j}": test(e, harmoniques(an, [j]))[0] for j in range(1, 6)}
    z = hors(ram); b = z @ e / (z @ z); h = e - b * z; X1 = hors(X); X1 = X1 - np.outer(z, z @ X1) / (z @ z); g = np.linalg.solve(X1.T @ X1, X1.T @ h) @ (X1.T @ h)     # ce qui reste après le Ramadan
    R[nom] |= dict(ramadan=b, R2_ram=1 - h @ h / T, F_apres=g / 10 / ((h @ h - g) / (n - 23)))
    B = balai(e); R[nom] |= dict(annee=Q[int(np.argmax(B))], Fmax=B.max(), pmax=np.mean(sup >= B.max()))
for m in (101, 401, 1601):                                           # une barre ne devient jamais précise, une moyenne de barres si : AR(1), phi = 0,7 (7.4) à (7.6)
    K = int(round(math.sqrt(m) / 2)); j0 = (m - 1) // 10; J = np.arange(j0 - K, j0 + K + 1); C, S = base(m / J, m); f = 1 / (1 + 0.49 - 1.4 * np.cos(2 * math.pi * J / m)); a = np.zeros((1000, 2))
    for i in range(1000):
        e = normales(m); y = np.zeros(m); y[0] = e[0] / math.sqrt(0.51)
        for t in range(1, m): y[t] = 0.7 * y[t - 1] + e[t]
        I = ((C.T @ y)**2 + (S.T @ y)**2) / m; a[i] = I[K] / f[K], I.mean() / f[K]
    R[f"n{m}"] = dict(moyenne=a[:, 0].mean(), sd=a[:, 0].std(ddof=1), lisse=a[:, 1].mean(), sd_lisse=a[:, 1].std(ddof=1), barres=2 * K + 1)
N = 276; lam = 129600; D = np.diff(np.eye(N), 2, axis=0); H = np.eye(N) - np.linalg.inv(np.eye(N) + lam * D.T @ D); s = (3 / (16 * lam))**0.25                          # filtre HP, données mensuelles (7.10) à (7.12)
cp = H @ (100 * np.log(d["ipc"])); I = periodogramme(cp); P = N / np.arange(1, 139); M = np.zeros(138); E = 0.0; et = np.std(np.diff(100 * np.log(d["ipc"])), ddof=1)
for _ in range(500): w = H @ np.cumsum(et * normales(N)); M += periodogramme(w) / 500; E += w.std() / 500
R["hp"] = dict(theorie=2 * math.pi / (2 * math.asin(s)), trimestre=2 * math.pi / (2 * math.asin((3 / (16 * 1600))**0.25)), prix=P[int(np.argmax(I))], sd_prix=cp.std(), hasard=P[int(np.argmax(M))], sd_hasard=E, part_prix=I[P >= 36].sum() / I.sum(), part_hasard=M[P >= 36].sum() / M.sum())
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<20} {val:.10g}")
