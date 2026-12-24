# Mémoire longue, équations (8.1) à (8.12) : débit du Nil, réservoir de Hurst, monnaie et prix à Alger, NumPy
import math
import numpy as np

def etendue(y):                                                      # étendue des sommes cumulées (8.1), et la même en écarts-types (8.2)
    s = np.cumsum(y - y.mean()); r = max(s.max(), 0) - min(s.min(), 0); return r, r / y.std()

def autocov(d, n):                                                   # autocovariances de (1 - L)^d y = e, variance de e égale à 1 (8.5)
    g = np.zeros(n); g[0] = math.gamma(1 - 2 * d) / math.gamma(1 - d)**2
    for l in range(1, n): g[l] = g[l - 1] * (l - 1 + d) / (l - d)
    return g

def ondes(n, m):                                                     # logarithme des m premières fréquences, cosinus et sinus
    w = 2 * math.pi * np.arange(1, m + 1) / n; A = np.outer(w, np.arange(n)); return np.log(w), np.cos(A), np.sin(A)

def whittle(y, O):                                                   # d de Whittle local (8.9) : zéro de la dérivée, par dichotomie
    l, C, S = O; e = y - y.mean(); I = (C @ e)**2 + (S @ e)**2; a, b = -0.499, 1.0; q = l.mean()
    for _ in range(45):
        c = (a + b) / 2; w = I * np.exp(2 * c * l); a, b = (c, b) if (w @ l) / w.sum() < q else (a, c)
    return (a + b) / 2

def gph(y, O, n):                                                    # d de Geweke et Porter-Hudak (8.8) : une régression
    l, C, S = O; e = y - y.mean(); I = ((C @ e)**2 + (S @ e)**2) / n; x = -2 * np.log(2 * np.sin(np.exp(l) / 2)); x = x - x.mean(); return x @ np.log(I) / (x @ x), math.pi / math.sqrt(6 * (x @ x))

def vraisemblance(y, d):                                             # vraisemblance exacte de (8.3), récurrence de Durbin et Levinson, moyenne par moindres carrés généralisés
    n = len(y); g = autocov(d, n); f = np.zeros(0); v = g[0]; e = np.zeros(n); u = np.zeros(n); s = np.zeros(n); e[0], u[0], s[0] = y[0], 1, v
    for t in range(1, n):
        k = d / (t - d); f = np.append(f - k * f[::-1], k); v *= 1 - k * k; e[t] = y[t] - f @ y[t - 1::-1][:t]; u[t] = 1 - f.sum(); s[t] = v
    mu = (e * u / s).sum() / (u * u / s).sum(); r = e - mu * u; s2 = (r * r / s).mean(); return -n / 2 * (math.log(2 * math.pi * s2) + 1) - np.log(s).sum() / 2, mu, s2

def balayage(y, h):                                                  # plus grand F, chapitre 6
    n = len(y); k = np.arange(h, n - h + 1); c = np.cumsum(y); T = c[-1]; g = k * (n - k) / n * (c[k - 1] / k - (T - c[k - 1]) / (n - k))**2; F = g / ((y @ y - T * T / n - g) / (n - 2)); return F.max(), k[int(np.argmax(F))]

def coupe(y, k):
    return np.concatenate([y[:k] - y[:k].mean(), y[k:] - y[k:].mean()])

g0 = 20270104
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n):
    return np.array([math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01()) for _ in range(n)])

R = {}; y = np.array([5.0, 7, 6, 2]); s = np.cumsum(y - 5); p = np.ones(5)                                                             # calcul à la main : réservoir, puis poids de d = 0,4
for j in range(1, 5): p[j] = p[j - 1] * (j - 1 + 0.4) / j
R["main"] = dict(R=etendue(y)[0], RS=etendue(y)[1], psi1=p[1], psi2=p[2], psi3=p[3], psi4=p[4], rho1=0.4 / 0.6, rho2=0.4 / 0.6 * 1.4 / 1.6)
nil = np.genfromtxt("../donnees/nil.csv", delimiter=",", names=True)["debit"]; d = np.genfromtxt("../donnees/algerie_mensuel.csv", delimiter=",", names=True); mois = d["mois"].astype(int)[1:]
hors = lambda c: (lambda x: x - np.array([x[mois == m].mean() for m in mois]))(100 * np.diff(np.log(d[c]))); series = dict(nil=nil, monnaie=hors("m2"), prix=hors("ipc"))
F, k = balayage(nil, 15); r, q = etendue(nil); rs = np.array([etendue(normales(100))[1] for _ in range(5000)])
R["barrage"] = dict(moyenne=nil.mean(), sd=nil.std(), R=r, RS=q, H=math.log(q) / math.log(50), feller=math.sqrt(50 * math.pi), hasard=rs.mean(), p=np.mean(rs >= q), F=F, annee=1871 + k, avant=nil[:k].mean(), apres=nil[k:].mean(), R_avant=etendue(nil[:k])[0], R_apres=etendue(nil[k:])[0], RS_apres=etendue(nil[k:])[1])
for nom, x in series.items():                                        # d estimé, puis après une rupture ; deux nombres de fréquences
    n = len(x); k = balayage(x, int(0.15 * n))[1]; z = coupe(x, k); T = {}
    for c, a in (("a", 0.6), ("b", 0.7)): O = ondes(n, int(n**a)); T |= {f"m_{c}": len(O[0]), f"d_{c}": whittle(x, O), f"se_{c}": 0.5 / math.sqrt(len(O[0])), f"gph_{c}": gph(x, O, n)[0], f"rupt_{c}": whittle(z, O)}
    G = np.arange(-450, 500, 5) / 1000; L = [vraisemblance(x, a) for a in G]; i = int(np.argmax([a[0] for a in L])); b = lambda l, p: -2 * l + p * math.log(n); l0 = -n / 2 * (math.log(2 * math.pi * x.var()) + 1); l1 = -n / 2 * (math.log(2 * math.pi * (z @ z) / n) + 1)
    R[nom] = T | dict(d_mv=G[i], mu=L[i][1], bic0=b(l0, 2), bic_d=b(L[i][0], 3), bic_r=b(l1, 4))                                       # bruit, mémoire longue, rupture (8.12)
n = 100; g = autocov(0.4, n); ACF = [g[l] / g[0] for l in (1, 10, 50, 99)]; v = (g[0] + 2 * ((1 - np.arange(1, n) / n) * g[1:]).sum()) / n; R["acf"] = dict(l1=ACF[0], l10=ACF[1], l50=ACF[2], l99=ACF[3], ar10=ACF[0]**10, var=g[0], rapport=math.sqrt(v / (g[0] / n)), sd_iid=math.sqrt(g[0] / n), sd_long=math.sqrt(v))          # moyenne (8.7)
C = np.linalg.cholesky(np.array([[g[abs(i - j)] for j in range(n)] for i in range(n)])) / math.sqrt(g[0]); O = ondes(n, 15); saut = 2.0 * (np.arange(n) < 28)
for nom in ("bruit", "longue", "rupture", "ar"):                     # qui trompe qui ? 1 000 séries de 100 dates
    D = np.zeros(1000); f = np.zeros(1000)
    for i in range(1000):
        y = normales(n)
        if nom == "longue": y = C @ y
        if nom == "rupture": y = y + saut
        if nom == "ar":
            y[0] /= math.sqrt(0.75)
            for t in range(1, n): y[t] += 0.5 * y[t - 1]
        D[i] = whittle(y, O); f[i] = balayage(y, 15)[0]
    R["sim_" + nom] = dict(d=D.mean(), sd=D.std(ddof=1), rejet=np.mean(D / (0.5 / math.sqrt(15)) > 1.645), rupture=np.mean(f > 8.36))
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<20} {val:.10g}")
