# Ruptures, équations (6.1) à (6.12) : dater un changement, puis refaire les tests ; M2 et prix à Alger, NumPy
import math
import numpy as np

def base(n, k):                                                      # termes déterministes orthonormés : constante, tendance
    t = np.arange(n) - (n - 1) / 2; return np.column_stack([np.ones(n) / math.sqrt(n), t / math.sqrt(t @ t)])[:, :k]

def balayage(y, h):                                                  # F de Chow à chaque date possible (6.2) à (6.4), h observations au moins de chaque côté
    n = len(y); k = np.arange(h, n - h + 1); c = np.cumsum(y); T = c[-1]; g = k * (n - k) / n * (c[k - 1] / k - (T - c[k - 1]) / (n - k))**2; return k, g / ((y @ y - T * T / n - g) / (n - 2))

def longue(e, L):                                                    # variance de long terme, poids de Bartlett
    return (e @ e + 2 * sum((1 - l / (L + 1)) * (e[l:] @ e[:-l]) for l in range(1, L + 1))) / len(e)

def kpss(e, L):                                                      # e : résidus, moyenne ou deux moyennes retirées (6.11)
    s = np.cumsum(e); return s @ s / len(e)**2 / longue(e, L)

def coupe(y, k):                                                     # écarts aux deux moyennes
    return np.concatenate([y[:k] - y[:k].mean(), y[k:] - y[k:].mean()])

def preparer(n, h):                                                  # saut et changement de pente à chaque date, orthogonalisés
    Q = base(n, 2); K = np.arange(h, n - h); U = np.zeros((len(K), n)); V = np.zeros((len(K), n)); t = np.arange(n)
    for i, k in enumerate(K):
        a = (t >= k) * 1.0; a = a - Q @ (Q.T @ a); a /= math.sqrt(a @ a); b = np.maximum(0, t - k + 1.0); b = b - Q @ (Q.T @ b); b = b - a * (a @ b); U[i] = a; V[i] = b / math.sqrt(b @ b)
    return Q, K, U, V

def zivot(y, P):                                                     # plus petit t de Dickey et Fuller parmi toutes les dates (6.9), (6.10)
    Q, K, U, V = P; a = y[:-1] - Q @ (Q.T @ y[:-1]); b = np.diff(y); b = b - Q @ (Q.T @ b); u, v, p, q = U @ a, V @ a, U @ b, V @ b
    aa = a @ a - u**2 - v**2; ab = a @ b - u * p - v * q; bb = b @ b - p**2 - q**2; r = ab / aa; t = r / np.sqrt((bb - r * ab) / (len(b) - 5) / aa); i = int(np.argmin(t)); return t[i], K[i]

g0 = 20270102
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n):
    return np.array([math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01()) for _ in range(n)])

R = {}; y = np.array([1.0, 3, 2, 6, 8, 7]); k, F = balayage(y, 1); R["main"] = {f"F{i}": f for i, f in zip(k, F)}                       # calcul à la main
d = np.genfromtxt("../donnees/algerie_mensuel.csv", delimiter=",", names=True); an = d["annee"].astype(int); mois = d["mois"].astype(int); S = np.column_stack([(mois == j) - 1 / 12 for j in range(2, 13)])
def sans(y, S):                                                      # série sans ses saisons, tendance conservée
    A = np.column_stack([S, base(len(y), 2)]); return y - S @ np.linalg.solve(A.T @ A, A.T @ y)[:11]
date = lambda i: 100 * an[i] + mois[i]                               # 201204 : avril 2012
n = 275; h = 41; sup = np.zeros(5000)                                # loi du plus grand F sous l'hypothèse nulle (6.5)
for i in range(5000): sup[i] = balayage(normales(n), h)[1].max()
q = np.sort(sup); R["loi"] = dict(s10=q[4499], s5=q[4749], s1=q[4949], naif=np.mean(sup > 3.84))
for nom, c in (("monnaie", "m2"), ("prix", "ipc")):
    x = sans(100 * np.diff(np.log(d[c])), S[1:]); k, F = balayage(x, h); i = int(np.argmax(F)); m = k[i]; a, b = x[:m], x[m:]; s1, s2 = a.std(ddof=1), b.std(ddof=1)
    W = np.array([(x[j:].mean() - x[:j].mean())**2 / (x[:j].var(ddof=1) / j + x[j:].var(ddof=1) / (n - j)) for j in k]); D = np.zeros(2000)                             # version robuste (6.7)
    for r in range(2000): e = normales(n); D[r] = k[int(np.argmax(balayage(np.concatenate([a.mean() + s1 * e[:m], b.mean() + s2 * e[m:]]), h)[1]))]                         # précision de la date (6.6)
    D = np.sort(D).astype(int); e0, e1 = x - x.mean(), coupe(x, m)
    R[nom] = dict(F=F[i], p=np.mean(sup >= F[i]), date=date(m + 1), avant=a.mean(), apres=b.mean(), sd1=s1, sd2=s2, W=W.max(), dateW=date(k[int(np.argmax(W))] + 1), bas=date(D[99] + 1), haut=date(D[1899] + 1), kpss0=kpss(e0, 5), kpss1=kpss(e1, 5))
    if nom == "monnaie": M, kM = x, m
v = np.zeros(2000)
for i in range(2000): v[i] = kpss(coupe(normales(n), kM), 5)
R["monnaie"] |= dict(seuil_kpss=np.sort(v)[1899], p_kpss=np.mean(v >= R["monnaie"]["kpss1"]))
c1 = np.concatenate([[0], np.cumsum(M)]); c2 = M @ M; best = (math.inf, 0, 0)                                                         # deux ruptures, toutes les paires de dates (6.12)
for a in range(h, n - 2 * h + 1):
    b = np.arange(a + h, n - h + 1); s = c2 - c1[a]**2 / a - (c1[b] - c1[a])**2 / (b - a) - (c1[n] - c1[b])**2 / (n - b); j = int(np.argmin(s))
    if s[j] < best[0]: best = (s[j], a, b[j])
s0 = c2 - c1[n]**2 / n; e = coupe(M, kM); s1 = e @ e; s2, a, b = best; bic = lambda s, m: n * math.log(s / n) + (1 + 2 * m) * math.log(n)
R["deux"] = dict(date1=date(a + 1), date2=date(b + 1), m1=M[:a].mean(), m2=M[a:b].mean(), m3=M[b:].mean(), F=(s1 - s2) / (s2 / (n - 3)), bic0=bic(s0, 0), bic1=bic(s1, 1), bic2=bic(s2, 2))
P = preparer(275, h); Z = np.zeros(2000)                             # Zivot et Andrews : niveau, tendance, saut et pente
for i in range(2000): Z[i] = zivot(np.cumsum(normales(276)), P)[0]
q = np.sort(Z); R["zivot"] = dict(s1=q[19], s5=q[99], s10=q[199])
for nom, c in (("monnaie", "m2"), ("prix", "ipc")):
    t, k = zivot(sans(100 * np.log(d[c]), S), P); R["zivot"] |= {f"t_{nom}": t, f"date_{nom}": date(k + 1), f"p_{nom}": np.mean(Z <= t)}
Q = base(199, 1); f = 0.5; X = {}                                    # un saut trompe le test de Dickey et Fuller (6.8) : phi = 0,5, 200 dates
for s in (0, 3, 5, 6, 8):
    r = 0; acc = 0.0
    for _ in range(1000):
        e = normales(200); w = np.zeros(200); w[0] = e[0] / math.sqrt(1 - f * f)
        for t in range(1, 200): w[t] = f * w[t - 1] + e[t]
        w = w + s * (np.arange(200) >= 100); c = w - w.mean(); acc += (c[1:] @ c[:-1]) / (c @ c); a = w[:-1] - Q @ (Q.T @ w[:-1]); b = np.diff(w); b = b - Q @ (Q.T @ b); p = a @ b / (a @ a); r += p / math.sqrt((b @ b - p * (a @ b)) / 197 / (a @ a)) < -2.88
    g = 1 / (1 - f * f); X |= {f"adf{s}": r / 1000, f"rho{s}": acc / 1000, f"theorie{s}": (f * g + s * s / 4) / (g + s * s / 4)}
R["saut"] = X
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<20} {val:.10g}")
