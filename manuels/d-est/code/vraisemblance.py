# Maximum de vraisemblance, équations (2.1) à (2.10) : trois durées, quatre lois pour 48 wilayas, revenus tronqués et simulation, NumPy
import math
import numpy as np

g0 = 20270412
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def digamma(x):                                                      # dérivée de ln Gamma : on monte jusqu'à 12, puis série
    s = 0.0
    while x < 12: s -= 1 / x; x += 1
    z = 1 / x**2; return s + math.log(x) - 0.5 / x - z * (1 / 12 - z * (1 / 120 - z * (1 / 252 - z * (1 / 240 - z / 132))))
def trigamma(x):
    s = 0.0
    while x < 12: s += 1 / x**2; x += 1
    z = 1 / x**2; return s + 1 / x + z / 2 + z / x * (1 / 6 - z * (1 / 30 - z * (1 / 42 - z * (1 / 30 - z * 5 / 66))))
def phi(x): return math.exp(-x * x / 2) / math.sqrt(2 * math.pi)
def Phi(x): return 0.5 * math.erfc(-x / math.sqrt(2))
def estimer(score, t, fisher=False):                                 # Newton ; si fisher, la courbure A est remplacée par le bruit B
    for _ in range(500):
        psi, A = score(t); B = psi.T @ psi / len(psi); pas = np.linalg.solve(B if fisher else A, psi.mean(axis=0)); t = t + pas
        if abs(pas).max() < 1e-13 * (1 + abs(t).max()): break
    psi, A = score(t); n = len(psi); B = psi.T @ psi / n; e = lambda V: np.sqrt(np.diag(V) / n); b = e(np.linalg.inv(B)); return (t, b) if fisher else (t, e(np.linalg.inv(A)), b, e(np.linalg.inv(A) @ B @ np.linalg.inv(A)))      # (2.8)
def normal(y):
    def s(t): m, d = t; u = y - m; k = 2 * u.mean() / d**3; return np.column_stack([u / d**2, -1 / d + u**2 / d**3]), np.array([[1 / d**2, k], [k, -1 / d**2 + 3 * (u**2).mean() / d**4]])
    return s
def gamma(y):                                                        # forme k, moyenne m
    def s(t): k, m = t; c = 1 / m - y.mean() / m**2; return np.column_stack([math.log(k / m) + 1 + np.log(y) - y / m - digamma(k), -k / m + k * y / m**2]), np.array([[trigamma(k) - 1 / k, -c], [-c, -k / m**2 + 2 * k * y.mean() / m**3]])
    return s
def ln_normal(y, m, d): return (-0.5 * math.log(2 * math.pi) - math.log(d) - 0.5 * ((y - m) / d)**2).sum()
def ln_gamma(y, k, m): return (k * math.log(k / m) + (k - 1) * np.log(y) - k * y / m - math.lgamma(k)).sum()
def forme(y):                                                        # gamma : la moyenne est m, il reste une équation pour k
    c = math.log(y.mean()) - np.log(y).mean(); k = 0.5 / c
    for _ in range(50): k = 1 / (1 / k + (-c + math.log(k) - digamma(k)) / (k**2 * (1 / k - trigamma(k))))
    return k
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")

y = np.array([2., 3, 7]); l = 1 / y.mean(); L = lambda a: 3 * math.log(a) - a * y.sum()                                                        # trois durées, loi exponentielle
sortir("main", dict(taux=l, ecart_taux=l / math.sqrt(3), duree=1 / l, ecart_duree=1 / l / math.sqrt(3), l_010=L(0.1), l_025=L(0.25), l_050=L(0.5)))

d = np.genfromtxt("../donnees/wilayas.csv", delimiter=",", names=True, encoding="utf-8", usecols=range(1, 7)); y = 1000 * d["creations"] / d["population"]; n = len(y); z = np.log(y); m = y.mean()      # entreprises créées pour 1 000 habitants
a = dict(normale=ln_normal(y, m, y.std()), exponentielle=ln_gamma(y, 1, m), lognormale=ln_normal(z, z.mean(), z.std()) - z.sum(), gamma=ln_gamma(y, forme(y), m))
for k in a: sortir(k, dict(vraisemblance=a[k], aic=2 * (1 if k == "exponentielle" else 2) - 2 * a[k]))      # (2.10)
for nom, s, t in (("lognormale", normal(z), [z.mean(), z.std()]), ("gamma", gamma(y), [forme(y), m])):
    t, A, B, S = estimer(s, np.array(t))
    for j, c in enumerate(("p1", "p2")): sortir(f"{nom}_{c}", dict(valeur=t[j], courbure=A[j], bruit=B[j], sandwich=S[j]))
u, s = z.mean(), z.std(); sortir("lognormale", dict(mediane=math.exp(u), ecart_mediane=math.exp(u) * s / math.sqrt(n), moyenne=math.exp(u + s**2 / 2), plus_de_1=100 * (1 - Phi(-u / s)))); sortir("wilayas", dict(plus_de_1=100 * (y > 1).mean(), normale_negatif=100 * Phi(-m / y.std())))      # (2.7)

y = np.genfromtxt("../donnees/epargne.csv", delimiter=",", names=True)["revenu"]; z = np.log(y); a, b = math.log(10), math.log(200)      # 9 275 revenus, gardés seulement entre 10 000 et 200 000 dollars
def tronquee(t):
    m, d = t; u = z - m; p, q = (a - m) / d, (b - m) / d; D = Phi(q) - Phi(p); return np.column_stack([u / d**2 - (phi(p) - phi(q)) / (d * D), -1 / d + u**2 / d**3 - (p * phi(p) - q * phi(q)) / (d * D)]), None
t, e = estimer(tronquee, np.array([z.mean(), z.std()]), True); D = Phi((b - t[0]) / t[1]) - Phi((a - t[0]) / t[1]); v0 = ln_normal(z, z.mean(), z.std()) - z.sum(); v1 = ln_normal(z, *t) - z.sum() - len(z) * math.log(D)
sortir("revenu_naif", dict(p1=z.mean(), p2=z.std(), mediane=math.exp(z.mean()), vraisemblance=v0, sous_10=100 * Phi((a - z.mean()) / z.std()))); sortir("revenu_tronque", dict(p1=t[0], ecart_p1=e[0], p2=t[1], ecart_p2=e[1], mediane=math.exp(t[0]), vraisemblance=v1, sous_10=100 * Phi((a - t[0]) / t[1])))

S = 2000                                                             # simulation
for n in (10, 100):
    F = np.zeros((S, 6))
    for r in range(S):
        x = np.array([-math.log(u01()) for _ in range(n)]); l = 1 / x.mean(); y = np.array([-(math.log(u01()) + math.log(u01())) / 2 for _ in range(n)]); m = y.mean(); w = np.array([u01() for _ in range(n)])
        F[r] = l, abs(l - 1) < 1.96 * l / math.sqrt(n), abs(m - 1) < 1.96 * m / math.sqrt(n), abs(m - 1) < 1.96 * y.std() / math.sqrt(n), (w.max() - 1)**2, (2 * w.mean() - 1)**2
    f = F.mean(axis=0); sortir(f"sim_{n}", dict(taux=f[0], couverture=100 * f[1], fausse_loi=100 * f[2], fausse_sandwich=100 * f[3], maximum=math.sqrt(f[4]), double_moyenne=math.sqrt(f[5])))
F = np.zeros((S, 2))
for r in range(S): y = np.array([-(math.log(u01()) + math.log(u01())) / 2 for _ in range(200)]); F[r] = forme(y), y.mean()**2 / y.var()
sortir("forme", dict(vraisemblance=math.sqrt(200 * ((F[:, 0] - 2)**2).mean()), moments=math.sqrt(200 * ((F[:, 1] - 2)**2).mean()), borne=math.sqrt(1 / (trigamma(2) - 0.5))))      # (2.6)
