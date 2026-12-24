# Processus et stationnarité, équations (1.3) à (1.12) : prix à Alger et marches au hasard simulées, NumPy
import numpy as np

d = np.genfromtxt("../donnees/algerie_mensuel.csv", delimiter=",", names=True); p = np.log(d["ipc"]); mois = d["mois"][1:]

def rho(v, l=1):                                                     # autocorrélation au retard l
    c = v - v.mean(); return (c[l:] @ c[:-l]) / (c @ c)

def droite(y, x):                                                    # pente, t classique et résidus
    cx, cy = x - x.mean(), y - y.mean(); b = cx @ cy / (cx @ cx); e = cy - b * cx; return b, b / np.sqrt(e @ e / (len(y) - 2) / (cx @ cx)), e

R = {}
g0 = 3 / (1 - 0.5**2); ne = 100 * (1 - 0.5) / (1 + 0.5)              # calcul à la main : AR(1), phi = 0,5, variance des chocs 3, n = 100
R["main"] = dict(g0=g0, n_utile=ne, se_naif=np.sqrt(g0 / 100), se_juste=np.sqrt(g0 / ne), se_exact=np.sqrt(g0 / 100 * (1 + 2 * sum((1 - l / 100) * 0.5**l for l in range(1, 100)))))
S = {"indice": d["ipc"], "mensuelle": 100 * np.diff(p), "annuelle": 100 * (p[12:] - p[:-12])}
for nom, v in S.items():                                             # les deux moitiés racontent-elles la même histoire ?
    h = len(v) // 2; R[nom] = dict(moy1=v[:h].mean(), moy2=v[h:].mean(), sd1=v[:h].std(ddof=1), sd2=v[h:].std(ddof=1), rho1=rho(v), rho12=rho(v, 12))
v = S["annuelle"]; n, f = len(v), rho(v); ne = n * (1 - f) / (1 + f)  # observations utiles (1.9), puis somme de douze mois (1.11)
R["utile"] = dict(n=n, n_utile=ne, moyenne=v.mean(), se_naif=v.std(ddof=1) / np.sqrt(n), se_juste=v.std(ddof=1) / np.sqrt(ne), n_somme=n / 12, se_somme=v.std(ddof=1) / np.sqrt(n / 12))
v = S["mensuelle"]; m = [v[mois == k].mean() for k in range(1, 13)]; R["saison"] = dict(mars=m[2], juillet=m[6], aout=m[7], decembre=m[11])
t = np.arange(len(p)) / 12; b, _, e = droite(100 * p, t)              # tendance fixe ou marche avec dérive
R["tendance"] = dict(pente=b, rho1=rho(e), derive=12 * v.mean(), sd_choc=v.std(ddof=1), sd_ecart=e.std(ddof=1))
h = 20261224
def u():
    global h
    h = (h * 1664525 + 1013904223) % 4294967296; return (h + 0.5) / 4294967296
def z():
    return np.sqrt(-2 * np.log(u())) * np.cos(2 * np.pi * u())
niv = var = 0; c = []; y10 = []; y100 = []                           # 2 000 paires de marches au hasard sans aucun lien, 100 dates
for _ in range(2000):
    a = np.array([z() for _ in range(100)]); b = np.array([z() for _ in range(100)]); x, y = a.cumsum(), b.cumsum()
    niv += abs(droite(y, x)[1]) > 1.96; var += abs(droite(b, a)[1]) > 1.96; c.append(abs(np.corrcoef(x, y)[0, 1])); y10.append(x[9]); y100.append(x[99])
R["hasard"] = dict(var10=np.mean(np.square(y10)), var100=np.mean(np.square(y100)), rejet_niveaux=niv / 2000, rejet_chocs=var / 2000, corr_moy=np.mean(c))
for nom, s in R.items():
    for c, val in s.items():
        print(f"{nom + '_' + c:<20} {val:.10g}")
