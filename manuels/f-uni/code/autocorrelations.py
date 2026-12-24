# Autocorrélations, équations (2.1) à (2.10) : hausse mensuelle des prix à Alger et bruits blancs simulés, NumPy
import math
import numpy as np

d = np.genfromtxt("../donnees/algerie_mensuel.csv", delimiter=",", names=True); p = np.log(d["ipc"]); x = 100 * np.diff(p); mois = d["mois"][1:]

def acf(v, m):                                                       # autocorrélations estimées (2.1)
    c = v - v.mean(); return np.array([c[l:] @ c[:-l] for l in range(1, m + 1)]) / (c @ c)

def pacf(r):                                                         # récurrence de Durbin et Levinson (2.6)
    f = np.array([]); a = []
    for k in range(len(r)):
        b = (r[k] - f @ r[:k][::-1]) / (1 - f @ r[:k]); f = np.append(f - b * f[::-1], b); a.append(b)
    return np.array(a)

def portemanteau(r, n):                                              # Box-Pierce et Ljung-Box (2.10)
    return n * np.sum(r**2), n * (n + 2) * np.sum(r**2 / (n - np.arange(1, len(r) + 1)))

def queue(q, m):                                                     # P(khi-deux à m degrés > q), m pair
    return math.exp(-q / 2) * sum((q / 2)**k / math.factorial(k) for k in range(m // 2))

def sans_saison(v, mois):                                            # écart à la moyenne de chaque mois
    return v - np.array([v[mois == k].mean() for k in range(1, 13)])[mois.astype(int) - 1]

R = {}
r = acf(np.array([3, 6, 4, 7, 5, 5.0]), 3); a = pacf(r); q = portemanteau(r[:2], 6)       # calcul à la main
R["main"] = dict(r1=r[0], r2=r[1], r3=r[2], phi22=a[1], bp=q[0], lb=q[1], p=queue(q[1], 2))
s = sans_saison(x, mois); n = len(x); R["saison"] = dict(part=1 - s @ s / np.sum((x - x.mean())**2), bande=1.96 / math.sqrt(n))
for nom, v in {"brute": x, "corrigee": s, "annuelle": 100 * (p[12:] - p[:-12])}.items():
    r = acf(v, 24); a = pacf(r); R[nom] = {f"r{l}": r[l - 1] for l in (1, 2, 6, 11, 12, 13)} | {f"phi{l}": a[l - 1] for l in (1, 2, 12, 13)}
    R[nom]["hors"] = np.sum(np.abs(r) > 1.96 / math.sqrt(len(v))); R[nom]["prevu12"] = 1 - np.prod(1 - a[:12]**2)                # part prévisible (2.7)
    for m in (6, 12, 24):
        q = portemanteau(r[:m], len(v))[1]; R[nom][f"lb{m}"] = q
        if nom != "annuelle": R[nom][f"p{m}"] = queue(q, m)
h = 20261227
def u():
    global h
    h = (h * 1664525 + 1013904223) % 4294967296; return (h + 0.5) / 4294967296
def z():
    return math.sqrt(-2 * math.log(u())) * math.cos(2 * math.pi * u())
une = hors = l24 = sais = bp = lb = 0                                # 2 000 bruits blancs : 275 dates, puis 50 dates
for _ in range(2000):
    e = np.array([z() for _ in range(n)]); r = acf(e, 24); k = np.sum(np.abs(r) > 1.96 / math.sqrt(n)); une += k > 0; hors += k
    l24 += queue(portemanteau(r, n)[1], 24) < 0.05; sais += portemanteau(acf(sans_saison(e, mois), 12), n)[1] > R["corrigee"]["lb12"]
    q = portemanteau(acf(np.array([z() for _ in range(50)]), 12), 50); bp += queue(q[0], 12) < 0.05; lb += queue(q[1], 12) < 0.05
R["hasard"] = dict(une_barre=une / 2000, nombre=hors / 2000, rejet24=l24 / 2000, p_saison=sais / 2000, bp50=bp / 2000, lb50=lb / 2000)
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<20} {val:.10g}")
