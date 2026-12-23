# Sources d'endogénéité, équations (1.2) à (1.8), NumPy
import numpy as np

d = np.genfromtxt("../donnees/formation.csv", delimiter=",", names=True)

def mco(y, *X):                                                # moindres carrés et écart-type HC3 du premier coefficient
    X = np.column_stack([np.ones(len(y)), *X]); A = np.linalg.inv(X.T @ X); b = A @ X.T @ y; e = y - X @ b
    h = ((X @ A) * X).sum(1)
    return b[1], np.sqrt((((X @ A[:, 1]) * e / (1 - h))**2).sum()), e

f = d["formation"]; exp = d["tirage"] == 1; enq = (f == 1) | ~exp      # le tirage au sort ; les formés et l'enquête
C = np.column_stack([d["age"] / 10, (d["age"] / 10)**2, d["etudes"], d["noir"], d["hispanique"], d["marie"], d["sans_diplome"]])
R = np.column_stack([d["revenu74"], d["revenu75"]]) / 1000; r78, r75 = d["revenu78"], d["revenu75"]
vrai = mco(r78[exp], f[exp]); naif = mco(r78[enq], f[enq])
m1 = mco(r78[enq], f[enq], C[enq]); m2 = mco(r78[enq], f[enq], C[enq], R[enq])
temoins = r78[exp & (f == 0)].mean(); biais = temoins - r78[~exp].mean()                       # (1.7)
p0 = mco(r75[exp], f[exp]); p1 = mco(r75[enq], f[enq], C[enq])                                 # effet sur un revenu déjà passé
# Un marché simulé, 20 000 jours : demande q = 10 - p + ud, offre q = p + us
h = 20261223
def u():
    global h
    h = (h * 1664525 + 1013904223) % 4294967296; return (h + 0.5) / 4294967296
def z():
    a = u(); return np.sqrt(-2 * np.log(a)) * np.cos(2 * np.pi * u())
n = 20000; T = np.array([[2 * z(), z()] for _ in range(n)]); ud, us = T[:, 0], T[:, 1]
p = (10 + ud - us) / 2; q = (10 + ud + us) / 2; m = mco(q, p)
# Un passé qui persiste : y(t) = 0,5 y(t-1) + u(t), u(t) = 0,4 u(t-1) + e(t)
y = np.zeros(n); v = 0
for t in range(1, n):
    v = 0.4 * v + z(); y[t] = 0.5 * y[t - 1] + v
r = mco(y[1:], y[:-1])
res = {"tires": exp.sum(), "enquete": (~exp).sum(), "vrai": vrai[0], "vrai_et": vrai[1], "naif": naif[0], "naif_et": naif[1],
       "profil": m1[0], "profil_et": m1[1], "passe": m2[0], "passe_et": m2[1], "temoins": temoins, "biais": biais,
       "placebo_tirage": p0[0], "placebo_tirage_et": p0[1], "placebo_enq": p1[0], "placebo_enq_et": p1[1], "marche": m[0],
       "marche_formule": (1 * 4 - 1 * 1) / (4 + 1), "cor_residu": round(np.corrcoef(p, m[2])[0, 1], 8) + 0.0, "cor_erreur": np.corrcoef(p, ud)[0, 1],
       "memoire": r[0], "memoire_formule": (0.5 + 0.4) / (1 + 0.5 * 0.4)}
for nom, val in res.items():
    print(f"{nom:<18} {val:.10g}")
