# Contrôle synthétique, équations (8.1) à (8.9) : poids positifs, essais à blanc, tabac en Californie, choc pétrolier de 1986 en Algérie, surajustement, NumPy
import math
import numpy as np

g0 = 20270408
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normale(): return math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01())
def poids(y, X):                                                     # (8.4) et (8.5) : on ajoute un donneur à la fois, on retire ceux dont le poids devient négatif
    E = X - y[:, None]; M = E.T @ E; J = len(M); w = np.zeros(J); P = [int(np.argmin(np.diag(M)))]; w[P] = 1; tol = 1e-10 * np.trace(M) / J
    for _ in range(500):
        r = M @ w; r -= w @ r; r[P] = 0; j = int(np.argmin(r))
        if r[j] > -tol or len(P) >= len(y): break
        P.append(j)
        while True:
            s = np.linalg.solve(M[np.ix_(P, P)], np.ones(len(P))); s /= s.sum()
            if s.min() > 1e-12: w[:] = 0; w[P] = s; break
            o = w[P]; a = min(o[i] / (o[i] - s[i]) for i in range(len(P)) if s[i] <= 1e-12); v = o + a * (s - o); k = [i for i in range(len(P)) if v[i] > 1e-12]; P = [P[i] for i in k]; w[:] = 0; w[P] = v[k]
    return w
def ecart(Y, i, D, avant, cst=False):                                # écart entre l'unité i et son jumeau, construit avec les donneurs D sur les dates d'avant ; cst : (8.6)
    y = Y[:, i]; X = Y[:, D]; m = X[avant].mean(axis=0) * cst; k = y[avant].mean() * cst; w = poids(y[avant] - k, X[avant] - m); return w, y - k - (X - m) @ w
rmc = lambda e: math.sqrt(np.mean(e**2))
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")

y = np.array([10., 12, 11]); A = np.array([8., 9, 12]); B = np.array([14., 18, 21]); a, b = (A - y)[:2], (B - y)[:2]; w = -(b @ (a - b)) / ((a - b) @ (a - b))                 # deux donneurs, deux dates avant, une après
sortir("main", dict(poids_a=w, poids_b=1 - w, jumeau=w * A[2] + (1 - w) * B[2], effet=y[2] - w * A[2] - (1 - w) * B[2], double_difference=(11 - 11) - (16.5 - (8 + 9 + 14 + 18) / 4)))

def etude(nom, Y, an, i, t0, faux, sel):                             # effet, essais à blanc dans l'espace et dans le temps, un donneur en moins
    n = Y.shape[1]; D = [j for j in range(n) if j != i]; av = an <= t0; w, e = ecart(Y, i, D, av); f = ecart(Y, i, D, av, True)[1]; R = []
    for k in range(n): q = ecart(Y, k, [j for j in D if j != k], av)[1]; R.append(rmc(q[~av]) / rmc(q[av]))                                                                  # (8.7) et (8.8)
    dd = Y[:, i] - Y[:, D].mean(axis=1); s = [ecart(Y, i, [j for j in D if j != D[k]], av)[1][~av].mean() for k in np.where(w > 0.01)[0]]; z = ecart(Y, i, D, an <= faux)[1]
    sortir(nom, dict(donneurs=len(D), poids_utiles=(w > 1e-9).sum(), erreur_avant=rmc(e[av]), effet_moyen=e[~av].mean(), effet_final=e[-1], effet_constante=f[~av].mean(), final_constante=f[-1], double_difference=dd[~av].mean() - dd[av].mean(), rapport=R[i], rang=sum(r >= R[i] for r in R), p=sum(r >= R[i] for r in R) / n, sans_un_min=min(s), sans_un_max=max(s), faux_essai=z[(an > faux) & av].mean(), faux_essai_final=z[av][-1]))
    for k in sel:
        if w[k] > 1e-9: sortir(nom + "_poids", {str(k + 1): w[k]})
    return e
d = np.genfromtxt("../donnees/tabac.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); etats = list(dict.fromkeys(d["etat"])); an = np.arange(1970, 2001); Y = d["paquets"].reshape(39, 31).T                                        # cigarettes, 39 États américains
e = etude("tabac", Y, an, etats.index("Californie"), 1988, 1980, range(38))
for a in (1989, 1994, 2000): sortir("tabac", {f"ecart_{a}": e[an == a][0]})
d = np.genfromtxt("../donnees/pib_algerie.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); an = np.arange(1970, 1992); G = d["groupe"][::22]; Y = np.log(d["pib"].reshape(33, 22).T)                                                   # PIB par habitant, Algérie et donneurs
e = etude("algerie", Y[:, (G == "algerie") | (G == "grand")], an, 0, 1985, 1979, range(21))
for a in range(1986, 1992): sortir("algerie", {f"ecart_{a}": e[an == a][0]})
etude("large", Y, an, 0, 1985, 1979, range(32)); K = np.abs(Y[15] - Y[15, 0]) < math.log(2)                                         # autres listes : revenu de 1985 entre la moitié et le double
etude("etroite", Y[:, K], an, 0, 1985, 1979, range(K.sum() - 1)); K &= (G == "algerie") | (G == "grand"); etude("stricte", Y[:, K], an, 0, 1985, 1979, range(K.sum() - 1))

J = 20; B = 300                                                      # aucun effet : un facteur commun (8.3), 20 donneurs, 5 dates après
for T0 in (4, 12, 40):
    Q = np.zeros((B, 4))
    for b in range(B):
        m = np.array([1 + 0.5 * normale() for _ in range(J + 1)]); L = 0; Y = np.zeros((T0 + 5, J + 1))
        for t in range(T0 + 5): L += normale(); Y[t] = L * m + [normale() for _ in range(J + 1)]
        av = np.arange(T0 + 5) < T0; D = list(range(1, J + 1)); w, e = ecart(Y, 0, D, av); z = Y[:, 0] - Y[:, 1:].mean(axis=1); z = z - z[av].mean(); Q[b] = [rmc(e[av]), rmc(e[~av]), rmc(z[av]), rmc(z[~av])]
    sortir(f"sim_{T0}", dict(zip(("avant", "apres", "dd_avant", "dd_apres"), Q.mean(axis=0))))
