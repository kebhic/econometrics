# Méthode de Johansen et modèles VECM, équations (6.1) à (6.11) : huit dates à la main, Brent et WTI, demande de monnaie au Danemark, puis pétrole, monnaie et prix en Algérie, et trois simulations, NumPy
import math
import numpy as np

g0 = 20270506
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n): v = np.array([[u01(), u01()] for _ in range((n + 1) // 2)]); a = np.sqrt(-2 * np.log(v[:, 0])); return np.concatenate([a * np.cos(2 * math.pi * v[:, 1]), a * np.sin(2 * math.pi * v[:, 1])])[:n]
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")
def reste(W, Z): return W - Z @ np.linalg.solve(Z.T @ Z, Z.T @ W)
def saison(n, s): return np.array([[(t % s == j) - 1 / s for j in range(s - 1)] for t in range(n)]).reshape(n, s - 1)
def nettoyer(Y, p, cas, s=1):                                        # (6.5) : on retire les variations passées et la saison ; cas 2 : constante dans la corde ; cas 3 : constante libre
    d = np.diff(Y, axis=0); n = len(d); R1 = Y[p:-1]; Z = [d[p - i:n - i] for i in range(1, p + 1)] + [saison(n - p, s)]
    if cas == 2: R1 = np.column_stack([R1, np.ones(n - p)])
    else: Z.append(np.ones((n - p, 1)))
    Z = np.column_stack(Z); return (reste(d[p:], Z), reste(R1, Z), Z) if Z.shape[1] else (d[p:], R1, Z)
def propres(R0, R1):                                                 # (6.6) et (6.7) : valeurs propres et cordes, de la plus nette à la moins nette
    Q, U = np.linalg.qr(R1); A = Q.T @ R0; M = A @ np.linalg.solve(R0.T @ R0, A.T); l, V = np.linalg.eigh((M + M.T) / 2); k = min(R0.shape[1], R1.shape[1]); return l[::-1][:k], np.linalg.solve(U, V)[:, ::-1][:, :k]
def trace(l, T): return -T * np.cumsum(np.log(1 - l)[::-1])[::-1]    # (6.9)
def plus(l, T): return -T * np.log(1 - l)                            # (6.10)
SEUIL = {2: ([9.1645, 20.2618, 35.1928, 54.0790], [9.1645, 15.8921, 22.2996, 28.5881]), 3: ([3.8415, 15.4943, 29.7961, 47.8545], [3.8415, 14.2639, 21.1314, 27.5858])}      # seuils à 5 %, pour 1, 2, 3, 4 promenades restantes : trace, puis plus grande valeur
def rang(l, T, cas):                                                 # premier r que la trace ne rejette pas
    k = len(l); return next((r for r, v in enumerate(trace(l, T)) if v < SEUIL[cas][0][k - r - 1]), k)
def corriger(R0, R1, b, m):                                          # (6.8) : réactions et statistiques t, pour une corde b ; m : nombre de coefficients par équation
    z = R1 @ b; a = R0.T @ z / (z @ z); E = R0 - np.outer(z, a); return a, a / np.sqrt((E**2).sum(axis=0) / (len(z) - m) / (z @ z))
def restreint(R0, R1, H, l): return len(R0) * math.log((1 - propres(R0, R1 @ H)[0][0]) / (1 - l[0]))                         # (6.11) : la corde a-t-elle la forme demandée ?
def ecrire(nom, Y, p, cas, s, j=0, N=0):                             # une étude complète ; la corde est écrite avec 1 pour la série j
    R0, R1, Z = nettoyer(Y, p, cas, s); l, B = propres(R0, R1); T, k = R0.shape; b = B[:, 0] / B[j, 0]; a, t = corriger(R0, R1, b, Z.shape[1] + 1); r = dict(T=T)
    for i in range(k): r[f"valeur{i + 1}"] = l[i]; r[f"trace{i}"] = trace(l, T)[i]; r[f"max{i}"] = plus(l, T)[i]; r[f"seuil{i}"] = SEUIL[cas][0][k - i - 1]
    r["rang"] = rang(l, T, cas); r |= {f"b{i + 1}": b[i] for i in range(len(b))} | {f"a{i + 1}": a[i] for i in range(k)} | {f"t{i + 1}": t[i] for i in range(k)}; r["reste"] = 1 + a @ b[:k]
    if N: r["rejeu"], r["rejeu_seuil"] = rejouer(Y, p, cas, s, r["trace0"], N)
    sortir(nom, r); return R0, R1, l
def rejouer(Y, p, cas, s, t0, N):                                    # histoires fabriquées sans aucune corde, avec les mêmes surprises
    d = np.diff(Y, axis=0); Z = nettoyer(Y, p, cas, s)[2]; k = Y.shape[1]; G = np.linalg.solve(Z.T @ Z, Z.T @ d[p:]); E = d[p:] - Z @ G; E = E - E.mean(axis=0); F = Z[:, k * p:] @ G[k * p:]; n = len(E); L = np.zeros(N)
    for q in range(N):
        D = np.vstack([d[:p], F + E[[int(u01() * n) for _ in range(n)]]])
        for t in range(p, n + p):
            for i in range(1, p + 1): D[t] += D[t - i] @ G[(i - 1) * k:i * k]
        l = propres(*nettoyer(np.vstack([Y[:1], Y[0] + D.cumsum(axis=0)]), p, cas, s)[:2])[0]; L[q] = trace(l, n)[0]
    L.sort(); return (1 + (L >= t0).sum()) / (N + 1), L[math.ceil(0.95 * N) - 1]

R1 = np.array([[1, 1], [1, 1], [1, -1], [1, -1], [-1, 1], [-1, 1], [-1, -1], [-1, -1.0]]); R0 = np.array([[1, 3], [-1, -1], [-1, -2], [-3, 2], [3, 2], [1, -2], [1, -3], [-1, 1.0]])      # huit dates, à la main
l, B = propres(R0, R1); b = B[:, 0] / B[0, 0]; a, t = corriger(R0, R1, b, 1); sortir("main", dict(valeur1=l[0], valeur2=l[1], b2=b[1], a1=a[0], a2=round(a[1], 9) + 0.0, trace0=trace(l, 8)[0], trace1=trace(l, 8)[1], max0=plus(l, 8)[0], un=restreint(R0, R1, np.array([[1], [-0.5]]), l)))

d = np.genfromtxt("../donnees/petroles.csv", delimiter=",", names=True); Y = np.log(np.column_stack([d["brent"], d["wti"]])); an = d["annee"]      # Brent et WTI, par mois
for nom, g in (("tout", an > 0), ("avant", an < 2011), ("depuis", an >= 2011)):
    for p in (1, 4): R0, R1, l = ecrire(f"petroles_{nom}_{p}", Y[g], p, 2, 1); sortir(f"petroles_{nom}_{p}", dict(pente_un=restreint(R0, R1, np.array([[1.0, 0], [-1, 0], [0, 1]]), l)))

d = np.genfromtxt("../donnees/danemark.csv", delimiter=",", names=True); Y = np.column_stack([d[c] for c in ("monnaie", "revenu", "obligations", "depots")])      # Danemark, 1974 à 1987
R0, R1, l = ecrire("danemark", Y, 1, 2, 4, N=499); I5 = np.eye(5); sortir("danemark", dict(revenu_un=restreint(R0, R1, np.column_stack([I5[0] - I5[1], I5[2], I5[3], I5[4]]), l), ecart_taux=restreint(R0, R1, np.column_stack([I5[0] - I5[1], I5[2] - I5[3], I5[4]]), l)))

d = np.genfromtxt("../donnees/algerie_petrole.csv", delimiter=",", names=True); q3 = lambda v: v.reshape(-1, 3); Y = np.log(np.column_stack([q3(d["m2"])[:, 2], q3(d["brent"]).mean(axis=1), q3(d["ipc"]).mean(axis=1)]))      # Algérie, par trimestre
for p in (0, 1, 2, 3, 4): ecrire(f"algerie_{p}", Y, p, 3, 4, N=499)
def aic(Y, p, cas, s): R0, R1, Z = nettoyer(Y, p, cas, s); T, k = R0.shape; E = reste(R0, R1); return math.log(np.linalg.det(E.T @ E / T)) + 2 * k * (k + Z.shape[1]) / T
sortir("algerie", dict(aic=min(range(5), key=lambda p: aic(Y[4 - p:], p, 3, 4))))       # nombre de variations passées choisi par l'AIC, de 0 à 4, sur les mêmes dates
ecrire("algerie_sans_petrole", Y[:, [0, 2]], 1, 3, 4)

for m in (1, 2, 3):                                                  # les seuils, retrouvés avec des promenades sans aucune corde
    L = np.zeros((2000, 4))
    for i in range(2000):
        w = normales(200 * m).reshape(200, m); Y = np.vstack([np.zeros(m), w.cumsum(axis=0)])
        for j, cas in enumerate((2, 3)):
            if cas == 3: Y[:, 0] += 2 * np.arange(201)
            l = propres(*nettoyer(Y, 0, cas)[:2])[0]; L[i, 2 * j] = trace(l, 200)[0]; L[i, 2 * j + 1] = plus(l, 200)[0]
    L.sort(axis=0); sortir(f"seuils_{m}", dict(trace_2=L[1899, 0], max_2=L[1899, 1], trace_3=L[1899, 2], max_3=L[1899, 3]))
for n in (92, 400):                                                  # trois séries, 0, 1 ou 2 vraies cordes : combien en trouve-t-on ?
    for r in (0, 1, 2):
        C = np.zeros((2, 4))
        for _ in range(500):
            e = normales(3 * n).reshape(n, 3); z = e.copy()
            for t in range(1, n): z[t] += z[t - 1] * [1 if r < 2 else 0.7, 1 if r < 1 else 0.7, 1]
            Y = z + np.outer(z[:, 2], [r > 1, r > 0, 0])
            for i, p in enumerate((1, 4)): R0, R1, _z = nettoyer(Y, p, 2); C[i, rang(propres(R0, R1)[0], len(R0), 2)] += 0.2
        for i, p in enumerate((1, 4)): sortir(f"cordes_{n}_{r}_retards{p}", dict(zero=C[i, 0], une=C[i, 1], deux=C[i, 2], trois=C[i, 3]))
