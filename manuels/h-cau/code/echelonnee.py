# Adoption échelonnée, équations (5.1) à (5.9) : deux effets fixes, poids négatifs, décomposition, effets par groupe et par date, imputation, numpy
import math
import numpy as np

g0 = 20270405
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normale(): return math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01())
def melange(v):                                                      # mélange de Fisher et Yates
    v = v.copy(); n = len(v)
    for i in range(n): j = i + int(u01() * (n - i)); v[i], v[j] = v[j], v[i]
    return v
def moins(A): return A - A.mean(axis=1, keepdims=True) - A.mean(axis=0) + A.mean()
JAMAIS = 9999
def traitement(G, t): return (t[None, :] >= G[:, None]) * 1.0
def deux_effets(Y, G, t): D = moins(traitement(G, t)); return (D * Y).sum() / (D * D).sum(), D / (D * D).sum()                          # (5.2) ; et les poids (5.4)
def decomposer(Y, G, t):                                             # poids des comparaisons (5.5) : avec les jamais touchés, avec les pas encore touchés, interdites
    S = sorted(set(G)); D = traitement(G, t); V = (moins(D) ** 2).mean(); n = {g: (G == g).mean() for g in S}; b = {g: (t >= g).mean() for g in S}; w = np.zeros(3); e = np.zeros(3); m = lambda g, q: Y[G == g][:, q].mean()
    def ajouter(j, poids, effet): w[j] += poids; e[j] += poids * effet
    for i, k in enumerate(S):
        for l in S[i + 1:]:
            c = n[k] * n[l] / V; avant = t < k; milieu = (t >= k) & (t < l); apres = t >= l
            if l == JAMAIS: ajouter(0, c * b[k] * (1 - b[k]), m(k, milieu) - m(k, avant) - m(l, milieu) + m(l, avant)); continue
            ajouter(1, c * (b[k] - b[l]) * (1 - b[k]), m(k, milieu) - m(k, avant) - m(l, milieu) + m(l, avant)); ajouter(2, c * (b[k] - b[l]) * b[l], m(l, apres) - m(l, milieu) - m(k, apres) + m(k, milieu))
    return w, e
def par_groupe(Y, G, t):                                             # effet (5.6) pour chaque groupe g et chaque date
    C = G == JAMAIS; r = {}
    for g in sorted(set(G) - {JAMAIS}): b = np.flatnonzero(t < g)[-1]; Z = Y - Y[:, [b]]; r[g] = Z[G == g].mean(axis=0) - Z[C].mean(axis=0)
    return r
def agreger(Y, G, t, choix):                                         # moyenne (5.7) des cases choisies, et écart-type (5.8)
    C = G == JAMAIS; S = [g for g in sorted(set(G) - {JAMAIS}) if choix(g).any()]; N = sum((G == g).sum() * choix(g).sum() for g in S); e = 0.0; v = 0.0; z = np.zeros(C.sum())
    for g in S:
        b = np.flatnonzero(t < g)[-1]; s = (Y - Y[:, [b]])[:, choix(g)].sum(axis=1); T = G == g; a = T.sum() / N; e += a * s[T].mean(); z += a * s[C]
        v = v + a * a * s[T].var(ddof=1) / T.sum() if T.sum() > 1 else math.nan
    return e - z.mean(), math.sqrt(v + z.var(ddof=1) / C.sum())
def imputer(Y, G, t):                                                # (5.9) : on estime les effets fixes sur les cases non touchées, puis on devine y0 dans les autres
    D = traitement(G, t); O = 1 - D; n = O.sum(axis=1); K = len(t); A = np.diag(O.sum(axis=0)) - O.T @ (O / n[:, None]); m = (O * Y).sum(axis=1) / n; c = (O * (Y - m[:, None])).sum(axis=0)
    L = np.zeros(K); L[1:] = np.linalg.solve(A[1:, 1:], c[1:]); a = m - (O @ L) / n; return (D * (Y - a[:, None] - L)).sum() / D.sum()
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")

Y = np.array([[0.0, 2, 8], [0, 0, 2]]); G = np.array([2, 3]); t = np.array([1, 2, 3]); b, w = deux_effets(Y, G, t)                        # deux groupes, trois dates, tous les effets sont positifs
sortir("main", dict(deux_effets=b, permise=(2 - 0) - (0 - 0), interdite=(2 - 0) - (8 - 2), effet_moyen=(2 + 8 + 2) / 3, poids_tot_2=w[0, 1], poids_tot_3=w[0, 2], poids_tard_3=w[1, 2]))

d = np.genfromtxt("../donnees/salaire_minimum.csv", delimiter=",", names=True); Y = d["emploi"].reshape(500, 5); G = d["hausse"].reshape(500, 5)[:, 0].astype(int); G[G == 0] = JAMAIS; t = np.arange(2003, 2008)     # 500 comtés américains, salaire minimum et emploi des jeunes
b, w = deux_effets(Y, G, t); p, e = decomposer(Y, G, t); D = traitement(G, t) == 1; s, q = agreger(Y, G, t, lambda g: t >= g); r = dict(deux_effets=b, part_jamais=100 * p[0], part_pas_encore=100 * p[1], part_interdite=100 * p[2], somme=e.sum(), cases_negatives=(w[D] < 0).sum(), cases=D.sum(), effet=s, ecart_type=q, imputation=imputer(Y, G, t))
sortir("emploi", r)
for k in range(-3, 4): s, q = agreger(Y, G, t, lambda g: t - g == k); sortir("emploi_recul" + str(-k) if k < 0 else "emploi_avance" + str(k), dict(effet=s, ecart_type=q))      # k années après la hausse
r = par_groupe(Y, G, t); sortir("emploi", {f"groupe{g}_{a}": r[g][j] for g in r for j, a in enumerate(t) if a >= g})
A = G != JAMAIS; b, w = deux_effets(Y[A], G[A], t); p, e = decomposer(Y[A], G[A], t); D = traitement(G[A], t) == 1; sortir("sans_jamais", dict(deux_effets=b, part_interdite=100 * p[2], cases_negatives=(w[D] < 0).sum(), cases=D.sum()))     # les mêmes comtés, sans ceux qui n'ont jamais augmenté

L = np.genfromtxt("../donnees/creations.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); M = np.genfromtxt("../donnees/tramways.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); O = {str(a): int(c) for a, c in zip(M["wilaya"], M["ouverture"])}
W = sorted({str(a) for a in L["wilaya"]}); t = np.array([a for a in sorted({int(a) for a in L["annee"]}) if a != 2020]); C = {(str(a), int(c)): float(v) for a, c, v in zip(L["wilaya"], L["annee"], L["creations"])}; Y = np.log(np.array([[C[a, int(c)] for c in t] for a in W])); G = np.array([O[a] if O.get(a, JAMAIS) <= 2022 else JAMAIS for a in W])     # tramways : six wilayas, quatre dates d'ouverture
def moyenne(G): R = par_groupe(Y, G, t); return sum((G == g).sum() * R[g][t >= g].sum() for g in R) / sum((G == g).sum() * (t >= g).sum() for g in R)
b, w = deux_effets(Y, G, t); p, e = decomposer(Y, G, t); s = moyenne(G); B = 2000; c = np.zeros(2)
for _ in range(B): H = melange(G); c += [abs(deux_effets(Y, H, t)[0]) >= abs(b) - 1e-9, abs(moyenne(H)) >= abs(s) - 1e-9]
sortir("tramway", dict(deux_effets=b, part_interdite=100 * p[2], effet=s, imputation=imputer(Y, G, t), p_deux_effets=c[0] / B, p_effet=c[1] / B)); R = par_groupe(Y, G, t); sortir("tramway", {f"groupe{g}": R[g][t >= g].mean() for g in R}); sortir("tramway", {f"alger_{a}": R[2011][j] for j, a in enumerate(t) if a <= 2014})

t = np.arange(1, 11); G = np.array([4] * 15 + [7] * 15 + [JAMAIS] * 10); D = traitement(G, t)                                             # simulation : 40 régions, 10 dates ; effet constant, puis effet qui grandit
for nom, E in (("constant", 2.0 * D), ("croissant", D * (t[None, :] - G[:, None] + 1.0))):
    F = []
    for _ in range(300): a = np.array([normale() for _ in range(40)]); l = np.array([normale() for _ in range(10)]); Y = a[:, None] + l + E + np.array([[normale() for _ in range(10)] for _ in range(40)]); F.append([deux_effets(Y, G, t)[0], moyenne(G), imputer(Y, G, t)])
    F = np.array(F); sortir(nom, dict(vrai=E.sum() / D.sum(), deux_effets=F[:, 0].mean(), effet=F[:, 1].mean(), imputation=F[:, 2].mean(), deux_effets_dispersion=F[:, 0].std(), effet_dispersion=F[:, 1].std(), imputation_dispersion=F[:, 2].std()))
