# Inférence en panel, équations (6.1) à (6.9) : grappes par individu, par date, à deux dimensions, Driscoll et Kraay, placebos, NumPy
import math
import numpy as np

def intra(Z):                                                        # retire la moyenne de l'individu
    return Z - Z.mean(axis=1, keepdims=True)
def double(Z):                                                       # retire aussi la moyenne de la date
    return intra(Z) - intra(Z).mean(axis=0)

def ecarts_types(Y, X, ddl):                                         # Y et X déjà transformés ; une variable ; ddl : degrés de liberté de la formule classique
    N, T = Y.shape; S = (X**2).sum(); b = (X * Y).sum() / S; e = Y - b * X; s = X * e; q = s.sum(axis=0); L = math.floor(4 * (T / 100)**(2 / 9))
    V0 = (s**2).sum(); VI = N / (N - 1) * (s.sum(axis=1)**2).sum(); VT = T / (T - 1) * (q**2).sum(); V2 = max(VI + VT - V0, VI, VT)                                     # (6.2), (6.3), (6.4)
    VK = q @ q + 2 * sum((1 - l / (L + 1)) * (q[l:] @ q[:-l]) for l in range(1, L + 1))                                                                                   # (6.6)
    return dict(b=b, classique=math.sqrt((e**2).sum() / ddl / S), pays=math.sqrt(VI) / S, annee=math.sqrt(VT) / S, deux=math.sqrt(V2) / S, DK=math.sqrt(max(VK, 0)) / S), e

def dependance(E):                                                   # corrélation moyenne des résidus entre deux individus, et test CD (6.7)
    N, T = E.shape; r = np.corrcoef(E)[np.triu_indices(N, 1)].mean(); return r, math.sqrt(T * N * (N - 1) / 2) * r

g0 = 20270206
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n):
    return np.array([math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01()) for _ in range(n)])
def series(n, T, phi):                                               # n séries de T dates, variance 1, liées à la date précédente par phi
    Z = normales(n * T).reshape(n, T)
    for t in range(1, T): Z[:, t] = phi * Z[:, t - 1] + math.sqrt(1 - phi * phi) * Z[:, t]
    return Z

R = {}; X = np.array([[1.0, 2, 3]] * 3); Y = np.array([[6.0, 13, 11], [1, 8, 6], [17, 24, 19]]); m, e = ecarts_types(intra(Y), intra(X), 5); s = intra(X) * e                 # calcul à la main : trois pays, trois années, même x pour tous
v = Y.mean(axis=0); c = np.array([-1.0, 0, 1]); b = c @ v / 2; r = v - v.mean() - b * c; R["main"] = {k: m[k] for k in ("b", "classique", "pays", "annee", "deux")} | dict(croise=math.sqrt(9 + 75 - (s**2).sum()) / 6, b_moyennes=b, se_moyennes=math.sqrt(r @ r / 2))
d = np.genfromtxt("../donnees/panel.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); tab = lambda c: d[c].astype(float).reshape(144, 30); g = d["code"][::30] != "VEN"          # sans le Venezuela (chapitre 2)
y = np.log(tab("pib_vol") / tab("emploi"))[g]; k = np.log(tab("capital_vol") / tab("emploi"))[g]; N, T = y.shape; dy = y[:, 1:] - y[:, :-1]; dk = k[:, 1:] - k[:, :-1]
R["niveau"], e = ecarts_types(double(y), double(k), (N - 1) * (T - 1) - 1); R["niveau"]["r1"] = np.corrcoef(e[:, 1:].ravel(), e[:, :-1].ravel())[0, 1]                       # r1 : corrélation des résidus d'une année à la suivante
_, e = ecarts_types(intra(y), intra(k), 1); r, cd = dependance(e); R["niveau"] |= dict(rho=r, CD=cd)
R["croissance"], e = ecarts_types(double(dy), double(dk), (N - 1) * (T - 2) - 1); R["croissance"]["r1"] = np.corrcoef(e[:, 1:].ravel(), e[:, :-1].ravel())[0, 1]
_, e = ecarts_types(intra(dy), intra(dk), 1); r, cd = dependance(e); R["croissance"] |= dict(rho=r, CD=cd)
c = np.zeros((N, 29)); c[:, 2009 - 1991] = 1; R["crise"], _ = ecarts_types(intra(dy), intra(c), N * 28 - 1); m = dy.mean(axis=0); ecart = (m - m.mean()) * 29 / 28             # indicatrice de 2009, puis écart de chaque année aux autres (6.9)
R["crise"] |= dict(annees=(np.abs(ecart) >= abs(ecart[18]) - 1e-12).sum(), p=np.mean(np.abs(ecart) >= abs(ecart[18]) - 1e-12))

cles = ("classique", "pays", "annee", "deux", "DK")
for nom, Y in (("niveau", intra(y)), ("croissance", intra(dy))):     # 1 000 variables tirées au hasard, les mêmes pour tous les pays : aucune n'a de vrai effet
    for phi, suf in ((0.0, "bruit"), (0.8, "lente")):
        T = Y.shape[1]; seuils = (1.96, 1.977, 2.045, 2.045, 2.045); D = np.zeros((1000, 5))
        for i in range(1000):
            m, _ = ecarts_types(Y, intra(np.repeat(series(1, T, phi), N, axis=0)), N * (T - 1) - 1); D[i] = [abs(m["b"]) > c * m[q] for q, c in zip(cles, seuils)]
        R[f"placebo_{nom}_{suf}"] = dict(zip(cles, D.mean(axis=0)))
def panel(N, T, phi, c):                                             # x et erreur : partie propre, persistante (phi), et choc commun de variance c ; vraie pente nulle
    return [math.sqrt(1 - c) * series(N, T, phi) + math.sqrt(c) * normales(T) for _ in range(2)]
for nom, N, T, phi, c, q1, q2 in (("lent", 40, 20, 0.8, 0.0, 2.0227, 2.0930), ("commun", 40, 20, 0.0, 0.3, 2.0227, 2.0930), ("les_deux", 40, 20, 0.8, 0.3, 2.0227, 2.0930), ("petit", 10, 10, 0.8, 0.3, 2.2622, 2.2622)):
    D = np.zeros((1000, 5))                                          # 1 000 panels par cas ; seuils de Student à N - 1, T - 1 et min(N, T) - 1 degrés de liberté (6.5)
    for i in range(1000):
        X, U = panel(N, T, phi, c); m, _ = ecarts_types(intra(U), intra(X), N * (T - 1) - 1); D[i] = [abs(m["b"]) > z * m[q] for q, z in zip(cles, (1.96, q1, q2, max(q1, q2), q2))]
    R["sim_" + nom] = dict(zip(cles, D.mean(axis=0)))
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<28} {val:.10g}")
