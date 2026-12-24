# Structure d'un panel, équations (1.1) à (1.10) : variance entre pays, entre années, et le reste ; 144 pays, 1990 à 2019, NumPy
import math
import numpy as np

def parts(Y):                                                        # Y : une ligne par individu, une colonne par date ; parts de la variance (1.2) et (1.3)
    m = Y.mean(); a = Y.mean(axis=1); b = Y.mean(axis=0); v = ((Y - m)**2).mean(); return v, ((a - m)**2).mean() / v, ((b - m)**2).mean() / v, ((Y - a[:, None] - b + m)**2).mean() / v

def ecarts(Y, deux=False):                                           # écarts à la moyenne de l'individu, et de la date (1.4)
    W = Y - Y.mean(axis=1, keepdims=True); return W - W.mean(axis=0) if deux else W

pente = lambda A, B: ((A - A.mean()) * (B - B.mean())).sum() / ((A - A.mean())**2).sum()
def pentes(X, Y):                                                    # pentes totale, inter et intra ; poids de l'inter (1.5) et (1.6)
    return dict(total=pente(X, Y), inter=pente(X.mean(axis=1), Y.mean(axis=1)), intra=pente(ecarts(X), ecarts(Y)), poids=parts(X)[1])
deux = lambda X, Y: pente(ecarts(X, True), ecarts(Y, True))          # pente sans les pays ni les années

def composantes(Y):                                                  # corrélation dans un même individu (1.8), statistique F (1.9), observations utiles (1.10)
    N, T = Y.shape; a = Y.mean(axis=1); B = T * ((a - a.mean())**2).sum() / (N - 1); W = (ecarts(Y)**2).sum() / (N * (T - 1)); s = (B - W) / T; r = s / (s + W); return r, B / W, N * T / (1 + (T - 1) * r)

g0 = 20270201
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n):
    return np.array([math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01()) for _ in range(n)])

R = {}; X = np.array([[1.0, 2, 3], [5, 6, 7]]); Y = np.array([[6.0, 5, 4], [10, 9, 8]]); p = pentes(X, Y); q = parts(Y)                 # calcul à la main : deux pays, trois dates
R["main"] = dict(variance=q[0], part=q[1]) | p
d = np.genfromtxt("../donnees/panel.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); codes = list(d["code"][::30]); tab = lambda c: d[c].astype(float).reshape(144, 30)
revenu = np.log(1000 * tab("pib") / tab("population")); population = np.log(tab("population")); prix = np.log(tab("prix")); invest = tab("invest"); S = dict(revenu=revenu, invest=invest, prix=prix)
for nom, Z in S.items():
    v, a, b, c = parts(Z); r, F, u = composantes(Z); R[nom] = dict(sd=math.sqrt(v), inter=a, annee=b, reste=c, rho=r, F=F, utiles=u)
w = tab("population"); w = w / w.sum(); m = (w * revenu).sum(); a = (w * revenu).sum(axis=1) / w.sum(axis=1); R["habitants"] = dict(inter=(w.sum(axis=1) * (a - m)**2).sum() / (w * (revenu - m)**2).sum())   # chaque habitant compte autant
R["pente_population"] = pentes(population, revenu) | dict(deux=deux(population, revenu)); R["pente_prix"] = pentes(revenu, prix) | dict(deux=deux(revenu, prix))    # le signe dépend de la comparaison
k = [i for i, c in enumerate(codes) if c != "VEN"]; R["sans_ven"] = pentes(revenu[k], prix[k]) | dict(deux=deux(revenu[k], prix[k]))
i = codes.index("DZA"); R["algerie"] = dict(debut=math.exp(revenu[i, 0]), fin=math.exp(revenu[i, -1]), moyenne=math.exp(revenu[i].mean()), rang=1 + (revenu.mean(axis=1) > revenu[i].mean() + 1e-9).sum(), sd=revenu[i].std())
R["ecart"] = {f"a{1990 + t}": revenu[:, t].std() for t in (0, 5, 10, 15, 20, 25, 29)}                                                    # les pays se rapprochent-ils ?
for T in (2, 5, 30):                                                 # sans aucun effet individuel, l'inter n'est pas nul (1.7) : 2 000 panels de 50 individus
    a = np.zeros((2000, 2))
    for i in range(2000): Z = normales(50 * T).reshape(50, T); a[i] = parts(Z)[1], composantes(Z)[0]
    R[f"hasard{T}"] = dict(inter=a[:, 0].mean(), theorie=49 / (50 * T - 1), rho=a[:, 1].mean())
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<24} {val:.10g}")
