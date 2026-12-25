# Effets aléatoires, équations (4.1) à (4.12) : production, capital et éducation, 143 pays, 1990 à 2019, NumPy
import math
import numpy as np

def lignes(Z):                                                       # moyenne de chaque individu
    return Z.mean(axis=1)
def intra(Z):                                                        # écarts à cette moyenne
    return Z - Z.mean(axis=1, keepdims=True)
def mco(Z, y):                                                       # moindres carrés : coefficients, résidus et (Z'Z)^-1
    A = np.linalg.inv(Z.T @ Z); b = A @ (Z.T @ y); return b, y - Z @ b, A

def composantes(Y, X, F=()):                                         # variances estimées (4.8) ; X : variables qui bougent, F : variables fixes dans le temps
    N, T = Y.shape; bw, e, _ = mco(np.column_stack([intra(x).ravel() for x in X]), intra(Y).ravel()); su = e @ e / (N * (T - 1) - len(X))
    V = list(X) + list(F); bb, e, _ = mco(np.column_stack([np.ones(N)] + [lignes(v) for v in V]), lignes(Y)); s1 = max(T * (e @ e) / (N - len(V) - 1), su)
    return su, s1, bw, bb

def aleatoire(Y, X, F=()):                                           # on retire une partie lambda de la moyenne (4.4), puis moindres carrés (4.6)
    N, T = Y.shape; su, s1, bw, bb = composantes(Y, X, F); lam = 1 - math.sqrt(su / s1); q = lambda Z: (Z - lam * Z.mean(axis=1, keepdims=True)).ravel()
    Z = np.column_stack([q(np.ones((N, T)))] + [q(v) for v in list(X) + list(F)]); b, e, A = mco(Z, q(Y)); n, p = Z.shape; S = (Z * e[:, None]).reshape(N, T, p).sum(axis=1)
    G = N / (N - 1) * (n - 1) / (n - p) * A @ (S.T @ S) @ A; return dict(b=b, s=np.sqrt(su * np.diag(A)), g=np.sqrt(np.diag(G)), lam=lam, su=su, sa=(s1 - su) / T, s1=s1, intra=bw, inter=bb)

def poids(X, m):                                                     # poids de la comparaison entre individus dans la pente (4.7)
    B = X.shape[1] * ((lignes(X) - X.mean())**2).sum() * m["su"] / m["s1"]; return B / (B + (intra(X)**2).sum())

g0 = 20270204
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n):
    return np.array([math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01()) for _ in range(n)])

R = {}; X = np.array([[1.0, 3], [3, 5], [5, 7]]); Y = np.array([[3.0, 7], [5, 5], [7, 9]]); m = aleatoire(Y, [X])                                                      # calcul à la main : trois individus, deux dates
r = lignes(Y) - m["b"][0] - m["b"][1] * lignes(X); a = 2 * m["sa"] / m["s1"] * r                                                                                         # effets prédits (4.10)
R["main"] = dict(intra=m["intra"][0], inter=m["inter"][1], su=m["su"], s1=m["s1"], sa=m["sa"], lam=m["lam"], b=m["b"][1], se=m["s"][1], poids=poids(X, m), mu=m["b"][0], a_A=a[0], a_B=a[1], a_C=a[2])
d = np.genfromtxt("../donnees/panel.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); tab = lambda c: d[c].astype(float).reshape(144, 30); codes = d["code"][::30]
continent = dict(zip(*[np.genfromtxt("../donnees/pays.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")[c] for c in ("code", "continent")])); g = codes != "VEN"                    # sans le Venezuela (chapitre 2)
y = np.log(tab("pib_vol") / tab("emploi"))[g]; k = np.log(tab("capital_vol") / tab("emploi"))[g]; h = np.log(tab("capital_humain"))[g]; N, T = y.shape; af = np.array([[continent[c] == "Afrique"] * T for c in codes[g]]) * 1.0
sans = lambda Z: Z - Z.mean(axis=0)                                  # retire ce qui est commun à l'année
for nom, X, F in (("k", [k], []), ("kh", [k, h], []), ("afrique", [k], [af])):
    for f, suf in ((lambda Z: Z, ""), (sans, "_an")):
        m = aleatoire(f(y), [f(v) for v in X], [f(v) for v in F]); R[nom + suf] = dict(lam=m["lam"], b_k=m["b"][1], g_k=m["g"][1])
        if nom == "k": R[nom + suf] |= dict(intra=m["intra"][0], inter=m["inter"][1], poids=poids(f(k), m), su=m["su"], sa=m["sa"], s_k=m["s"][1])
        if nom == "kh": R[nom + suf] |= dict(b_h=m["b"][2], g_h=m["g"][2], intra_h=m["intra"][1], inter_h=m["inter"][2])
        if nom == "afrique": R[nom + suf] |= dict(b=m["b"][2], g=m["g"][2], inter=m["inter"][2])
for t in (2, 5, 10): m = aleatoire(y[:, :t], [k[:, :t]]); R[f"T{t}"] = dict(lam=m["lam"], b=m["b"][1], intra=m["intra"][0], inter=m["inter"][1], poids=poids(k[:, :t], m))    # les t premières années seulement
p = np.log(tab("population")); m = aleatoire(np.log(tab("pib") / tab("population")), [p]); R["population"] = dict(lam=m["lam"], b=m["b"][1], g=m["g"][1], intra=m["intra"][0], inter=m["inter"][1], poids=poids(p, m))    # 144 pays, comme au chapitre 1

N, T = 50, 3; ecran = lambda: normales(N * T).reshape(N, T)          # 1 000 panels : 50 individus, 3 dates, vraie pente nulle ; x : 80 % de variance entre individus
for nom, c in (("libre", 0.0), ("lie", 0.5)):                        # effet individuel sans lien avec x, puis lié à x (4.11)
    D = np.zeros((1000, 5))
    for i in range(1000):
        z = normales(N); a = c * z + math.sqrt(1 - c * c) * normales(N); X = math.sqrt(0.8) * z[:, None] + math.sqrt(0.2) * ecran(); Y = a[:, None] + ecran(); m = aleatoire(Y, [X])
        D[i] = mco(np.column_stack([np.ones(N * T), X.ravel()]), Y.ravel())[0][1], m["intra"][0], m["b"][1], abs(m["b"][1] / m["s"][1]) > 1.976, abs(m["b"][1] / m["g"][1]) > 2.0096
    R["sim_" + nom] = dict(empile=D[:, 0].mean(), fixe=D[:, 1].mean(), alea=D[:, 2].mean(), sd_empile=D[:, 0].std(ddof=1), sd_fixe=D[:, 1].std(ddof=1), sd_alea=D[:, 2].std(ddof=1), rejet=D[:, 3].mean(), rejet_g=D[:, 4].mean())
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<24} {val:.10g}")
