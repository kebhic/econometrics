# Comptages et commerce, équations (7.1) à (7.10) : Poisson, binomial négatif, haie, excès de zéros, PPML avec effets fixes de pays, simulations, NumPy
import math
import numpy as np

L = lambda z: 1 / (1 + np.exp(-z)); lnL = lambda z: -np.logaddexp(0, -z)
def poisson(y, X):                                                   # Newton sur (7.4) ; rend les coefficients, les écarts-types simples, puis robustes (7.5), et les moyennes
    b = np.zeros(X.shape[1]); b[0] = math.log(y.mean())
    for _ in range(100):
        m = np.exp(X @ b); A = np.linalg.inv((X * m[:, None]).T @ X); pas = A @ X.T @ (y - m); b = b + pas
        if np.abs(pas).max() < 1e-12: break
    m = np.exp(X @ b); A = np.linalg.inv((X * m[:, None]).T @ X); G = X * (y - m)[:, None]; return b, np.sqrt(np.diag(A)), np.sqrt(np.diag(A @ G.T @ G @ A)), m
def sommet(fonction, t, h=1e-4):                                     # maximum par la méthode de Newton ; fonction rend la valeur et le score ; dérivée seconde par différences du score
    k = len(t); courbure = lambda t: np.array([(fonction(t + e)[1] - fonction(t - e)[1]) / (2 * h) for e in np.eye(k) * h]); l, g = fonction(t)
    for _ in range(200):
        H = courbure(t); pas = np.linalg.solve(H + H.T, -2 * g); a = 1.0
        if pas @ g < 0: pas = g / np.abs(g).max() / 5                  # le sommet n'est pas dans cette direction : on suit la pente
        while True:
            u = t + a * pas; m, q = fonction(u)
            if m >= l - 1e-9 or a < 1e-8: break
            a /= 2
        t, l, g = u, m, q
        if np.abs(a * pas).max() < 1e-9: break
    H = courbure(t); return t, np.sqrt(np.diag(np.linalg.inv(-(H + H.T) / 2))), l
def nb(y, X, t):                                                     # logarithme de (7.7) et ses dérivées par rapport à ln mu et à ln alpha ; t : coefficients, puis ln alpha
    m, a = np.exp(X @ t[:-1]), math.exp(t[-1]); r = 1 / a; k = np.arange(int(y.max())); S, T = np.r_[0, np.cumsum(np.log(k + r))], np.r_[0, np.cumsum(1 / (k + r))]; F = np.r_[0, np.cumsum(np.log(k + 1.0))]; i = y.astype(int); c = np.log1p(a * m)
    return S[i] - F[i] - (r + y) * c + y * np.log(a * m), (y - m) / (1 + a * m), -r * T[i] + r * c - (r + y) * a * m / (1 + a * m) + y
def binomial_negatif(y, X):
    def f(t): l, u, v = nb(y, X, t); return l.sum(), np.append(X.T @ u, v.sum())
    return f
def haie(y, X):                                                      # partie positive de (7.8) : binomial négatif sachant y > 0
    def f(t):
        l, u, v = nb(y, X, t); l0, u0, v0 = nb(0 * y, X, t); p = np.exp(l0); q = p / (1 - p); return (l - np.log(1 - p)).sum(), np.append(X.T @ (u + q * u0), (v + q * v0).sum())
    return f
def zeros(y, X):                                                     # excès de zéros (7.9) ; t : logit du groupe « jamais », puis binomial négatif
    k = X.shape[1]; o = y == 0
    def f(t):
        z = X @ t[:k]; l, u, v = nb(y, X, t[k:]); s = np.logaddexp(z, l); w = np.where(o, np.exp(z - s), 0.0)
        return np.where(o, s, l).sum() + lnL(-z).sum(), np.concatenate([X.T @ (w - L(z)), X.T @ ((1 - w) * u), [((1 - w) * v).sum()]])
    return f
def logit(y, X):
    def f(t): z = X @ t; return (y * z + lnL(-z)).sum(), X.T @ (y - L(z))
    return f

R = {}; pres, loin = np.array([16.0, 4, 1]), np.array([6.0, 0, 0]); R["main"] = dict(p0=math.exp(-2), p1=2 * math.exp(-2), nb0=(1 + 0.5 * 2)**(-2.0), log_pres=np.log(pres).mean(), log_loin=math.log(6), pente_log=np.log(pres).mean() - math.log(6), pente_ppml=math.log(pres.mean() / loin.mean()))                        # deux comptages de moyenne 2 ; puis six flux de commerce
g = np.genfromtxt("../donnees/visites.csv", delimiter=",", names=True); noms = ("constante",) + g.dtype.names[1:]; y = g["visites"]; n = len(y); X = np.column_stack([np.ones(n)] + [g[v] for v in noms[1:]])                              # 4 406 personnes de 66 ans et plus, États-Unis
b, e, r, m = poisson(y, X); lnf = np.array([math.lgamma(v + 1) for v in y]); R["visites"] = dict(moyenne=y.mean(), variance=y.var(), zeros=(y == 0).mean(), vrais_poisson=(y * np.log(m) - m - lnf).sum(), zeros_poisson=np.exp(-m).mean(), dispersion=((y - m)**2 / m).sum() / (n - 7))
R["poisson"] = dict(zip(noms, b)); R["simple"] = dict(zip(noms, e)); R["robuste"] = dict(zip(noms, r)); t, e, l = sommet(binomial_negatif(y, X), np.append(b, 0.0)); R["nb"] = dict(zip(noms, t)) | dict(alpha=math.exp(t[-1]), vrais=l, zeros=np.exp(nb(0 * y, X, t)[0]).mean()); R["ecart_nb"] = dict(zip(noms, e))
def change(b, f): return (f(np.exp(X1 @ b)) - f(np.exp(X0 @ b))).mean()
X0, X1 = X.copy(), X.copy(); X0[:, 6], X1[:, 6] = 0, 1; R["assurance"] = dict(poisson=change(b, lambda m: m), nb=change(t[:-1], lambda m: m))                                                                                                  # effet moyen d'une assurance privée, en visites
u, _, l1 = sommet(logit((y > 0) * 1.0, X), np.zeros(7)); i = y > 0; v, e, l2 = sommet(haie(y[i], X[i]), t); R["haie"] = dict(vrais=l1 + l2, alpha=math.exp(v[-1])) | {"passer_" + c: x for c, x in zip(noms, u)} | {"nombre_" + c: x for c, x in zip(noms, v)}
def esp(Z): p0 = np.exp(nb(0 * y, Z, v)[0]); return L(Z @ u), np.exp(Z @ v[:-1]) / (1 - p0)
(p0, c0), (p1, c1) = esp(X0), esp(X1); R["assurance"] |= dict(haie=(p1 * c1 - p0 * c0).mean(), une_visite=(p1 - p0).mean(), nombre=(c1 - c0).mean())
w, e, l3 = sommet(zeros(y, X), np.concatenate([[-1.0, 0, 0, -0.5, 0, 0, -0.5], t])); p = L(X @ w[:7]); R["zinb"] = dict(vrais=l3, jamais=p.mean(), zeros=(p + (1 - p) * np.exp(nb(0 * y, X, w[7:])[0])).mean()) | {"jamais_" + c: x for c, x in zip(noms, w)} | {"nombre_" + c: x for c, x in zip(noms, w[7:])}
for k in range(6): R[f"part_{k}"] = dict(observee=(y == k).mean(), poisson=np.exp(k * np.log(m) - m - math.lgamma(k + 1)).mean(), nb=np.exp(nb(0 * y + k, X, t)[0]).mean())

P = np.genfromtxt("../donnees/pays.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); pays = list(P["pays"]); N = len(pays); d = np.genfromtxt("../donnees/commerce.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); rang = {c: i for i, c in enumerate(pays)}                              # 22 588 flux entre 166 pays, 2006, millions de dollars
o, a = np.array([rang[c] for c in d["origine"]]), np.array([rang[c] for c in d["destination"]]); y = d["flux"].astype(float); V = ("distance", "frontiere", "langue", "accord", "monnaie"); X = np.column_stack([np.log(d["distance"])] + [d[v].astype(float) for v in V[1:]]); paire = np.unique(np.minimum(o, a) * N + np.maximum(o, a), return_inverse=True)[1]
def moindres(X, z, w, o, a):                                         # moindres carrés pondérés avec un effet par exportateur et un par importateur ; rend les pentes, les variables nettes des effets, la prévision
    k, K = X.shape[1], X.shape[1] + 2 * N - 1; D = np.zeros((2 * N - 1, 2 * N - 1)); i, j = o, N + a - 1; s = a > 0; q = np.arange(2 * N - 1); som = lambda v: np.r_[np.bincount(o, v, N), np.bincount(a, v, N)[1:]]          # le premier pays importateur sert de référence
    D[q, q] = som(w); np.add.at(D, (i[s], j[s]), w[s]); np.add.at(D, (j[s], i[s]), w[s]); B = np.column_stack([som(w * v) for v in list(X.T) + [z]]); C = np.linalg.solve(D, B); f = C[:N][o] + np.where(s[:, None], C[N - 1:][a], 0)
    Xn, zn = X - f[:, :k], z - f[:, k]; b = np.linalg.solve((Xn * w[:, None]).T @ Xn, Xn.T @ (w * zn)); return b, Xn, z - zn + Xn @ b
def groupe(Xn, w, r, c): B = np.linalg.inv((Xn * w[:, None]).T @ Xn); S = np.column_stack([np.bincount(c, v * r) for v in Xn.T]); return np.sqrt(np.diag(B @ S.T @ S @ B))                                                                  # écarts-types groupés par paire de pays
def ppml(y, X, o, a):                                                # (7.4) avec des effets fixes : moindres carrés pondérés répétés
    m = (y + y.mean()) / 2; b = np.zeros(X.shape[1])
    for _ in range(200):
        z = np.log(m) + (y - m) / m; c, Xn, f = moindres(X, z, m, o, a); m, fini, b = np.exp(f), np.abs(c - b).max() < 1e-12, c
        if fini: break
    return b, Xn, m
s = y > 0; un = np.ones(s.sum()); b, Xn, f = moindres(X[s], np.log(y[s]), un, o[s], a[s]); e = groupe(Xn, un, np.log(y[s]) - f, paire[s]); R["log"] = dict(zip(V, b)); R["ecart_log"] = dict(zip(V, e)); R["un"] = dict(zip(V, moindres(X, np.log(y + 1), np.ones(len(y)), o, a)[0]))
b, Xn, m = ppml(y, X, o, a); e = groupe(Xn, m, y - m, paire); R["ppml"] = dict(zip(V, b)); R["ecart_ppml"] = dict(zip(V, e)); R["ppml_sans_zeros"] = dict(zip(V, ppml(y[s], X[s], o[s], a[s])[0]))
pib = np.log(P["pib"]); Z = np.column_stack([np.ones(len(y)), X, pib[o], pib[a]]); y1 = y / y.mean(); b, _, r, _ = poisson(y1, Z); R["ppml_pib"] = dict(zip(("constante",) + V + ("pib_origine", "pib_destination"), b))
dz = o == rang["DZA"]; vois = dz & np.isin(d["destination"], ("TUN", "MAR", "LBY")); R["commerce"] = dict(zeros=(y == 0).mean(), zeros_algerie=(y[dz] == 0).mean(), destinations=dz.sum(), total_algerie=y[dz].sum(), prevu_algerie=m[dz].sum(), voisins=y[vois].sum(), voisins_prevu=m[vois].sum(), distance_log=2**R["log"]["distance"] - 1, distance_ppml=2**R["ppml"]["distance"] - 1, accord_log=math.exp(R["log"]["accord"]) - 1, accord_ppml=math.exp(R["ppml"]["accord"]) - 1)
for c in ("ITA", "FRA", "ESP", "DEU", "USA", "CHN"): i = dz & (d["destination"] == c); R["algerie_" + c] = dict(observe=y[i][0], prevu=m[i][0])

d = np.genfromtxt("../donnees/pme_2021.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); y = d["creations"] * 1.0; lp = np.log(d["population"]); X = np.column_stack([np.ones(48), lp - lp.mean(), d["urbanisation"] / 10, d["analphabetisme"] / 10]); b, e, r, m = poisson(y, X); t, h, _ = sommet(binomial_negatif(y, X), np.append(b, -2.0)); noms = ("constante", "population", "urbanisation", "analphabetisme")     # entreprises créées en 2021 dans les 48 wilayas
R["pme"] = dict(moyenne=y.mean(), variance=y.var(), dispersion=((y - m)**2 / m).sum() / 44) | {f"{w.lower().replace(' ', '_')}_{c}": v[list(d["wilaya"]).index(w)] for w in ("Alger", "Bejaia", "Tipaza", "Tizi Ouzou", "Djelfa", "Oran") for c, v in (("observe", y), ("prevu", m))}; R["pme_poisson"] = dict(zip(noms, b)); R["pme_simple"] = dict(zip(noms, e)); R["pme_robuste"] = dict(zip(noms, r)); R["pme_nb"] = dict(zip(noms, t)) | dict(alpha=math.exp(t[-1])); R["pme_ecart_nb"] = dict(zip(noms, h)); R["pme_log"] = dict(zip(noms, np.linalg.lstsq(X, np.log(y), rcond=None)[0]))
d = np.genfromtxt("../donnees/pme.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); R["pme_total"] = {str(a): d["creations"][d["annee"] == a].sum() for a in (2003, 2014, 2019, 2020, 2021, 2022)}

g0 = 20270307
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normale(): return math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01())
F = np.zeros((300, 9))
for i in range(300):                                                 # 300 fois 500 observations ; pente vraie 1 ; erreur de moyenne 1
    x, z = np.array([(normale(), normale()) for _ in range(500)]).T; q = np.exp(x); X = np.column_stack([np.ones(500), x]); res = []
    for v in (np.ones(500), 1 / q): s2 = np.log(1 + v); y = q * np.exp(np.sqrt(s2) * z - s2 / 2); c, _, r, _ = poisson(y, X); res += [np.linalg.solve(X.T @ X, X.T @ np.log(y))[1], c[1], abs(c[1] - 1) < 1.96 * r[1]]                                   # variance proportionnelle au carré de la moyenne, puis à la moyenne
    y = np.zeros(500)                                                # comptage très dispersé : Poisson dont la moyenne est tirée au hasard, alpha = 1
    for j in range(500):
        h = -math.log(u01()) * q[j]; p = math.exp(-h); w = u01(); k = 0; c = p
        while w > c and k < 1000: k += 1; p *= h / k; c += p
        y[j] = k
    c, e, r, _ = poisson(y, X); F[i] = res + [c[1], abs(c[1] - 1) < 1.96 * e[1], abs(c[1] - 1) < 1.96 * r[1]]
R["sim"] = dict(zip(("log_carre", "ppml_carre", "couverture_carre", "log_moyenne", "ppml_moyenne", "couverture_moyenne", "comptage", "couverture_simple", "couverture_robuste"), F.mean(axis=0)))
for nom, t in R.items():
    for c, val in t.items():
        print(f"{nom + '_' + c:<34} {val:.10g}")
