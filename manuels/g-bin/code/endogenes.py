# Endogénéité et réponses multivariées, équations (8.1) à (8.9) : fonction de contrôle, probit bivarié, probit bivarié récursif, simulations, NumPy
import math
import numpy as np

PHI = np.vectorize(lambda z: 0.5 * math.erfc(-z / math.sqrt(2)), otypes=[float]); phi = lambda z: np.exp(-z * z / 2) / math.sqrt(2 * math.pi)
def legendre(n):                                                     # points et poids de Gauss et Legendre sur (0, 1)
    x, w = [], []
    for i in range(1, n + 1):
        z = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(50):
            a, b = 1.0, 0.0
            for j in range(1, n + 1): a, b = ((2 * j - 1) * z * a - (j - 1) * b) / j, a
            d = n * (z * a - b) / (z * z - 1); z -= a / d
        x.append((1 - z) / 2); w.append(1 / ((1 - z * z) * d * d))
    return np.array(x), np.array(w)
XG, WG = legendre(24)
def phi2(a, b, r): return np.exp(-(a * a + b * b - 2 * r * a * b) / (2 * (1 - r * r))) / (2 * math.pi * np.sqrt(1 - r * r))
def PHI2(a, b, r):                                                   # probabilité (8.5) : loi normale à deux dimensions, intégrale de la proposition 2
    t = np.arcsin(r); s = PHI(a) * PHI(b)
    for x, w in zip(XG, WG): s = s + w * t / (2 * math.pi) * np.exp(-(a * a + b * b - 2 * a * b * np.sin(x * t)) / (2 * np.cos(x * t)**2))
    return s
def sommet(fonction, t, h=1e-4):                                     # maximum par la méthode de Newton ; dérivée seconde par différences du score
    k = len(t); courbure = lambda t: np.array([(fonction(t + e)[1] - fonction(t - e)[1]) / (2 * h) for e in np.eye(k) * h]); l, g = fonction(t)
    for _ in range(100):
        H = courbure(t); pas = np.linalg.solve(H + H.T, -2 * g); a = 1.0
        if pas @ g < 0: pas = g / np.abs(g).max() / 5                  # le sommet n'est pas dans cette direction : on suit la pente
        while True:
            u = t + a * pas; m, q = fonction(u)
            if m >= l - 1e-9 * (1 + abs(l) * 1e-4) or a < 1e-8: break
            a /= 2
        t, l, g = u, m, q
        if np.abs(a * pas).max() < 1e-9: break
    H = courbure(t); return t, np.linalg.inv(-(H + H.T) / 2), l
def probit(y, X, p=1.0):                                             # p : nombre de personnes par ligne
    s = 2 * y - 1
    def f(t): v = s * (X @ t); F = np.maximum(PHI(v), 1e-300); return (p * np.log(F)).sum(), X.T @ (p * s * phi(v) / F)
    return sommet(f, np.zeros(X.shape[1]))
def deux(y, d, X, Z, p=1.0, r0=0.0, fixe=False):                     # probit bivarié (8.5) ; X contient d si le modèle est récursif (8.7) ; dernier paramètre : corrélation
    k, s, q = X.shape[1], 2 * y - 1, 2 * d - 1
    def f(t):
        r = t[-1]
        if abs(r) > 0.995: return -np.inf, np.zeros(len(t))
        a, b, c = s * (X @ t[:k]), q * (Z @ t[k:-1]), s * q * r; P = np.maximum(PHI2(a, b, c), 1e-300); e = np.sqrt(1 - r * r)
        return (p * np.log(P)).sum(), np.r_[X.T @ (p * s * phi(a) * PHI((b - c * a) / e) / P), Z.T @ (p * q * phi(b) * PHI((a - c * b) / e) / P), (p * s * q * phi2(a, b, c) / P).sum()]
    return sommet(f, np.r_[probit(y, X, p)[0], probit(d, Z, p)[0], r0])
def mc(y, X, Z, p=1.0):                                              # doubles moindres carrés, écarts-types robustes ; Z = X : moindres carrés
    p = p * np.ones(len(y)); W = X if Z is X else Z @ np.linalg.solve(Z.T @ (p[:, None] * Z), Z.T @ (p[:, None] * X)); A = np.linalg.inv(W.T @ (p[:, None] * W)); b = A @ (W.T @ (p * y)); e = y - X @ b
    return b, np.sqrt(np.diag(A @ ((W * (p * e**2)[:, None]).T @ W) @ A))
moyenne = lambda v, p: (v * p).sum() / p.sum()
def effet(t, V, X, j, p=1.0):                                        # effet moyen (8.8) de la colonne j, de 0 à 1, en points, et son écart-type
    p = p * np.ones(len(X)); X1, X0 = X.copy(), X.copy(); X1[:, j], X0[:, j] = 1, 0; k = X.shape[1]; a, b = X1 @ t[:k], X0 @ t[:k]; h = np.zeros(len(t)); h[:k] = [moyenne(phi(a) * X1[:, i] - phi(b) * X0[:, i], p) for i in range(k)]
    return 100 * moyenne(PHI(a) - PHI(b), p), 100 * math.sqrt(h @ V @ h)

R = {}; un = lambda a, b, r: float(PHI2(np.array([a]), np.array([b]), r)[0]); R["main"] = dict(demi=un(0, 0, 0.5), moins=un(0, 0, -0.5), fort=un(0, 0, 0.9), exact=0.25 + math.asin(0.5) / (2 * math.pi), si_oui=2 * un(0, 0, 0.5), echelle=1 / math.sqrt(1 - 0.6**2))
d = np.genfromtxt("../donnees/couples.csv", delimiter=",", names=True); W = np.column_stack([np.ones(len(d)), d["jeunes_enfants"], d["grands_enfants"], d["age"], d["etudes"], d["experience"], d["experience"]**2 / 100])                    # 753 couples : le revenu du reste du ménage est-il une cause choisie ?
y, r = d["activite"], d["revenu"]; Z = np.column_stack([W, d["etudes_mari"]]); g, s = mc(r, Z, Z); v = r - Z @ g; X = np.column_stack([W, r]); t, V, l = probit(y, X); C = np.column_stack([X, v]); c, U, m = probit(y, C); e = np.sqrt(np.diag(U)); sv = math.sqrt((v**2).mean()); a = c / math.sqrt(1 + (c[8] * sv)**2)
R["mari"] = dict(premiere=g[7], ecart_premiere=s[7], F=(g[7] / s[7])**2); R["revenu"] = dict(probit=t[7], ecart=math.sqrt(V[7, 7]), controle=c[7], ecart_controle=e[7], residu=c[8], ecart_residu=e[8], z=c[8] / e[8], rho=c[8] * sv / math.sqrt(1 + (c[8] * sv)**2), echelle=a[7])
R["revenu"] |= dict(points=100 * phi(X @ t).mean() * t[7], points_controle=100 * phi(C @ c).mean() * c[7]); b2, s2 = mc(y, X, Z); b1, s1 = mc(y, X, X); R["revenu"] |= dict(droite=100 * b1[7], ecart_droite=100 * s1[7], dmc=100 * b2[7], ecart_dmc=100 * s2[7])

d = np.genfromtxt("../donnees/visites.csv", delimiter=",", names=True); y, q = (d["visites"] > 0) * 1.0, d["assurance"]; X = np.column_stack([np.ones(len(d)), d["sante_mauvaise"], d["sante_excellente"], d["maladies"], d["homme"], d["etudes"]]); noms = ("constante", "sante_mauvaise", "sante_excellente", "maladies", "homme", "etudes")       # deux réponses : une visite au moins, une assurance ; 4 406 personnes
a, _, la = probit(y, X); b, _, lb = probit(q, X); t, V, l = deux(y, q, X, X); e = np.sqrt(np.diag(V)); R["visite"] = dict(zip(noms, t[:6])); R["ecart_visite"] = dict(zip(noms, e[:6])); R["assurance"] = dict(zip(noms, t[6:12])); R["ecart_assurance"] = dict(zip(noms, e[6:12]))
P = PHI2(X @ t[:6], X @ t[6:12], t[12]); A, B = PHI(X @ t[:6]), PHI(X @ t[6:12]); R["ensemble"] = dict(rho=t[12], ecart=e[12], vrais=l, vrais_separes=la + lb, LR=2 * (l - la - lb), les_deux=100 * (y * q).mean(), prevu=100 * P.mean(), independant=100 * (A * B).mean(), visite_si_assure=100 * P.mean() / B.mean(), visite_sinon=100 * (A - P).mean() / (1 - B.mean()))
Xq = np.column_stack([X, q]); a, U, la = probit(y, Xq); R["sans_instrument"] = dict(zip(("probit", "ecart_probit"), effet(a, U, Xq, 6)))
t, V, l = deux(y, q, Xq, X, 1.0, 0.3); m, s = effet(t, V, Xq, 6); R["sans_instrument"] |= dict(bivarie=m, ecart_bivarie=s, rho=t[-1], ecart_rho=math.sqrt(V[-1, -1]))

d = np.genfromtxt("../donnees/meres.csv", delimiter=",", names=True); p, y, q = d["meres"], d["travail"], d["troisieme"]; z = (d["garcon1"] == d["garcon2"]) * 1.0; W = np.column_stack([np.ones(len(d)), (d["age"] - 30) / 10, ((d["age"] - 30) / 10)**2, d["garcon1"], d["garcon2"]]); X, Z = np.column_stack([W, q]), np.column_stack([W, z])       # 254 654 mères : un troisième enfant et le travail
R["meres"] = dict(travail=100 * moyenne(y, p), troisieme=100 * moyenne(q, p), travail_deux=100 * moyenne(y, p * (1 - q)), travail_trois=100 * moyenne(y, p * q)) | {f"{n}_{c}": 100 * moyenne(u, p * (z == k)) for n, u in (("travail", y), ("troisieme", q)) for k, c in ((1, "meme"), (0, "mixte"))}
R["meres"]["wald"] = 100 * (R["meres"]["travail_meme"] - R["meres"]["travail_mixte"]) / (R["meres"]["troisieme_meme"] - R["meres"]["troisieme_mixte"])
b, s = mc(y, X, X, p); R["enfant"] = dict(droite=100 * b[5], ecart_droite=100 * s[5]); b, s = mc(y, X, Z, p); R["enfant"] |= dict(dmc=100 * b[5], ecart_dmc=100 * s[5]); a, U, la = probit(y, X, p); lb = probit(q, Z, p)[2]; m, s = effet(a, U, X, 5, p); R["enfant"] |= dict(probit=m, ecart_probit=s)
t, V, l = deux(y, q, X, Z, p); m, s = effet(t, V, X, 5, p); R["enfant"] |= dict(bivarie=m, ecart_bivarie=s, coefficient=t[5], rho=t[-1], ecart_rho=math.sqrt(V[-1, -1]), LR=2 * (l - la - lb), instrument=t[11], ecart_instrument=math.sqrt(V[11, 11]))
def local(t):                                                        # effet du modèle pour les conformes : v entre les deux seuils
    Z1, Z0 = Z.copy(), Z.copy(); Z1[:, 5], Z0[:, 5] = 1, 0; a, b = Z1 @ t[6:12], Z0 @ t[6:12]; X1, X0 = X.copy(), X.copy(); X1[:, 5], X0[:, 5] = 1, 0; r = t[-1]; f = lambda M: PHI2(M @ t[:6], a, r) - PHI2(M @ t[:6], b, r); return 100 * moyenne(f(X1) - f(X0), p) / moyenne(PHI(a) - PHI(b), p)
def traites(t): X0 = X.copy(); X0[:, 5] = 0; X1 = X0.copy(); X1[:, 5] = 1; c = Z @ t[6:12]; return 100 * moyenne(PHI2(X1 @ t[:6], c, t[-1]) - PHI2(X0 @ t[:6], c, t[-1]), p) / moyenne(PHI(c), p)
R["enfant"] |= dict(conformes=local(t), traites=traites(t)); t, V, l = deux(y, q, X, W, p, 0.1); m, s = effet(t, V, X, 5, p); R["enfant"] |= dict(sans=m, ecart_sans=s, rho_sans=t[-1], ecart_rho_sans=math.sqrt(V[-1, -1]))

g0 = 20270308
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normale(): return math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01())
for cas in ("normale", "tordue"):                                    # 100 fois 1 000 personnes ; effet choisi, corrélation 0,5 ; erreurs normales, puis de forme tordue
    F = []
    for _ in range(100):
        N = np.array([[normale() for _ in range(4)] for _ in range(1000)]); c = N[:, 0] if cas == "normale" else (N[:, 0]**2 - 1) / math.sqrt(2); u, v = math.sqrt(0.5) * (c + N[:, 1]), math.sqrt(0.5) * (c + N[:, 2]); z = (np.arange(1000) % 2) * 1.0; x = N[:, 3]; un1 = np.ones(1000)
        q = (-0.5 + z + 0.5 * x + v > 0) * 1.0; m1, m0 = -0.5 + 0.5 * x + u > 0, 0.5 * x + u > 0; y = np.where(q == 1, m1, m0) * 1.0; vrai = 100 * (m1 * 1.0 - m0).mean(); i = (-0.5 + 0.5 * x + v <= 0) & (0.5 + 0.5 * x + v > 0); conf = 100 * (m1 * 1.0 - m0)[i].mean(); X, Z, W = np.column_stack([un1, x, q]), np.column_stack([un1, x, z]), np.column_stack([un1, x])
        a, U, _ = probit(y, X); t, V, _ = deux(y, q, X, Z); w = deux(y, q, X, W)[0]; e1, e2, e3 = [effet(k, 0 * V[:len(k), :len(k)], X, 2)[0] for k in (a, t, w)]; F.append([vrai, conf, e1, 100 * mc(y, X, Z)[0][2], e2, e3, e2**2, e3**2, t[-1], w[-1], e3 > 0])
    F = np.array(F).mean(axis=0); R["sim_" + cas] = dict(zip(("vrai", "conformes", "probit", "dmc", "bivarie", "sans"), F[:6])) | dict(dispersion=math.sqrt(F[6] - F[4]**2), dispersion_sans=math.sqrt(F[7] - F[5]**2), rho=F[8], rho_sans=F[9], sans_positif=F[10])
for nom, t in R.items():
    for c, val in t.items(): print(f"{nom + '_' + c:<34} {val:.10g}")
