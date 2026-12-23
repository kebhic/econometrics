# Sélection de modèles et inférence après sélection, équations (8.1) à (8.9), NumPy
import csv
import numpy as np

with open("../donnees/croissance.csv", encoding="utf-8") as fichier:
    d = np.array(list(csv.reader(fichier))[1:], float)
y, x, W = d[:, 0], d[:, 1], d[:, 2:]; n, p = W.shape

def pval(t, nu):                                               # p-valeur de Student : aire, méthode de Simpson
    w = np.r_[1, np.tile([4, 2], 199), 4, 1]
    aire = lambda a, b: w @ np.cos(a + (b - a) * np.arange(401) / 400)**(nu - 1) * (b - a) / 1200
    return aire(np.arctan(abs(t) / np.sqrt(nu)), np.pi / 2) / aire(0, np.pi / 2)

def mco(y, X):                                                 # variables centrées et réduites ; rend les pentes seulement
    X = X.reshape(len(y), -1); s = X.std(0, ddof=1); X = np.column_stack([np.ones(len(y)), (X - X.mean(0)) / s])
    A = np.linalg.inv(X.T @ X); b = A @ X.T @ y; e = y - X @ b; h = ((X @ A) * X).sum(1); nu = len(y) - X.shape[1]
    hc3 = np.sqrt((((X @ A) * (e / (1 - h))[:, None])**2).sum(0))
    return b[1:] / s, e, np.sqrt(e @ e / nu * np.diag(A))[1:] / s, hc3[1:] / s, nu

def pas(y, W, garde=None):                                     # sélection pas à pas par le BIC (8.1)
    n = len(y); r = y - y.mean(); Q = W - W.mean(0); q0 = (Q**2).sum(0); S = []
    if garde is not None:
        g = garde - garde.mean(); g = g / np.sqrt(g @ g); r = r - g * (g @ r); Q = Q - np.outer(g, g @ Q)
    while True:
        q = (Q**2).sum(0); ok = q > 1e-8 * q0; gain = np.where(ok, (Q.T @ r)**2 / np.where(ok, q, 1), 0); gain[S] = 0; j = int(gain.argmax())
        if n * np.log((r @ r - gain[j]) / (r @ r)) + np.log(n) >= 0: return S
        S.append(j); g = Q[:, j] / np.sqrt(q[j]); r = r - g * (g @ r); Q = Q - np.outer(g, g @ Q)

def lasso(v, lam):                                             # (8.6), une variable à la fois
    Z = W - W.mean(0); Z = Z / np.sqrt((Z**2).mean(0)); r = v - v.mean(); b = np.zeros(p)
    while True:
        m = 0
        for j in range(p):
            a = b[j] + Z[:, j] @ r / n; s = np.sign(a) * max(abs(a) - lam, 0); r = r - Z[:, j] * (s - b[j])
            m = max(m, abs(s - b[j])); b[j] = s
        if m < 1e-13 * v.std(ddof=1): return list(np.flatnonzero(b))

def choisir(v):                                                # pénalité (8.8), quantile normal d'ordre 1 - 0,1 / (2 p ln n)
    s = v.std(ddof=1)
    for _ in range(15):
        S = lasso(v, 1.1 * s * 3.5603321257028259 / np.sqrt(n)); e = mco(v, W[:, S])[1] if S else v - v.mean()
        s1 = np.sqrt(e @ e / (n - len(S) - 1))
        if abs(s1 - s) < 1e-12: break
        s = s1
    return S

def effet(S):
    m = mco(y, np.column_stack([x, W[:, S]])); return m[0][0], m[3][0]

Sy, Sx, B = choisir(y), choisir(x), pas(y, W, x); D = sorted(set(Sy) | set(Sx))
court, double, bic, tout = effet([]), effet(D), effet(B), mco(y, np.column_stack([x, W]))
P = np.sort([pval(m[0][1] / m[2][1], m[4]) for m in (mco(y, np.column_stack([x, W[:, j]])) for j in range(p))])
i = np.arange(1, p + 1); holm = int(np.r_[P > 0.05 / (p - i + 1), True].argmax()); bh = max(np.r_[0, i[P <= 0.05 * i / p]])

# Du bruit pur à la place de la croissance : 500 pays imaginaires sans aucun lien avec les 60 variables
h = 20261223
def u():
    global h
    h = (h * 1664525 + 1013904223) % 4294967296; return (h + 0.5) / 4294967296
def cor(e, Z):
    e, Z = e - e.mean(), Z - Z.mean(0); return e @ Z / np.sqrt(e @ e * (Z**2).sum(0))
def sig(e, z):
    r = cor(e, z); return pval(r * np.sqrt((len(e) - 2) / (1 - r**2)), len(e) - 2) < 0.05
A = np.arange(n) % 2 == 0; f = np.zeros(4)
for _ in range(500):
    e = np.array([np.sqrt(-2 * np.log(u())) * np.cos(2 * np.pi * u()) for _ in range(n)])
    j = abs(cor(e, W)).argmax(); S = pas(e, W); j2 = abs(cor(e[A], W[A])).argmax()
    m = mco(e, W[:, S]) if S else None; s2 = bool(S) and any(pval(t, m[4]) < 0.05 for t in m[0] / m[2])
    f += [sig(e, W[:, j]), s2, len(S), sig(e[~A], W[~A][:, j2])]
res = {"court": court[0], "court_hc3": court[1], "tout": tout[0][0], "tout_et": tout[2][0], "lasso_y": len(Sy), "lasso_x": len(Sx),
       "double": double[0], "double_hc3": double[1], "double_t": double[0] / double[1], "bic_taille": len(B), "bic": bic[0], "bic_hc3": bic[1],
       "p_min": P[0], "p_brut": (P < 0.05).sum(), "bonferroni": (P <= 0.05 / p).sum(), "holm": holm, "bh": bh,
       "bruit_meilleure": f[0] / 500, "bruit_bic": f[1] / 500, "bruit_taille": f[2] / 500, "bruit_moitie": f[3] / 500}
for nom, val in res.items():
    print(f"{nom:<16} {val:.10g}")
