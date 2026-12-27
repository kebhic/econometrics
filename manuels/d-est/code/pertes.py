# M-estimation, équations (1.1) à (1.10) : cinq nombres, Newton, 48 wilayas, plan d'épargne, influence et simulation, NumPy
import math
import numpy as np

g0 = 20270411
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normale(): return math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01())
def m_estimer(score, t):                                             # score(t) donne psi, une ligne par observation, et la courbure A
    for _ in range(200):                                             # (1.9) : méthode de Newton
        psi, A = score(t); pas = np.linalg.solve(A, psi.mean(axis=0)); t = t + pas
        if abs(pas).max() < 1e-12 * (1 + abs(t).max()): break
    psi, A = score(t); I = np.linalg.inv(A); V = I @ (psi.T @ psi / len(psi)) @ I.T / len(psi); return t, np.sqrt(np.diag(V))     # (1.8) : écart-type sandwich
def lineaire(y, X): return lambda t: (X * (y - X @ t)[:, None], X.T @ X / len(y))                                                  # moindres carrés
def huber(y, X, c): return lambda t: (X * np.clip(y - X @ t, -c, c)[:, None], X.T @ (X * (abs(y - X @ t) < c)[:, None]) / len(y))      # (1.4)
def logit(y, X): return lambda t: ((lambda p: (X * (y - p)[:, None], X.T @ (X * (p * (1 - p))[:, None]) / len(y)))(1 / (1 + np.exp(-X @ t))))
def rapport(y, x): return lambda t: ((y - t[0] * x)[:, None], np.array([[x.mean()]]))
def disperse(y): return lambda t: (np.column_stack([y - t[0], (y - t[0])**2 - t[1]**2]), np.array([[1, 0], [2 * (y - t[0]).mean(), 2 * t[1]]]))      # moyenne et écart-type ensemble
def largeur(u): return np.median(abs(u - np.median(u))) / 0.6745     # écart-type résistant aux valeurs extrêmes
def mediane(y): m = np.median(y); h = 0.9 * min(y.std(), largeur(y)) * len(y)**-0.2; f = np.exp(-0.5 * ((y - m) / h)**2).mean() / (h * math.sqrt(2 * math.pi)); return m, 1 / (2 * f * math.sqrt(len(y)))
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")

y = np.array([1., 2, 3, 4, 20]); un = np.ones((5, 1)); a, sa = m_estimer(lineaire(y, un), np.zeros(1)); h, sh = m_estimer(huber(y, un, 3), np.array([3.]))      # cinq nombres
sortir("main", dict(moyenne=a[0], ecart_moyenne=sa[0], mediane=np.median(y), huber=h[0], ecart_huber=sh[0]))
for d in (1.0, 1.2):                                                 # Newton sur la perte log cosh : le départ compte
    t = d
    for k in range(1, 4): t -= math.sinh(2 * t) / 2; sortir(f"newton_{d:g}", {f"etape_{k}": t})

d = np.genfromtxt("../donnees/wilayas.csv", delimiter=",", names=True, encoding="utf-8", usecols=range(1, 7)); y = 1000 * d["creations"] / d["population"]; n = len(y); un = np.ones((n, 1)); c = 1.345 * largeur(y)      # entreprises créées en 2021 pour 1 000 habitants
a, sa = m_estimer(lineaire(y, un), np.zeros(1)); h, sh = m_estimer(huber(y, un, c), np.array([np.median(y)])); r, sr = m_estimer(rapport(1000 * d["creations"], d["population"]), np.zeros(1)); q, sq = mediane(y); e, se = m_estimer(disperse(y), np.array([0.7, 0.4]))
sortir("wilayas", dict(moyenne=a[0], ecart_moyenne=sa[0], mediane=q, ecart_mediane=sq, c=c, huber=h[0], ecart_huber=sh[0], coupees=(abs(y - h[0]) >= c).sum(), pays=r[0], ecart_pays=sr[0], dispersion=e[1], ecart_dispersion=se[1]))
i = y.argmax(); z = np.delete(y, i); psi, A = huber(y, un, c)(h)     # (1.10) : retirer la wilaya la plus haute
sortir("sans_max", dict(valeur=y[i], moyenne=z.mean(), mediane=np.median(z), huber=m_estimer(huber(z, un[1:], c), np.array([np.median(z)]))[0][0], influence_moyenne=-(y[i] - a[0]) / (n - 1), influence_huber=-psi[i, 0] / A[0, 0] / (n - 1)))

d = np.genfromtxt("../donnees/epargne.csv", delimiter=",", names=True); y = d["patrimoine"]; n = len(y); un = np.ones((n, 1)); a, sa = m_estimer(lineaire(y, un), np.zeros(1)); q, sq = mediane(y); sortir("epargne", dict(moyenne=a[0], ecart_moyenne=sa[0], mediane=q, ecart_mediane=sq, nuls=100 * (y == 0).mean()))
for c in (1, 10, 100, 1000): h, sh = m_estimer(huber(y, un, c), np.array([q])); sortir(f"epargne_huber_{c}", dict(valeur=h[0], ecart_type=sh[0]))
X = np.column_stack([un, d["eligible"], d["revenu"] / 10, d["revenu"]**2 / 1000, d["age"] / 10, d["age"]**2 / 100, d["marie"], d["taille"]]); a, sa = m_estimer(lineaire(y, X), np.zeros(8)); c = 1.345 * largeur(y - X @ a); h, sh = m_estimer(huber(y, X, c), a)      # à revenu, âge et famille donnés
l, sl = m_estimer(logit((y > 0) * 1.0, X), np.zeros(8)); sortir("eligible", dict(moindres_carres=a[1], ecart_carres=sa[1], c=c, huber=h[1], ecart_huber=sh[1], logit=l[1], ecart_logit=sl[1]))

S = 2000                                                             # simulation : loi normale, puis une observation sur dix cinq fois plus dispersée
for nom, part in (("normale", 0), ("melange", 0.1)):
    for n in (25, 100, 400):
        T = np.zeros((S, 3)); C = np.zeros((S, 2)); un = np.ones((n, 1))
        for s in range(S):
            y = np.array([(5 if u01() < part else 1) * normale() for _ in range(n)]); h, sh = m_estimer(huber(y, un, 1.345), np.array([np.median(y)])); m = y.mean(); T[s] = m, np.median(y), h[0]; C[s] = abs(m) < 1.96 * y.std() / math.sqrt(n), abs(h[0]) < 1.96 * sh[0]
        sortir(f"sim_{nom}_{n}", dict(moyenne=math.sqrt(n * (T[:, 0]**2).mean()), mediane=math.sqrt(n * (T[:, 1]**2).mean()), huber=math.sqrt(n * (T[:, 2]**2).mean()), couverture_moyenne=100 * C[:, 0].mean(), couverture_huber=100 * C[:, 1].mean()))
