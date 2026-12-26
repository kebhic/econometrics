# Triple différence et études d'événement, équations (6.1) à (6.9) : écart interne, essai à blanc, année de référence, sensibilité, test préalable, numpy
import math
import numpy as np

g0 = 20270406
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normale(): return math.sqrt(-2 * math.log(u01())) * math.cos(2 * math.pi * u01())
def tirer(n, k):                                                     # k régions tirées au sort parmi n, sans remise
    v = list(range(n))
    for i in range(k): j = i + int(u01() * (n - i)); v[i], v[j] = v[j], v[i]
    return v[:k]
def ecart(v, T): return v[T].mean() - v[~T].mean()
def neyman(v, T): return math.sqrt(v[T].var(ddof=1) / T.sum() + v[~T].var(ddof=1) / (~T).sum())
def rupture(d, s, pas):                                              # (6.8) : plus grande secousse d'avant, puis M à partir duquel l'effet peut être nul
    V = np.abs(np.diff(d)).max(); return V, abs(s) / (pas * V)
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")

Y = np.array([[[30.0, 42], [60, 67]], [[28, 31], [58, 60]]]); v = Y[:, :, 1] - Y[:, :, 0]; d = v[0] - v[1]; V, m = rupture(np.array([-0.5, -0.3, 0]), 1.2, 1); m1 = rupture(np.array([-0.5, -0.3, 0]), 2.0, 2)[1]     # deux wilayas, jeunes et adultes ; puis un calcul de sensibilité
sortir("main", dict(double_jeunes=d[0], double_adultes=d[1], triple=d[0] - d[1], interne=(42 - 67) - (30 - 60) - ((31 - 60) - (28 - 58)), secousse=V, rupture_0=m, rupture_1=m1))

d = np.genfromtxt("../donnees/alcool.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); n = 48; an = np.arange(1982, 1989); f = lambda c: d[c].reshape(n, 7).astype(float); L = f("age_legal")            # 48 États américains, âge légal pour acheter de l'alcool
A = (L == 21).all(axis=1); T = (L[:, :3] < 21).all(axis=1) & (L[:, 6] == 21); garde = A | T; G = T[garde]; P0 = an <= 1984; P1 = an >= 1987; sortir("alcool", dict(toujours=A.sum(), releves=T.sum()))
def periode(c, a): N = f(c + "_" + a)[garde]; Q = f("pop_" + a)[garde]; t = lambda P: np.log(N[:, P].sum(axis=1) / Q[:, P].sum(axis=1)); return t(P1) - t(P0)                                                       # variation du logarithme du taux, une par État
R = {}
for c in ("nuit", "jour"):
    j, a = periode(c, "18_20"), periode(c, "21_24"); R[c] = j - a; sortir(c, dict(jeunes=ecart(j, G), jeunes_ecart_type=neyman(j, G), aines=ecart(a, G), aines_ecart_type=neyman(a, G), triple=ecart(j - a, G), triple_ecart_type=neyman(j - a, G)))     # (6.1), avec (6.4)
s = R["nuit"]; t0 = abs(ecart(s, G)); k = int(G.sum()); c = 0
for _ in range(4000): i = tirer(len(s), k); H = np.zeros(len(s), bool); H[i] = True; c += abs(ecart(s, H)) >= t0 - 1e-9
q = R["nuit"] - R["jour"]; sortir("nuit", dict(p_permutation=c / 4000, moins_jour=ecart(q, G), moins_jour_ecart_type=neyman(q, G)))        # (6.9)
taux = lambda c, a: np.log((f(c + "_" + a)[garde] + 0.5) / f("pop_" + a)[garde]); Z = taux("nuit", "18_20") - taux("nuit", "21_24"); E = np.zeros(7); B = Z[:, P0].mean(axis=1)                              # écart interne, année par année
for h, a in enumerate(an): u = Z[:, h] - Z[:, 2]; w = Z[:, h] - B; E[h] = ecart(u, G); sortir(f"an{a}", dict(ref_1984=E[h], ref_1984_ecart_type=neyman(u, G), ref_moyenne=ecart(w, G), ref_moyenne_ecart_type=neyman(w, G)))     # (6.5) et (6.6)
V, m = rupture(E[:3], E[5], 3); sortir("alcool", dict(secousse=V, rupture_1987=m))

d = np.genfromtxt("../donnees/salaire_minimum.csv", delimiter=",", names=True); Y = d["emploi"].reshape(500, 5); H = d["hausse"].reshape(500, 5)[:, 0].astype(int); t = np.arange(2003, 2008); C = H == 0; D = {}                         # chapitre 5 : salaire minimum et emploi des jeunes
for r in range(-4, 4):
    e = w = 0.0
    for g in (2004, 2006, 2007):
        if 2003 <= g + r <= 2007: S = H == g; z = Y[:, g + r - 2003] - Y[:, g - 1 - 2003]; e += S.sum() * (z[S].mean() - z[C].mean()); w += S.sum()
    D[r] = e / w
avant = np.array([D[r] for r in range(-4, 0)]); sortir("emploi", dict(secousse=rupture(avant, 1, 1)[0], **{f"rupture_{r}": rupture(avant, D[r], r + 1)[1] for r in range(4)}))
d = np.genfromtxt("../donnees/creations.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"); q = d[d["annee"] <= 2014]; Y = np.log(q["creations"].reshape(48, 12).astype(float)); S = q["sud"].reshape(48, 12)[:, 0] == 1; e = np.array([ecart(Y[:, h] - Y[:, 9], S) for h in range(12)])     # chapitre 4 : le Sud algérien, référence 2012
V, m = rupture(e[:10], e[11], 2); sortir("sud", dict(secousse=V, rupture_2014=m))

B = 1000; N = 40; T = np.arange(N) < 20; F = np.zeros((B, 3))         # test préalable : 40 régions, dates de -3 à 2, aucun effet, mais une pente de 0,3 par date chez les touchées
for b in range(B):
    Y = np.array([[normale() for _ in range(6)] for _ in range(N)]) + 0.3 * T[:, None] * np.arange(-3, 3); z = Y - Y[:, [2]]; r = [ecart(z[:, h], T) / neyman(z[:, h], T) for h in (0, 1, 5)]; F[b] = [max(abs(r[0]), abs(r[1])) <= 1.96, ecart(z[:, 5], T), abs(r[2]) > 1.96]
ok = F[:, 0] == 1; sortir("test", dict(rassure=100 * ok.mean(), effet=F[:, 1].mean(), effet_si_rassure=F[ok, 1].mean(), fausse_alerte=100 * F[:, 2].mean(), fausse_alerte_si_rassure=100 * F[ok, 2].mean()))
