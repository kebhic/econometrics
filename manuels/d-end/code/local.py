# Effet local moyen du traitement, équations (8.3) à (8.9) : troisième enfant et travail des mères, NumPy
import numpy as np

g1, g2, d, age, y, n = np.loadtxt("../donnees/familles.csv", delimiter=",", skiprows=1).T      # une ligne = n mères identiques
col = np.column_stack; z = (g1 == g2) * 1.0; moy = lambda v, s=1: np.sum(n * s * v) / np.sum(n * s)

def dmc(y, d, Z, W=None, s=1):                                       # doubles moindres carrés pondérés par le nombre de mères, écart-type robuste
    p = n * s; W = np.ones(len(y))[:, None] if W is None else col([np.ones(len(y)), W]); q = lambda A, B: (A * p[:, None]).T @ B
    r = lambda V: V - W @ np.linalg.solve(q(W, W), q(W, V)); y, d, Z = r(col([y])), r(col([d])), r(col([Z]))
    a = np.linalg.solve(q(Z, Z), q(Z, d)); h = Z @ a; b = (q(h, y) / q(h, d))[0, 0]; u = y - b * d; v = q(h, h)[0, 0]
    S = p.sum() * (q(u, Z) @ np.linalg.solve(q(Z, Z), q(Z, u)))[0, 0] / q(u, u)[0, 0]
    return b, np.sqrt(np.sum(p * (h * u)[:, 0]**2)) / v, a[:, 0], S

R = {}
c = 0.7 - 0.3; R["main"] = dict(itt=7.8 - 6.2, conformes=c, effet=(7.8 - 6.2) / c, y1=(6.6 - 3) / c, y0=(3.2 - 1.2) / c, naif=9.6 - 4.4)      # calcul à la main
A, N = moy(d, 1 - z), 1 - moy(d, z); C = 1 - A - N
R["types"] = dict(toujours=A, jamais=N, conformes=C, part_d1=C * moy(z) / moy(d), y_toujours=moy(y, d * (1 - z)), y_jamais=moy(y, (1 - d) * z),
                  y1_conf=(moy(y * d, z) - moy(y * d, 1 - z)) / C, y0_conf=(moy(y * (1 - d), 1 - z) - moy(y * (1 - d), z)) / C)          # (8.6), (8.7)
b, s, _, _ = dmc(y, d, d); R["mco"] = dict(b=b, se=s)
b, s, _, _ = dmc(y, z, z); p, sp, _, _ = dmc(d, z, z); R["reduite"] = dict(y=b, se_y=s, d=p, se_d=sp, F=(p / sp)**2)
b, s, _, _ = dmc(y, d, z); R["effet"] = dict(b=b, se=s); b, s, _, _ = dmc(y, d, z, col([g1, g2])); R["controles"] = dict(b=b, se=s)
G, F = g1 * g2, (1 - g1) * (1 - g2)                                  # deux garçons, deux filles
for nom, Z, s in (("garcons", G, 1 - F), ("filles", F, 1 - G)):
    b, e, a, _ = dmc(y, d, Z, s=s); R[nom] = dict(b=b, se=e, conformes=a[0])
b, e, _, S = dmc(y, d, col([G, F])); R["deux"] = dict(b=b, se=e, S=S, poids=(b - R["filles"]["b"]) / (R["garcons"]["b"] - R["filles"]["b"]))
for lo, hi in ((21, 25), (26, 30), (31, 35)):
    s = ((age >= lo) & (age <= hi)) * 1.0; b, e, a, _ = dmc(y, d, z, s=s); R[f"age{lo}"] = dict(b=b, se=e, part=moy(s), part_conf=moy(s) * a[0] / C)       # (8.8)
for nom, s in R.items():
    for c, val in s.items():
        print(f"{nom + '_' + c:<18} {val:.10g}")
