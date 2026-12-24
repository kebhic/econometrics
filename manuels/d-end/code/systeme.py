# Équations simultanées : marché de Fulton et modèle de consommation, équations (6.3) à (6.12), NumPy
import numpy as np

m = np.genfromtxt("../donnees/poisson.csv", delimiter=",", names=True); k = np.genfromtxt("../donnees/klein.csv", delimiter=",", names=True); col = np.column_stack
q, p = np.log(m["quantite"]), np.log(m["prix"]); J = col([m[c] for c in ("lundi", "mardi", "mercredi", "jeudi")]); M = col([m[c] for c in ("vagues", "vent", "vagues_avant", "vent_avant")])

def reste(v, W):
    W = col([np.ones(len(v)), W]); return v - W @ np.linalg.solve(W.T @ W, W.T @ v)

def proj(Z, v):
    return Z @ np.linalg.solve(Z.T @ Z, Z.T @ v)

def reduite(y, z, W):                                                # effet de z sur y dans la forme réduite (6.3), t robuste
    n, c = len(y), W.shape[1] + 2; y, z = reste(y, W), reste(z, W); b = z @ y / (z @ z); e = y - b * z
    return b, b / np.sqrt(((z * e)**2).sum() * n / (n - c)) * (z @ z)

def groupe(y, Z, W):                                                 # F classique de plusieurs variables
    n, c = len(y), W.shape[1] + Z.shape[1] + 1; y, Z = reste(y, W), reste(Z, W); h = proj(Z, y); return h @ h / Z.shape[1] / ((y - h) @ (y - h) / (n - c))

def dmc(y, x, W, Z):                                                 # doubles moindres carrés d'une équation du système
    n, c = len(y), W.shape[1] + 2; y, x, Z = reste(y, W), reste(x, W), reste(Z, W); h = proj(Z, x); b = h @ y / (h @ h); u = y - b * x
    r = [b, np.sqrt(((h * u)**2).sum() * n / (n - c)) / (h @ h)]; return r + [(proj(Z, u)**2).sum() / (u @ u / n)] if Z.shape[1] > 1 else r

def robuste(y, x, W, Z, lim):                                        # Anderson et Rubin : racines de A b^2 + B b + C
    n, l = len(y), Z.shape[1]; y, x, Z = reste(y, W), reste(x, W), reste(Z, W); f = lim / (n - W.shape[1] - 1 - l); g = lambda a, b: (1 + f) * (a @ proj(Z, b)) - f * (a @ b)
    A, B, C = g(x, x), -2 * g(x, y), g(y, y); D = np.sqrt(B * B - 4 * A * C); return (-B - D) / (2 * A), (-B + D) / (2 * A)

def pente(y, x, z):                                                  # pente de y sur x avec l'instrument z
    return (z - z.mean()) @ y / ((z - z.mean()) @ x)

R = {}
f, z = np.array([0, 0, 1, 1.]), np.array([0, 1, 0, 1.]); pm, qm = 6 + 2 * f + z, 14 + 4 * f - z                          # calcul à la main
R["main"] = dict(mco=pente(qm, pm, pm), demande=pente(qm, pm, z), offre=pente(qm, pm, f))
v = M[:, :1]
R["reduite"] = dict(zip(("vagues_q", "t_q", "vagues_p", "t_p", "F_jours_q", "F_jours_p"), [*reduite(q, v[:, 0], J), *reduite(p, v[:, 0], J), groupe(q, J, v), groupe(p, J, v)]))
R["demande"] = dict(zip(("pente", "se"), dmc(q, p, J, v))); R["demande"].update(zip(("bas", "haut"), robuste(q, p, J, v, 3.841458820694124)))
R["offre"] = dict(zip(("pente", "se", "S"), dmc(q, p, v, J))); R["inverse"] = dict(zip(("pente", "se", "S"), dmc(p, q, v, J)))
a = -R["demande"]["pente"]
for nom, W in (("vagues", v), ("mer4", M)):                          # pente inverse de l'offre, puis part de la taxe payée par l'acheteur (6.8)
    b, h = robuste(p, q, W, J, 9.487729036781154); R["ens_" + nom] = dict(bas=b, haut=h, part=1 / (1 + a * h))
C, Y = k["consommation"], k["produit"]; D = k["investissement"] + k["depense_publique"]
def conso(C, Y, D):
    b, r = pente(C, Y, D), pente(C, Y, Y); return dict(mco=r, iv=b, k_mco=1 / (1 - r), k_iv=1 / (1 - b))
R["conso"] = conso(C, Y, D); mD = pente(C, D, D); u = C - C.mean() - R["conso"]["iv"] * (Y - Y.mean())
R["conso"].update(identite=np.abs(Y - C - D).max().round(6), m=mD, mci=mD / (1 + mD), k_direct=pente(Y, D, D), DW=(np.diff(u)**2).sum() / (u @ u))
R["avant41"] = conso(C[:-1], Y[:-1], D[:-1]); R["variations"] = conso(np.diff(C), np.diff(Y), np.diff(D))
for nom, s in R.items():
    for c, val in s.items():
        print(f"{nom + '_' + c:<18} {val:.10g}")
