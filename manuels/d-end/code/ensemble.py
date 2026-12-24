# Systèmes : SUR et triples moindres carrés, équations (7.4) à (7.12), NumPy
import numpy as np

g = np.genfromtxt("../donnees/grunfeld.csv", delimiter=",", names=True); k = np.genfromtxt("../donnees/klein.csv", delimiter=",", names=True); col = np.column_stack

def centre(*v):                                                       # variables centrées : la constante disparaît
    v = col(v); return v - v.mean(axis=0)

def systeme(y, X, Z=None, lie=False):                                # lie=False : une équation à la fois ; lie=True : ensemble (7.4), (7.9)
    M, n = len(y), len(y[0]); H = np.eye(n) if Z is None else Z @ np.linalg.solve(Z.T @ Z, Z.T)
    U = col([v - x @ np.linalg.solve(x.T @ H @ x, x.T @ H @ v) for v, x in zip(y, X)]); S = U.T @ U / n
    W = np.linalg.inv(S if lie else np.diag(np.diag(S)))
    V = np.linalg.inv(np.block([[W[i, j] * X[i].T @ H @ X[j] for j in range(M)] for i in range(M)]))
    b = V @ np.concatenate([sum(W[i, j] * X[i].T @ H @ y[j] for j in range(M)) for i in range(M)])
    return b, np.sqrt(np.diag(V)), S, V, H

def multiplicateurs(b, h=20):                                        # effet sur la production d'une dépense publique plus élevée de 1, chaque année
    a, i, w = b.reshape(3, 3); P = Y = K = 0; r = []
    A = np.array([[1, 0, -a[2], 0, -a[0]], [0, 1, 0, 0, -i[0]], [0, 0, 1, -w[0], 0], [-1, -1, 0, 1, 0], [0, 0, 1, -1, 1]])   # C, I, Wp, Y, P
    for _ in range(h):
        s = np.linalg.solve(A, np.array([a[1] * P, i[1] * P + i[2] * K, w[1] * Y, 1, 0])); Y, P, K = s[3], s[4], K + s[1]; r.append(Y)
    return np.array(r)

R = {}
x1, x2 = np.array([[1, 1, -1, -1.]]).T, np.array([[1, -1, 1, -1.]]).T; b = systeme([np.array([3, 1, -3, -1.]), np.array([5, -3, -3, 1.])], [x1, x2], lie=True)[0]
R["main"] = dict(b1=b[0], b2=b[1])                                   # calcul à la main
y = [centre(g["invest_" + f])[:, 0] for f in ("ge", "wh")]; X = [centre(g["valeur_" + f], g["capital_" + f]) for f in ("ge", "wh")]
m, sm, S, _, _ = systeme(y, X); b, s, _, V, _ = systeme(y, X, lie=True); rho = S[0, 1] / np.sqrt(S[0, 0] * S[1, 1])
for j, nom in enumerate(("ge_valeur", "ge_capital", "wh_valeur", "wh_capital")):
    R[nom] = dict(mco=m[j], se=sm[j], sur=b[j], se_sur=s[j])
d = b[:2] - b[2:]; Q = np.array([[1, 0, -1, 0], [0, 1, 0, -1]]); R["lien"] = dict(rho=rho, LM=20 * rho**2, egalite=d @ np.linalg.solve(Q @ V @ Q.T, d))
t = k["annee"]; P, Pa, Y, Ya, Wp, Wg = (k[c] for c in ("profits", "profits_avant", "produit", "produit_avant", "salaires_prives", "salaires_publics"))
y = [centre(v)[:, 0] for v in (k["consommation"], k["investissement"], Wp)]; X = [centre(P, Pa, Wp + Wg), centre(P, Pa, k["capital_avant"]), centre(Y, Ya, t)]
Z = centre(k["depense_publique"], k["impots"], Wg, t, k["capital_avant"], Pa, Ya)
b2, s2, S, _, H = systeme(y, X, Z); b3, s3, _, _, _ = systeme(y, X, Z, lie=True); D = np.sqrt(np.diag(S)); C = S / np.outer(D, D)
for q, nom in enumerate(("C_P", "C_Pa", "C_W", "I_P", "I_Pa", "I_K", "W_Y", "W_Ya", "W_t")):
    R[nom] = dict(dmc=b2[q], se=s2[q], tmc=b3[q], se_tmc=s3[q])
e = np.concatenate([v - x @ c for v, x, c in zip(y, X, b3.reshape(3, 3))]); R["erreurs"] = dict(CI=C[0, 1], CW=C[0, 2], IW=C[1, 2], J=e @ np.kron(np.linalg.inv(S), H) @ e)
for nom, b in (("mco", systeme(y, X)[0]), ("dmc", b2), ("tmc", b3)):
    r = multiplicateurs(b); R["k_" + nom] = dict(an1=r[0], max=r.max(), date=r.argmax() + 1)
for nom, s in R.items():
    for c, val in s.items():
        print(f"{nom + '_' + c:<18} {val:.10g}")
