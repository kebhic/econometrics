# Moindres carrés non linéaires, équations (6.1) à (6.9) : deux points, courbe d'Engel, fonction de production CES, durée d'un cycle et simulation, NumPy
import math
import numpy as np

g0 = 20270416
def u01():
    global g0
    g0 = (g0 * 1664525 + 1013904223) % 4294967296; return (g0 + 0.5) / 4294967296
def normales(n): v = np.array([[u01(), u01()] for _ in range(n // 2)]); a = np.sqrt(-2 * np.log(v[:, 0])); return np.concatenate([a * np.cos(2 * math.pi * v[:, 1]), a * np.sin(2 * math.pi * v[:, 1])])
def ajuster(f, y, t, finir=60):                                              # f(t) rend la courbe m et ses dérivées M ; pas amortis (6.6), puis Gauss-Newton (6.5)
    t = np.array(t, float); l = 1e-3; m, M = f(t); u = y - m; S = u @ u
    for _ in range(500):
        A = M.T @ M; pas = np.linalg.solve(A + l * np.diag(np.diag(A)), M.T @ u); m1, M1 = f(t + pas); u1 = y - m1; S1 = u1 @ u1
        if S1 < S:
            t, m, M, u, S, l = t + pas, m1, M1, u1, S1, l / 10
            if (abs(pas) < 1e-7 * (1 + abs(t))).all(): break
        elif l > 1e12: break
        else: l *= 10
    for _ in range(finir): m, M = f(t); u = y - m; pas = np.linalg.solve(M.T @ M, M.T @ u); t = t + pas
    m, M = f(t); u = y - m; I = np.linalg.inv(M.T @ M); s2 = u @ u / (len(y) - len(t)); X = M * u[:, None]; return t, u @ u, np.sqrt(np.diag(I) * s2), np.sqrt(np.diag(I @ X.T @ X @ I)), I      # (6.4)
def puissance(x): return lambda t: (t[0] * x**t[1], np.column_stack([x**t[1], t[0] * x**t[1] * np.log(x)]))
def mco(y, X): b = np.linalg.solve(X.T @ X, X.T @ y); return b, ((y - X @ b)**2).sum()
def couper(f, a, b):                                                 # f change de signe entre a et b
    for _ in range(60):
        c = (a + b) / 2
        if (f(a) > 0) == (f(c) > 0): a = c
        else: b = c
    return (a + b) / 2
def sortir(nom, t):
    for c, val in t.items(): print(f"{nom + '_' + c:<34s} {val:.10g}")

x, y, t = np.array([2., 4]), np.array([3., 8]), 1.0                  # deux points, y = x^t : trois pas de Gauss-Newton à partir de 1
for i in range(4):
    m = x**t; u = y - m; M = m * np.log(x); sortir(f"main_{i}", dict(theta=t, somme=u @ u, pas=M @ u / (M @ M))); t += M @ u / (M @ M)
for _ in range(100): m = x**t; M = m * np.log(x); t += M @ (y - m) / (M @ M)
sortir("main", dict(theta=t, somme=((y - x**t)**2).sum(), logarithme=np.log(x) @ np.log(y) / (np.log(x) @ np.log(x))))

d = np.genfromtxt("../donnees/engel.csv", delimiter=",", names=True); x, y = d["revenu"] / 1000, d["alimentation"]; n = len(y)      # 235 ménages : dépense alimentaire = a revenu^b
t, S, e, r, _ = ajuster(puissance(x), y, [500, 1]); b, _ = mco(np.log(y), np.column_stack([np.ones(n), np.log(x)])); _, S0 = mco(y, np.column_stack([np.ones(n), x]))
sortir("engel", dict(a=t[0], b=t[1], ecart_b=e[1], robuste_b=r[1], somme=S / 1e6, somme_droite=S0 / 1e6, log_b=b[1], sans_riche=ajuster(puissance(x[x < x.max()]), y[x < x.max()], [500, 1])[0][1]))

d = np.genfromtxt("../donnees/production_2019.csv", delimiter=",", names=True, encoding="utf-8", usecols=range(2, 6)); n = len(d)      # 144 pays : fonction CES
def ces(k, rho=None):                                                # (6.8), en logarithme ; rho fixé si on le donne
    def f(t):
        r = t[2] if rho is None else rho; p = k**r; q = t[1] * p + 1 - t[1]; M = [np.ones(len(k)), (p - 1) / (r * q)] + ([t[1] * p * np.log(k) / (r * q) - np.log(q) / r**2] if rho is None else []); return t[0] + np.log(q) / r, np.column_stack(M)
    return f
for nom, L in (("ces", d["emploi"]), ("humain", d["emploi"] * d["capital_humain"])):
    y, k = np.log(d["pib"] / L), d["capital"] / L; g = math.exp(np.log(k).mean()); b, S0 = mco(y, np.column_stack([np.ones(n), np.log(k)])); t, S, e, r, I = ajuster(ces(k / g), y, [y.mean(), 0.5, 0.5]); c = I[0, 1] / math.sqrt(I[0, 0] * I[1, 1])
    v = 1.9769315 ** 2; h = lambda z: ajuster(ces(k / g, z), y, [y.mean(), t[1]])[1] - S * (1 + v / (n - 3)); bas, haut = couper(h, t[2] - 0.81, t[2]), couper(h, t[2], t[2] + 0.81)      # intervalle (6.7)
    sortir(nom, dict(cobb_douglas=b[1], somme_cd=S0, delta=t[1], ecart_delta=e[1], rho=t[2], ecart_rho=e[2], robuste_rho=r[2], somme=S, F=(S0 - S) / (S / (n - 3)), sigma=1 / (1 - t[2]), ecart_sigma=e[2] / (1 - t[2])**2, sigma_bas=1 / (1 - bas), sigma_haut=1 / (1 - haut), wald_bas=(1 - 1.9769315 * e[2] / (1 - t[2])) / (1 - t[2]), wald_haut=(1 + 1.9769315 * e[2] / (1 - t[2])) / (1 - t[2]), correlation=c))
    t, S, e, r, I = ajuster(ces(k), y, [y.mean(), 0.5, 0.5]); sortir(nom + "_brut", dict(delta=t[1], ecart_delta=e[1], rho=t[2], somme=S, correlation=I[0, 1] / math.sqrt(I[0, 0] * I[1, 1])))

T = np.arange(1, 81.); y = np.cos(2 * math.pi * T / 20) + 0.8 * normales(80)                 # un cycle de 20 trimestres, observé 80 trimestres
def base(p): a = 2 * math.pi * T / p; return np.column_stack([np.ones(80), np.cos(a), np.sin(a)])
def cycle(t): a = 2 * math.pi * T / t[3]; B = base(t[3]); return B @ t[:3], np.column_stack([B, (t[1] * np.sin(a) - t[2] * np.cos(a)) * a / t[3]])
P = np.arange(80, 801) / 10; S = np.array([mco(y, base(p))[1] for p in P]); j = [i for i in range(1, len(P) - 1) if S[i] < S[i - 1] and S[i] < S[i + 1]]; sortir("cycle", dict(minima=len(j), meilleur=P[S.argmin()], somme_meilleur=S.min(), somme_constante=((y - y.mean())**2).sum()))      # concentration : la somme selon la durée seule
def pente(p): b = mco(y, base(p))[0]; m, M = cycle(np.append(b, p)); return M[:, 3] @ (y - m)      # nulle au fond d'une vallée
for p in (10, 14, 18, 24, 30, 45): t = ajuster(cycle, y, np.append(mco(y, base(p))[0], p), 0)[0][3]; t = couper(pente, t - 0.3, t + 0.3); sortir(f"depart_{p}", dict(duree=t, somme=mco(y, base(t))[1]))

R = 2000                                                             # simulation : y = 2 x^0,8, avec une erreur ajoutée ou multipliée
for monde in ("ajoutee", "multipliee"):
    for n in (20, 100):
        F = np.zeros((R, 6))
        for i in range(R):
            x = np.array([0.5 + 3.5 * u01() for _ in range(n)]); e = normales(n); y = np.maximum(2 * x**0.8 + 0.3 * e, 0.01) if monde == "ajoutee" else 2 * x**0.8 * np.exp(0.3 * e); t, _, s, r, _ = ajuster(puissance(x), y, [1, 1]); X = np.column_stack([np.ones(n), np.log(x)]); b, S = mco(np.log(y), X); q = 2.1009220 if n == 20 else 1.9844675
            F[i] = t[1], (t[1] - 0.8)**2, abs(t[1] - 0.8) < q * s[1], abs(t[1] - 0.8) < q * r[1], b[1], (b[1] - 0.8)**2
        f = F.mean(axis=0); sortir(f"{monde}_{n}", dict(courbe=f[0], erreur_courbe=math.sqrt(f[1]), couverture=100 * f[2], couverture_robuste=100 * f[3], logarithme=f[4], erreur_logarithme=math.sqrt(f[5])))
