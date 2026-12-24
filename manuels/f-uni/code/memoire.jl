# Mémoire longue, équations (8.1) à (8.12) : débit du Nil, réservoir de Hurst, monnaie et prix à Alger, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

ec(y) = std(y, corrected = false); gam(x) = ccall((:tgamma, Base.Math.libm), Cdouble, (Cdouble,), x)
etendue(y) = (s = cumsum(y .- mean(y)); r = max(maximum(s), 0) - min(minimum(s), 0); (r, r / ec(y)))                                     # étendue des sommes cumulées (8.1), et la même en écarts-types (8.2)
autocov(d, n) = gam(1 - 2d) / gam(1 - d)^2 * cumprod([1; [(l - 1 + d) / (l - d) for l in 1:n-1]])                                         # autocovariances de (1 - L)^d y = e, variance de e égale à 1 (8.5)
ondes(n, m) = (w = 2 * pi * (1:m) / n; A = w * (0:n-1)'; (log.(w), cos.(A), sin.(A)))                                                    # logarithme des m premières fréquences, cosinus et sinus
function whittle(y, O)                                               # d de Whittle local (8.9) : zéro de la dérivée, par dichotomie
    l, C, S = O; e = y .- mean(y); I = (C * e) .^ 2 + (S * e) .^ 2; a, b, q = -0.499, 1.0, mean(l)
    for _ in 1:45; c = (a + b) / 2; w = I .* exp.(2c * l); a, b = w'l / sum(w) < q ? (c, b) : (a, c); end
    (a + b) / 2
end
gph(y, O, n) = ((l, C, S) = O; e = y .- mean(y); I = ((C * e) .^ 2 + (S * e) .^ 2) / n; x = -2 * log.(2 * sin.(exp.(l) / 2)); x = x .- mean(x); x'log.(I) / x'x)            # d de Geweke et Porter-Hudak (8.8) : une régression
function vraisemblance(y, d)                                         # vraisemblance exacte de (8.3), récurrence de Durbin et Levinson, moyenne par moindres carrés généralisés
    n = length(y); f = Float64[]; v = autocov(d, 2)[1]; e = zeros(n); u = zeros(n); s = zeros(n); e[1], u[1], s[1] = y[1], 1, v
    for t in 1:n-1; k = d / (t - d); f = [f - k * reverse(f); k]; v *= 1 - k^2; e[t+1] = y[t+1] - f'y[t:-1:1]; u[t+1] = 1 - sum(f); s[t+1] = v; end
    mu = sum(e .* u ./ s) / sum(u .^ 2 ./ s); r = e - mu * u; s2 = mean(r .^ 2 ./ s); (-n / 2 * (log(2 * pi * s2) + 1) - sum(log.(s)) / 2, mu, s2)
end
function balayage(y, h)                                              # plus grand F, chapitre 6
    n = length(y); k = h:n-h; c = cumsum(y); T = c[n]; g = [j * (n - j) / n * (c[j] / j - (T - c[j]) / (n - j))^2 for j in k]; F = g ./ ((y'y - T^2 / n .- g) / (n - 2)); maximum(F), k[argmax(F)]
end
coupe(y, k) = [y[1:k] .- mean(y[1:k]); y[k+1:end] .- mean(y[k+1:end])]
etat = Ref(20270104); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01())); normales(n) = [normale() for _ in 1:n]
sortir(nom, t) = for (c, val) in t; @printf("%-20s %.10g\n", "$(nom)_$c", val); end
r0 = etendue([5.0, 7, 6, 2]); p0 = cumprod([(j - 1 + 0.4) / j for j in 1:4])                                                             # calcul à la main : réservoir, puis poids de d = 0,4
sortir("main", ["R" => r0[1], "RS" => r0[2], "psi1" => p0[1], "psi2" => p0[2], "psi3" => p0[3], "psi4" => p0[4], "rho1" => 0.4 / 0.6, "rho2" => 0.4 / 0.6 * 1.4 / 1.6])
nil = readdlm("../donnees/nil.csv", ',', Float64, header = true)[1][:, 2]; d = readdlm("../donnees/algerie_mensuel.csv", ',', Float64, header = true)[1]; mois = Int.(d[2:end, 2])
hors(c) = (x = 100 * diff(log.(d[:, c])); x - [mean(x[mois.==m]) for m in mois]); series = ["nil" => nil, "monnaie" => hors(4), "prix" => hors(3)]
F0, k0 = balayage(nil, 15); q0 = etendue(nil); rs = [etendue(normales(100))[2] for _ in 1:5000]; av, ap = nil[1:k0], nil[k0+1:end]
sortir("barrage", ["moyenne" => mean(nil), "sd" => ec(nil), "R" => q0[1], "RS" => q0[2], "H" => log(q0[2]) / log(50), "feller" => sqrt(50 * pi), "hasard" => mean(rs), "p" => mean(rs .>= q0[2]), "F" => F0, "annee" => 1871 + k0, "avant" => mean(av), "apres" => mean(ap), "R_avant" => etendue(av)[1], "R_apres" => etendue(ap)[1], "RS_apres" => etendue(ap)[2]])
function etudier(nom, x)                                             # d estimé, puis après une rupture ; deux nombres de fréquences
    n = length(x); z = coupe(x, balayage(x, floor(Int, 0.15 * n))[2])
    for (c, a) in (("a", 0.6), ("b", 0.7)); m = floor(Int, n^a); O = ondes(n, m); sortir(nom, ["m_$c" => m, "d_$c" => whittle(x, O), "se_$c" => 0.5 / sqrt(m), "gph_$c" => gph(x, O, n), "rupt_$c" => whittle(z, O)]); end
    G = (-450:5:495) / 1000; L = [vraisemblance(x, a) for a in G]; i = argmax(first.(L)); bic(l, p) = -2l + p * log(n); l(v) = -n / 2 * (log(2 * pi * v) + 1)
    sortir(nom, ["d_mv" => G[i], "mu" => L[i][2], "bic0" => bic(l(ec(x)^2), 2), "bic_d" => bic(L[i][1], 3), "bic_r" => bic(l(z'z / n), 4)])                              # bruit, mémoire longue, rupture (8.12)
end
foreach(s -> etudier(s...), series)
const n = 100; const g = autocov(0.4, n); v = (g[1] + 2 * sum((1 - l / n) * g[l+1] for l in 1:n-1)) / n                                  # moyenne (8.7)
sortir("acf", ["l1" => g[2] / g[1], "l10" => g[11] / g[1], "l50" => g[51] / g[1], "l99" => g[100] / g[1], "ar10" => (g[2] / g[1])^10, "var" => g[1], "rapport" => sqrt(v / (g[1] / n)), "sd_iid" => sqrt(g[1] / n), "sd_long" => sqrt(v)])
const C = Matrix(cholesky(Symmetric([g[abs(i - j)+1] / g[1] for i in 1:n, j in 1:n])).L); const O15 = ondes(n, 15); const saut = 2.0 * (1:n .<= 28)
function simuler(nom)                                                # qui trompe qui ? 1 000 séries de 100 dates
    D = zeros(1000); f = zeros(1000)
    for i in 1:1000
        y = normales(n); nom == "longue" && (y = C * y); nom == "rupture" && (y = y + saut); if nom == "ar"; y[1] /= sqrt(0.75); for t in 2:n; y[t] += 0.5 * y[t-1]; end; end
        D[i] = whittle(y, O15); f[i] = balayage(y, 15)[1]
    end
    sortir("sim_$nom", ["d" => mean(D), "sd" => std(D), "rejet" => mean(D / (0.5 / sqrt(15)) .> 1.645), "rupture" => mean(f .> 8.36)])
end
foreach(simuler, ("bruit", "longue", "rupture", "ar"))
