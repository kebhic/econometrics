# Tests de Wald, du score et du rapport de vraisemblance, équations (3.1) à (3.7) : un crédit sur vingt, trois durées, loi gamma pour 48 wilayas, logit et simulation, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270413); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
lgam(x) = (s = 0.0; while x < 12; s -= log(x); x += 1; end; z = 1 / x^2; s + (x - 0.5) * log(x) - x + 0.5 * log(2pi) + (1 / 12 - z * (1 / 360 - z * (1 / 1260 - z * (1 / 1680 - z / 1188)))) / x)      # ln Gamma : on monte jusqu'à 12, puis série
digamma(x) = (s = 0.0; while x < 12; s -= 1 / x; x += 1; end; z = 1 / x^2; s + log(x) - 0.5 / x - z * (1 / 12 - z * (1 / 120 - z * (1 / 252 - z * (1 / 240 - z / 132)))))
trigamma(x) = (s = 0.0; while x < 12; s += 1 / x^2; x += 1; end; z = 1 / x^2; s + 1 / x + z / 2 + z / x * (1 / 6 - z * (1 / 30 - z * (1 / 42 - z * (1 / 30 - z * 5 / 66)))))
function proba(x, q = 1)                                             # loi du khi-deux, 1 ou 2 contraintes : série près de zéro, fraction continue au loin
    q == 2 && return exp(-x / 2); a = sqrt(x); d = exp(-x / 2) / sqrt(2pi)
    a > 3 && (f = 0.0; for k in 400:-1:1; f = k / (a + f); end; return 2d / (a + f)); s = t = a; for k in 1:200; t *= x / (2k + 1); s += t; end; 1 - 2d * s
end
couper(f, a, b) = (for _ in 1:200; c = (a + b) / 2; (f(a) > 0) == (f(c) > 0) ? (a = c) : (b = c); end; (a + b) / 2)      # f change de signe entre a et b
forme(c) = (k = 0.5 / c; for _ in 1:100; v = 1 / (1 / k + (-c + log(k) - digamma(k)) / (k^2 * (1 / k - trigamma(k)))); fin = abs(v - k) < 1e-14 * k; k = v; fin && break; end; k)      # gamma : forme k, avec c = ln(moyenne) - moyenne des ln
ecart_lr(k, c, n) = 2n * (k * log(k) - (k - 1) * (1 + c) - lgam(k))  # 2 [l(k) - l(1)], la moyenne étant estimée
trois(c, n) = (k = forme(c); V = 1 / (n * (trigamma(k) - 1 / k)); (k, V, (k - 1)^2 / V, log(k)^2 * k^2 / V, (1 / k - 1)^2 * k^4 / V, n * (-digamma(1) - c)^2 / (trigamma(1) - 1), ecart_lr(k, c, n)))      # H0 : k = 1 ; (3.2), (3.3), (3.1)
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
lire(f, c) = (M = readdlm(f, ',', header = true); n = vec(M[2]); [Float64.(M[1][:, findfirst(==(k), n)]) for k in c])
const r = 1.96^2

function credit(n = 20, x = 6, q = 0.5)                              # 6 crédits acceptés sur 20 ; H0 : une chance sur deux
    p = x / n; l(v) = x * log(v) + (n - x) * log(1 - v); W, S, R = (p - q)^2 / (p * (1 - p) / n), (p - q)^2 / (q * (1 - q) / n), 2 * (l(p) - l(q)); e = 1.96 * sqrt(p * (1 - p) / n); m = (p + r / 2n) / (1 + r / n); h = 1.96 * sqrt(p * (1 - p) / n + r / 4n^2) / (1 + r / n); g(v) = 2 * (l(p) - l(v)) - r
    sortir("credit", ["wald" => W, "score" => S, "rapport" => R, "p_wald" => proba(W), "p_score" => proba(S), "p_rapport" => proba(R), "p_exacte" => 2 * sum(binomial(n, i) for i in 0:x) / 2^n, "wald_bas" => p - e, "wald_haut" => p + e, "score_bas" => m - h, "score_haut" => m + h, "rapport_bas" => couper(g, 1e-9, p), "rapport_haut" => couper(g, p, 1 - 1e-9)])      # (3.6)
end
credit()
function durees()                                                    # H0 : 8 mois en moyenne
    y = [2.0, 3, 7]; m = mean(y); t = 1 / m; l(a) = 3 * log(a) - a * sum(y); sortir("durees", ["wald_taux" => (t - 1 / 8)^2 / (t^2 / 3), "wald_duree" => (m - 8)^2 / (m^2 / 3), "score" => (3 * 8 - sum(y))^2 / (3 * 8^2), "rapport" => 2 * (l(t) - l(1 / 8))])
end
durees()
function vuong(y)                                                    # lognormale contre gamma : deux lois non emboîtées, (3.7)
    z = log.(y); m = mean(y); u = mean(z); s = std(z, corrected = false); k = forme(log(m) - u); D = -0.5 * log(2pi) - log(s) .- (z .- u) .^ 2 / (2 * s^2) - z - (k * log(k / m) - lgam(k) .+ (k - 1) * z - k * y / m); v = sqrt(length(y)) * mean(D) / std(D, corrected = false); ["ecart" => sum(D), "plus_grand" => maximum(D), "statistique" => v, "p" => proba(v^2)]
end
function wilayas()                                                   # la loi exponentielle suffit-elle ?
    pop, cre = lire("../donnees/wilayas.csv", ("population", "creations")); y = 1000 * cre ./ pop; n = length(y); c = log(mean(y)) - mean(log.(y)); k, V, W, Wl, Wi, S, R = trois(c, n); g(v) = R - ecart_lr(v, c, n) - r
    sortir("forme", ["valeur" => k, "ecart_type" => sqrt(V), "wald" => W, "wald_log" => Wl, "wald_inverse" => Wi, "score" => S, "rapport" => R, "p_wald" => proba(W), "p_score" => proba(S), "p_rapport" => proba(R), "wald_bas" => k - 1.96 * sqrt(V), "wald_haut" => k + 1.96 * sqrt(V), "rapport_bas" => couper(g, 1, k), "rapport_haut" => couper(g, k, 50)])
    sortir("vuong", vuong(y)); sortir("vuong_sans", vuong(y[y .< maximum(y)]))      # la seconde ligne retire Tipaza
end
wilayas()
function logit(X, y)
    t = zeros(size(X, 2)); I = zeros(0, 0)
    for _ in 1:50; p = 1 ./ (1 .+ exp.(-X * t)); I = X' * (X .* (p .* (1 .- p))); pas = I \ (X' * (y - p)); t += pas; maximum(abs, pas) < 1e-13 && break; end
    v = X * t; t, inv(I), sum(y .* v - log1p.(exp.(v))), 1 ./ (1 .+ exp.(-v))
end
function epargne()                                                   # logit : l'employeur propose-t-il un plan d'épargne ?
    y, rev, age, cou, tai = lire("../donnees/epargne.csv", ("eligible", "revenu", "age", "marie", "taille")); a, b = rev / 10, age / 10; X0 = [ones(length(y)) a a .^ 2 b b .^ 2]; _, _, l0, p0 = logit(X0, y)
    for (nom, Z) in (("couple", [cou;;]), ("taille", [tai;;]), ("deux", [cou tai]))
        X = [X0 Z]; q = size(Z, 2); t, V, l1, _ = logit(X, y); j = 6:5+q; s = X' * (y - p0); I = X' * (X .* (p0 .* (1 .- p0))); R = 2 * (l1 - l0); sortir("logit_$nom", ["wald" => dot(t[j], V[j, j] \ t[j]), "score" => dot(s, I \ s), "rapport" => R, "p_rapport" => proba(R, q)])
        q == 2 && for (i, c) in ((6, "couple"), (7, "taille")); sortir("logit_deux_$c", ["valeur" => t[i], "ecart_type" => sqrt(V[i, i]), "wald" => t[i]^2 / V[i, i], "cote" => 100 * (exp(t[i]) - 1)]); end
    end
end
epargne()
function simuler(h, n, T = 5000)                                     # H0 vraie (exponentielle, h = 1), puis fausse (gamma de forme 2)
    F = zeros(T, 4); for i in 1:T; x = [-sum(log(u01()) for _ in 1:h) for _ in 1:n]; s = trois(log(mean(x)) - mean(log.(x)), n); F[i, :] .= (s[3], s[4], s[6], s[7]); end
    f = 100 * vec(mean(F .> r, dims = 1)); sortir((h == 1 ? "niveau_" : "puissance_") * "$n", ["wald" => f[1], "wald_log" => f[2], "score" => f[3], "rapport" => f[4]]); h == 1 && sortir("seuil_$n", ["wald" => sort(F[:, 1])[4751], "rapport" => sort(F[:, 4])[4751]])
end
for (h, n) in ((1, 10), (1, 50), (1, 200), (2, 10), (2, 50)); simuler(h, n); end
