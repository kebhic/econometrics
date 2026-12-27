# Quasi-vraisemblance et mauvaise spécification, équations (4.1) à (4.9) : quatre comptages, 48 wilayas, revenu de 9 275 ménages et simulation, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270414); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
function proba(x)                                                    # loi du khi-deux, 1 contrainte : série près de zéro, fraction continue au loin
    a = sqrt(x); d = exp(-x / 2) / sqrt(2pi); a > 3 && (f = 0.0; for k in 400:-1:1; f = k / (a + f); end; return 2d / (a + f)); s = t = a; for k in 1:200; t *= x / (2k + 1); s += t; end; 1 - 2d * s
end
const V = ["normale" => m -> 1.0, "poisson" => m -> m, "exponentielle" => m -> m^2]      # la variance que chaque loi suppose
mco(y, X) = (X' * X) \ (X' * y)
function estimer(y, X, (loi, v))                                     # moyenne exp(x'b) ; pas de Newton sur le score (4.4), limités à 0,5
    b = mco(log.(max.(y, 1e-9)), X)
    for _ in 1:200; m = exp.(X * b); w = m ./ v.(m); pas = (X' * (X .* (w .* m))) \ (X' * (w .* (y - m))); pas /= max(1, 2 * maximum(abs, pas)); b += pas; maximum(abs, pas) < 1e-13 && break; end
    m = exp.(X * b); w = m ./ v.(m); I = inv(X' * (X .* (w .* m))); f = mean((y - m) .^ 2 ./ v.(m)); s = X .* (w .* (y - m)); e(M) = sqrt.(diag(M))
    (b = b, loi = e(I * (loi == "normale" ? f : 1)), quasi = e(I * f), sandwich = e(I * (s' * s) * I), f = f, m = m)      # écarts-types : loi, dispersion (4.5), sandwich (4.2)
end
sortir(nom, t) = for (c, val) in t; @printf("%-38s %.10g\n", "$(nom)_$c", val); end
lire(f, c) = (M = readdlm(f, ',', header = true); n = vec(M[2]); [Float64.(M[1][:, findfirst(==(k), n)]) for k in c])

function comptages()                                                 # quatre comptages, loi de Poisson ; H0 : moyenne 1
    y = [0.0, 1, 2, 9]; n = 4; m = mean(y); A = 1 / m; B = mean((y / m .- 1) .^ 2); LR = 2 * (sum(y) * log(m) - n * (m - 1)); s2 = B / A^2 / n
    sortir("main", ["moyenne" => m, "courbure" => A, "bruit" => B, "ecart_poisson" => sqrt(1 / A / n), "ecart_sandwich" => sqrt(s2), "wald_poisson" => (m - 1)^2 * A * n, "wald_sandwich" => (m - 1)^2 / s2, "rapport" => LR, "rapport_corrige" => LR * A / B])      # (4.6), (4.7)
    sortir("fausse", ["moyenne_lognormale" => exp(-0.5772156649015329 + pi^2 / 12)])      # vraie loi : exponentielle de moyenne 1 ; loi estimée : lognormale
end
comptages()
function wilayas()                                                   # loi exponentielle pour 48 wilayas
    pop, cre = lire("../donnees/wilayas.csv", ("population", "creations")); y = 1000 * cre ./ pop; n = length(y); m = mean(y); r = mean(y .^ 2) / m^2; T = n * (r - 2)^2 / 4
    sortir("wilayas", ["moyenne" => m, "ecart_loi" => m / sqrt(n), "ecart_sandwich" => sqrt(mean((y .- m) .^ 2) / n), "plus_de_1" => 100 * mean(y .> 1), "loi_plus_de_1" => 100 * exp(-1 / m), "moins_de_03" => 100 * mean(y .< 0.3), "loi_moins_de_03" => 100 * (1 - exp(-0.3 / m)), "rapport_carres" => r, "test" => T, "p_test" => proba(T)])      # (4.8), (4.9)
end
wilayas()
function revenus()                                                   # revenu, en milliers de dollars
    y, age, cou, tai, pla = lire("../donnees/epargne.csv", ("revenu", "age", "marie", "taille", "eligible")); a = (age .- 40) / 10; X = [ones(length(y)) a a .^ 2 cou tai pla]
    for l in V; r = estimer(y, X, l); sortir("revenu_$(l[1])", ["dispersion" => r.f]); for (j, c) in ((4, "couple"), (5, "taille"), (6, "plan")); sortir("revenu_$(l[1])", [c => r.b[j], "$(c)_loi" => r.loi[j], "$(c)_quasi" => r.quasi[j], "$(c)_sandwich" => r.sandwich[j]]); end; end
    r = estimer(1000 * y, X, V[2]); sortir("dollars", ["couple" => r.b[4], "couple_loi" => r.loi[4], "couple_sandwich" => r.sandwich[4]]); b = mco(log.(y), X); sortir("logarithme", ["couple" => b[4], "taille" => b[5], "plan" => b[6]])      # la même chose en dollars ; puis les moindres carrés du logarithme
end
revenus()
ln_poisson(y, m) = sum(y .* log.(m) - m)
function simuler(monde, n, S = 2000)                                 # moyenne exp(0,5 + x + 0 z), jamais une vraie loi de Poisson
    f = zeros(13)
    for _ in 1:S
        U = permutedims(reshape([u01() for _ in 1:4n], 4, n)); x = U[:, 1]; X = [ones(n) x U[:, 2]]; e = monde == 1 ? -(log.(U[:, 3]) + log.(U[:, 4])) / 2 : exp.(sqrt.(x) .* sqrt.(-2 * log.(U[:, 3])) .* cos.(2pi * U[:, 4]) - x / 2); y = exp.(0.5 .+ x) .* e; L = Float64[]
        for l in V; r = estimer(y, X, l); append!(L, [r.b[2], abs(r.b[2] - 1) < 1.96 * r.loi[2], abs(r.b[2] - 1) < 1.96 * r.sandwich[2]]); end
        r = estimer(y, X, V[2]); LR = 2 * (ln_poisson(y, r.m) - ln_poisson(y, estimer(y, X[:, 1:2], V[2]).m)); f += [L; mco(log.(y), X)[2]; LR > 1.96^2; LR * (r.loi[3] / r.sandwich[3])^2 > 1.96^2; abs(r.b[3]) > 1.96 * r.sandwich[3]]
    end
    f /= S; nom = "monde$(monde)_$n"; for (j, l) in enumerate(V); sortir(nom, [l[1] => f[3j-2], "$(l[1])_loi" => 100 * f[3j-1], "$(l[1])_sandwich" => 100 * f[3j]]); end
    sortir(nom, ["logarithme" => f[10], "rapport" => 100 * f[11], "rapport_corrige" => 100 * f[12], "wald_sandwich" => 100 * f[13]])
end
for monde in 1:2, n in (100, 400); simuler(monde, n); end
