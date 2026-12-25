# Logit et probit, équations (2.1) à (2.9) : maximum de vraisemblance par la méthode de Newton, rapports de cotes, tests, séparation, simulations, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

Phi(z) = 0.5 * ccall((:erfc, Base.Math.libm), Float64, (Float64,), -z / sqrt(2))                                                    # fonction de répartition de la loi normale
logistique(z) = 1 / (1 + exp(-z))
courbe(z, loi) = loi == "logit" ? (logistique.(z), logistique.(-z), logistique.(z) .* logistique.(-z)) : (Phi.(z), Phi.(-z), exp.(-z .^ 2 / 2) / sqrt(2 * pi))   # probabilité, probabilité du non, pente de la courbe : (2.2) et (2.3)
function estime(y, X, loi = "logit")                                 # Newton (2.8) ; rend les coefficients, les écarts-types, la log-vraisemblance, les probabilités, l'effet moyen
    b = zeros(size(X, 2))
    for _ in 1:100
        p, q, f = courbe(X * b, loi); pas = (X' * (f .^ 2 ./ (p .* q) .* X)) \ (X' * (f .* (y - p) ./ (p .* q))); b += pas; maximum(abs, pas) < 1e-11 && break
    end
    p, q, f = courbe(X * b, loi); V = inv(X' * (f .^ 2 ./ (p .* q) .* X)); b, sqrt.(diag(V)), sum(log.(ifelse.(y .== 1, p, q))), p, mean(f) * b
end
avec(c...) = hcat(ones(size(c[1], 1)), c...)                         # ajoute la constante
nulle(y) = (p = mean(y); length(y) * (p * log(p) + (1 - p) * log(1 - p)))                                                           # log-vraisemblance avec la seule constante
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end

y = [ones(16); zeros(4); ones(5); zeros(5)]; x = [zeros(20); ones(10)]; b, e, v, _, _ = estime(y, avec(x)); q = estime(y, avec(x), "probit")[1]                  # calcul à la main : vingt femmes sans jeune enfant, dix avec
sortir("main", ["constante" => b[1], "pente" => b[2], "ecart_type" => e[2], "rapport_cotes" => exp(b[2]), "LR" => 2 * (v - nulle(y)), "probit_constante" => q[1], "probit_pente" => q[2]])

d, tete = readdlm("../donnees/activite.csv", ',', Float64, header = true); y = d[:, 1]; X = avec(d[:, 2:7], d[:, 6] .^ 2); cles = ["constante"; vec(tete)[2:7]; "experience2"]                                      # activité de 753 femmes mariées, 1975
bl, el, vl, pl, ml = estime(y, X); bp, _, vp, pp, mp = estime(y, X, "probit"); sortir("logit", cles .=> bl); sortir("ecart", cles .=> el); sortir("probit", cles .=> bp)
sortir("activite", ["vrais_logit" => vl, "vrais_probit" => vp, "vrais_nulle" => nulle(y), "LR" => 2 * (vl - nulle(y)), "ecart_max" => maximum(abs, pl - pp), "minimum" => minimum(pl), "maximum" => maximum(pl), "effet_logit" => ml[2], "effet_probit" => mp[2]])

d = readdlm("../donnees/credit.csv", ',', Float64, header = true)[1]; y = d[:, 1]; x = d[:, 2]; b, e, v, p, m = estime(y, avec(x)); bornes = [0, 0.2, 0.3, 0.4, 0.5, 9]                                              # 2 380 demandes de crédit, Boston, 1990
G = [(x .>= bornes[j]) .& (x .< bornes[j+1]) for j in 1:5]
sortir("credit", ["constante" => b[1]; "pente" => b[2]; "ecart_type" => e[2]; "probit_pente" => estime(y, avec(x), "probit")[1][2]; "effet_moyen" => m[2]; "moitie" => -b[1] / b[2]; "maximum" => maximum(p); "vrais" => v; ["prevue_$j" => mean(p[G[j]]) for j in 1:5]; "LR_forme" => 2 * (estime(y, hcat([g * 1.0 for g in G]..., x))[3] - v)])   # la courbe suffit-elle ? on ajoute quatre indicatrices de tranche (2.9)

etat = Ref(20270302); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
tirer(loi) = (a = u01(); loi == "normale" ? sqrt(-2 * log(a)) * cos(2 * pi * u01()) : -log(a) - 1)                                  # normale centrée réduite, ou exponentielle moins un
function essai(n, a, c, loi)                                         # la vraie courbe est un logit ; NaN en cas de séparation : le maximum n'existe pas
    x = [tirer(loi) for _ in 1:n]; y = [u01() < logistique(a + c * z) ? 1.0 : 0.0 for z in x]; x0 = x[y.==0]; x1 = x[y.==1]
    (isempty(x0) || isempty(x1) || maximum(x0) < minimum(x1) || maximum(x1) < minimum(x0)) && return [NaN NaN NaN]
    b, e, _, _, m = estime(y, avec(x)); [b[2] e[2] m[2]]
end
for (nom, n, a, c, loi) in (("petit", 50, 0.0, 1.0, "normale"), ("petit_fort", 30, 0.0, 3.0, "normale"), ("grand", 500, 0.0, 1.0, "normale"), ("asymetrique_rare", 500, -3.5, 1.0, "asymetrique"))                  # 500 échantillons par cas
    D = reduce(vcat, [essai(n, a, c, loi) for _ in 1:500]); bon = .!isnan.(D[:, 1]); D = D[bon, :]
    sortir("sim_" * nom, ["separation" => 1 - mean(bon), "pente" => mean(D[:, 1]), "mediane" => median(D[:, 1]), "couverture" => mean(abs.(D[:, 1] .- c) .< 1.96 * D[:, 2]), "effet_moyen" => mean(D[:, 3])])
end
