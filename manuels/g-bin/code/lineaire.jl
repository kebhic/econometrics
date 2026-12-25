# Modèle de probabilité linéaire, équations (1.1) à (1.9) : pentes, écarts-types robustes, prévisions hors de [0 ; 1], simulations, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

function mpl(y, X)                                                   # coefficients, écarts-types classiques puis robustes (1.5), probabilités estimées
    n, k = size(X); A = inv(X' * X); b = A * (X' * y); p = X * b; e = y - p; V = n / (n - k) * A * (X' * (e .^ 2 .* X)) * A; b, sqrt.(sum(e .^ 2) / (n - k) * diag(A)), sqrt.(diag(V)), p
end
avec(c...) = hcat(ones(size(c[1], 1)), c...)                          # ajoute la constante
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end

b, c, r, _ = mpl([ones(16); zeros(4); ones(5); zeros(5)], avec([zeros(20); ones(10)])); q, _, _, p = mpl([0.0, 0, 1, 1], avec([0.0, 1, 2, 3]))                  # calcul à la main : vingt femmes sans jeune enfant, dix avec, puis quatre points
sortir("main", ["constante" => b[1], "pente" => b[2], "classique" => c[2], "robuste" => r[2], "constante_4" => q[1], "pente_4" => q[2], "premiere" => p[1], "derniere" => p[4]])

d, tete = readdlm("../donnees/activite.csv", ',', Float64, header = true); y = d[:, 1]                                                                          # activité de 753 femmes mariées, 1975
sortir("enfants", ["part_$j" => mean(y[d[:, 2] .== j]) for j in 0:3]); cles = ["constante"; vec(tete)[2:7]; "experience2"]
b, c, r, p = mpl(y, avec(d[:, 2:7], d[:, 6] .^ 2)); sortir("pente", cles .=> b); sortir("robuste", cles .=> r)
sortir("activite", ["moyenne" => mean(y), "classique_jeunes_enfants" => c[2], "R2" => 1 - sum((y - p) .^ 2) / sum((y .- mean(y)) .^ 2), "sous_zero" => sum(p .< 0), "sur_un" => sum(p .> 1), "minimum" => minimum(p), "maximum" => maximum(p), "bien_classees" => mean((p .> 0.5) .== (y .== 1)), "sommet" => -b[6] / (2 * b[8])])

d = readdlm("../donnees/credit.csv", ',', Float64, header = true)[1]; y = d[:, 1]; x = d[:, 2]; b, c, r, p = mpl(y, avec(x)); g = x .<= 1                      # 2 380 demandes de crédit, Boston, 1990
sortir("credit", ["moyenne" => mean(y), "constante" => b[1], "pente" => b[2], "classique" => c[2], "robuste" => r[2], "sous_zero" => sum(p .< 0), "sur_un" => sum(p .> 1), "prevue_max" => maximum(p), "pente_sans_5" => mpl(y[g], avec(x[g]))[1][2], "n_sup_1" => sum(x .> 1)])
for (j, (u, v)) in enumerate(((0, 0.2), (0.2, 0.3), (0.3, 0.4), (0.4, 0.5), (0.5, 9)))                                                                          # part observée et part prévue, par tranche de charges
    local g = (x .>= u) .& (x .< v); sortir("credit", ["observee_$j" => mean(y[g]), "prevue_$j" => mean(p[g])])
end

etat = Ref(20270301); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
tirer(loi) = (a = u01(); loi == "normale" ? sqrt(-2 * log(a)) * cos(2 * pi * u01()) : -log(a) - 1)                                                              # normale centrée réduite, ou exponentielle moins un : même moyenne, même variance
grille(loi) = loi == "normale" ? (z = ((0:1599) .+ 0.5) / 100 .- 8; (z, 0.01 * exp.(-z .^ 2 / 2) / sqrt(2 * pi))) : (z = ((0:3999) .+ 0.5) / 100 .- 1; (z, 0.01 * exp.(-z .- 1)))   # points et poids pour calculer une moyenne exacte
function essai(loi, P)                                               # vraie probabilité : courbe en S ; 500 personnes
    x = [tirer(loi) for _ in 1:500]; y = [u01() < P(v) ? 1.0 : 0.0 for v in x]; b, c, r, p = mpl(y, avec(x)); [b[2] c[2] r[2] mean((p .< 0) .| (p .> 1))]
end
for (nom, loi, a) in (("normale_milieu", "normale", 0.0), ("normale_rare", "normale", -3.5), ("asymetrique_milieu", "asymetrique", -1.0), ("asymetrique_rare", "asymetrique", -3.5))
    P(x) = 1 / (1 + exp(-a - x)); D = reduce(vcat, [essai(loi, P) for _ in 1:500]); local z, w = grille(loi); local q = P.(z); s = std(D[:, 1])                            # 500 échantillons par cas
    sortir(nom, ["part" => dot(w, q), "effet_moyen" => dot(w, q .* (1 .- q)), "pente" => mean(D[:, 1]), "hors" => mean(D[:, 4]), "classique" => mean(D[:, 2]) / s, "robuste" => mean(D[:, 3]) / s])
end
