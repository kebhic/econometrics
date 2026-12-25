# Effets fixes, équations (3.1) à (3.12) : capital, éducation et production par travailleur, 143 pays, 1990 à 2019, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

intra(Y) = Y .- mean(Y, dims = 2)                                    # écarts à la moyenne de l'individu (3.2)
double(Y) = (Z = intra(Y); Z .- mean(Z, dims = 1))                   # écarts aux moyennes de l'individu et de la date, panel équilibré (3.10)
centrer(Y) = Y .- mean(Y)                                            # écart à la moyenne générale : régression empilée
diffe(Y) = Y[:, 2:end] - Y[:, 1:end-1]                               # premières différences (3.9)
function estimer(Y, X, f, ddl)                                       # moindres carrés sur les variables transformées par f (3.4) ; ddl : degrés de liberté (3.6)
    Y = f(Y); N, T = size(Y); n = N * T; Z = hcat((vec(f(x)) for x in X)...); p = size(Z, 2); A = inv(Z'Z); b = A * (Z' * vec(Y)); e = vec(Y) - Z * b
    S = dropdims(sum(reshape(Z .* e, N, T, p), dims = 2), dims = 2); G = N / (N - 1) * (n - 1) / (n - p) * A * (S'S) * A                                               # écarts-types par grappes (3.8)
    b, sqrt.(diag(A) * sum(e .^ 2) / ddl), sqrt.(diag(G)), sum(e .^ 2)
end
etat = Ref(20270203); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01())); normales(n) = [normale() for _ in 1:n]
sortir(nom, t) = for (c, val) in t; @printf("%-24s %.10g\n", "$(nom)_$c", val); end
X = [1.0 2 3; 4 5 6]; Y = [8.0 10 9; 4 6 5]; b, s, _, q = estimer(Y, [X], intra, 3); b0, _, _, q0 = estimer(Y, [X], centrer, 4); l = hcat(vec(X), kron(ones(3), Matrix(1.0I, 2, 2))) \ vec(Y)                     # calcul à la main : deux pays, trois années ; puis une indicatrice par pays (3.1)
sortir("main", ["empile" => b0[1], "fixe" => b[1], "ecart_type" => s[1], "naif" => estimer(Y, [X], intra, 5)[2][1], "F" => (q0 - q) / (q / 3), "indicatrices" => l[1], "alpha_A" => l[2], "alpha_B" => l[3]])
d = readdlm("../donnees/panel.csv", ',', header = true)[1]; codes = d[1:30:end, 1]; col(j) = permutedims(reshape(Float64.(d[:, j]), 30, 144)); y = log.(col(5) ./ col(8)); k = log.(col(6) ./ col(8)); h = log.(col(9))
b = estimer(y, [k, h], intra, 1)[1]; c = estimer(y, [k, h], double, 1)[1]; sortir("avec_ven", ["fixe_k" => b[1], "fixe_h" => b[2], "double_k" => c[1], "double_h" => c[2]])                                         # avec le Venezuela, écarté ensuite (chapitre 2)
g = codes .!= "VEN"; codes = codes[g]; y = y[g, :]; k = k[g, :]; h = h[g, :]; N, T = size(y); rang(c) = findfirst(==(c), codes)
for (nom, f, m) in (("empile", centrer, N * T - 1), ("fixe", intra, N * (T - 1)), ("double", double, (N - 1) * (T - 1)), ("differences", diffe, N * (T - 1)))
    local b, s, g, q = estimer(y, [k], f, m - 1); sortir(nom, ["b" => b[1], "classique" => s[1], "grappes" => g[1]]); b, s, g, _ = estimer(y, [k, h], f, m - 2); sortir(nom * "_h", ["b_k" => b[1], "g_k" => g[1], "b_h" => b[2], "g_h" => g[2]])
end
q0 = estimer(y, [k], centrer, 1)[4]; b, _, _, q = estimer(y, [k], intra, 1); sortir("F", ["F" => ((q0 - q) / (N - 1)) / (q / (N * (T - 1) - 1)), "R2_intra" => 1 - q / sum(intra(y) .^ 2), "part_k" => sum(intra(k) .^ 2) / sum(centrer(k) .^ 2), "part_k_double" => sum(double(k) .^ 2) / sum(centrer(k) .^ 2)])
a = vec(mean(y, dims = 2) - b[1] * mean(k, dims = 2)); sortir("alpha", ["corr" => cor(a, vec(mean(k, dims = 2))); [c => (a.-mean(a))[rang(c)] for c in ("DZA", "EGY", "TJK")]])                                # effets estimés (3.5)
K = vec(sum(intra(k) .^ 2, dims = 2)); p = K / sum(K); bi = vec(sum(intra(k) .* intra(y), dims = 2)) ./ K; sortir("poids", [[c => p[rang(c)] for c in ("MMR", "CHN", "DZA")]; "premiers14" => sum(sort(p, rev = true)[1:14]); "somme" => sum(p .* bi); "mediane" => median(bi)])   # moyenne pondérée des pentes (3.12)
g = codes .!= "MMR"; sortir("sans_MMR", ["fixe" => estimer(y[g, :], [k[g, :]], intra, 1)[1][1], "double" => estimer(y[g, :], [k[g, :]], double, 1)[1][1]])
ecran(N, T) = permutedims(reshape(normales(N * T), T, N))
function lie(N, T)                                                   # effet individuel lié à x, vraie pente nulle ; 50 individus, 5 dates
    a = normales(N); X = a .+ ecran(N, T); Y = a .+ ecran(N, T); b, s, g, _ = estimer(Y, [X], intra, N * (T - 1) - 1); [estimer(Y, [X], centrer, 1)[1][1] b[1] s[1] g[1]]
end
retour(N, T) = (a = normales(N); v = ecran(N, T + 1); X = a .+ v[:, 1:T] .+ ecran(N, T); estimer(a .+ v[:, 2:end], [X], intra, 1)[1][1])                                                                             # x réagit au passé de y : vraie pente nulle
mesure(N, T) = (X = sqrt(0.9) * normales(N) .+ sqrt(0.1) * ecran(N, T); Y = X .+ 0.5 * ecran(N, T); X = X .+ sqrt(0.05) * ecran(N, T); [estimer(Y, [X], centrer, 1)[1][1] estimer(Y, [X], intra, 1)[1][1]])        # x mal mesurée (3.11) : vraie pente 1
D = reduce(vcat, [lie(50, 5) for _ in 1:1000]); t = abs.(D[:, 2]); sortir("sim_lie", ["empile" => mean(D[:, 1]), "fixe" => mean(D[:, 2]), "rejet_naif" => mean(t ./ (D[:, 3] * sqrt(199 / 249)) .> 1.96), "rejet" => mean(t ./ D[:, 3] .> 1.972), "rejet_g" => mean(t ./ D[:, 4] .> 2.0096)])
sortir("sim_retour", ["fixe" => mean([retour(50, 5) for _ in 1:1000])]); D = reduce(vcat, [mesure(50, 5) for _ in 1:1000]); sortir("sim_mesure", ["empile" => mean(D[:, 1]), "fixe" => mean(D[:, 2])])
