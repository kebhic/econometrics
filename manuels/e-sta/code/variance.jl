# Structure d'un panel, équations (1.1) à (1.10) : variance entre pays, entre années, et le reste ; 144 pays, 1990 à 2019, bibliothèque standard
using DelimitedFiles, Printf, Statistics

lignes(Y) = vec(mean(Y, dims = 2)); colonnes(Y) = vec(mean(Y, dims = 1)); ec(v) = std(v, corrected = false)
function parts(Y)                                                    # Y : une ligne par individu, une colonne par date ; parts de la variance (1.2) et (1.3)
    m = mean(Y); a = lignes(Y); b = colonnes(Y); v = mean((Y .- m) .^ 2); v, mean((a .- m) .^ 2) / v, mean((b .- m) .^ 2) / v, mean((Y .- a .- b' .+ m) .^ 2) / v
end
ecarts(Y, deux = false) = (W = Y .- lignes(Y); deux ? W .- colonnes(W)' : W)                                                             # écarts à la moyenne de l'individu, et de la date (1.4)
pente(A, B) = sum((A .- mean(A)) .* (B .- mean(B))) / sum((A .- mean(A)) .^ 2)
pentes(X, Y) = ["total" => pente(X, Y), "inter" => pente(lignes(X), lignes(Y)), "intra" => pente(ecarts(X), ecarts(Y)), "poids" => parts(X)[2]]                           # pentes totale, inter et intra ; poids de l'inter (1.5) et (1.6)
deux(X, Y) = pente(ecarts(X, true), ecarts(Y, true))                 # pente sans les pays ni les années
function composantes(Y)                                              # corrélation dans un même individu (1.8), statistique F (1.9), observations utiles (1.10)
    N, T = size(Y); a = lignes(Y); B = T * sum((a .- mean(a)) .^ 2) / (N - 1); W = sum(ecarts(Y) .^ 2) / (N * (T - 1)); s = (B - W) / T; r = s / (s + W); r, B / W, N * T / (1 + (T - 1) * r)
end
etat = Ref(20270201); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01())); normales(n) = [normale() for _ in 1:n]
sortir(nom, t) = for (c, val) in t; @printf("%-24s %.10g\n", "$(nom)_$c", val); end
X = [1.0 2 3; 5 6 7]; Y = [6.0 5 4; 10 9 8]; q = parts(Y); sortir("main", ["variance" => q[1], "part" => q[2]]); sortir("main", pentes(X, Y))                              # calcul à la main : deux pays, trois dates
d = readdlm("../donnees/panel.csv", ',', header = true)[1]; codes = d[1:30:end, 1]; col(j) = permutedims(reshape(Float64.(d[:, j]), 30, 144))
revenu = log.(1000 * col(3) ./ col(7)); population = log.(col(7)); prix = log.(col(11))
for (nom, Z) in ["revenu" => revenu, "invest" => col(10), "prix" => prix]
    v, a, b, c = parts(Z); r, F, utiles = composantes(Z); sortir(nom, ["sd" => sqrt(v), "inter" => a, "annee" => b, "reste" => c, "rho" => r, "F" => F, "utiles" => utiles])
end
w = col(7) / sum(col(7)); m = sum(w .* revenu); wi = vec(sum(w, dims = 2)); a = vec(sum(w .* revenu, dims = 2)) ./ wi; sortir("habitants", ["inter" => sum(wi .* (a .- m) .^ 2) / sum(w .* (revenu .- m) .^ 2)])  # chaque habitant compte autant
sortir("pente_population", [pentes(population, revenu); "deux" => deux(population, revenu)]); sortir("pente_prix", [pentes(revenu, prix); "deux" => deux(revenu, prix)])   # le signe dépend de la comparaison
k = codes .!= "VEN"; sortir("sans_ven", [pentes(revenu[k, :], prix[k, :]); "deux" => deux(revenu[k, :], prix[k, :])])
r = revenu[findfirst(==("DZA"), codes), :]; sortir("algerie", ["debut" => exp(r[1]), "fin" => exp(r[30]), "moyenne" => exp(mean(r)), "rang" => 1 + sum(lignes(revenu) .> mean(r) + 1e-9), "sd" => ec(r)])
sortir("ecart", ["a$(1989 + t)" => ec(revenu[:, t]) for t in (1, 6, 11, 16, 21, 26, 30)])                                               # les pays se rapprochent-ils ?
for T in (2, 5, 30)                                                  # sans aucun effet individuel, l'inter n'est pas nul (1.7) : 2 000 panels de 50 individus
    A = [(Z = permutedims(reshape(normales(50T), T, 50)); (parts(Z)[2], composantes(Z)[1])) for _ in 1:2000]; sortir("hasard$T", ["inter" => mean(first.(A)), "theorie" => 49 / (50T - 1), "rho" => mean(last.(A))])
end
