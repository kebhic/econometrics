# Sources d'endogénéité, équations (1.2) à (1.8), bibliothèque standard
using LinearAlgebra, Statistics, DelimitedFiles, Printf

d = readdlm("../donnees/formation.csv", ',', Float64, header = true)[1]
function mco(y, X)                                             # moindres carrés et écart-type HC3 du premier coefficient
    X = [ones(length(y)) X]; A = inv(X'X); b = A * X'y; e = y - X * b; h = sum((X * A) .* X, dims = 2)[:]
    b[2], sqrt(sum(((X * A[:, 2]) .* e ./ (1 .- h)) .^ 2)), e
end
f, age, r75, r78 = d[:, 1], d[:, 3] / 10, d[:, 10], d[:, 11]
tir = d[:, 2] .== 1; enq = (f .== 1) .| .!tir                  # le tirage au sort ; les formés et l'enquête
C = [age age .^ 2 d[:, 4:8]]; R = d[:, 9:10] / 1000
vrai, naif = mco(r78[tir], f[tir]), mco(r78[enq], f[enq])
m1, m2 = mco(r78[enq], [f C][enq, :]), mco(r78[enq], [f C R][enq, :])
temoins = mean(r78[tir .& (f .== 0)]); biais = temoins - mean(r78[.!tir])                      # (1.7)
p0, p1 = mco(r75[tir], f[tir]), mco(r75[enq], [f C][enq, :])                                   # effet sur un revenu déjà passé
# Un marché simulé, 20 000 jours : demande q = 10 - p + ud, offre q = p + us
etat = Ref(20261223); u() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
z() = (a = u(); sqrt(-2 * log(a)) * cos(2 * pi * u()))
n = 20000; ud, us = zeros(n), zeros(n)
for i in 1:n; ud[i] = 2 * z(); us[i] = z(); end
p = (10 .+ ud .- us) / 2; q = (10 .+ ud .+ us) / 2; m = mco(q, p)
# Un passé qui persiste : y(t) = 0,5 y(t-1) + u(t), u(t) = 0,4 u(t-1) + e(t)
function serie(n)
    y = zeros(n); v = 0.0
    for t in 2:n; v = 0.4 * v + z(); y[t] = 0.5 * y[t-1] + v; end
    y
end
y = serie(n); r = mco(y[2:end], y[1:end-1])
res = ["tires" => sum(tir), "enquete" => sum(.!tir), "vrai" => vrai[1], "vrai_et" => vrai[2], "naif" => naif[1], "naif_et" => naif[2],
       "profil" => m1[1], "profil_et" => m1[2], "passe" => m2[1], "passe_et" => m2[2], "temoins" => temoins, "biais" => biais,
       "placebo_tirage" => p0[1], "placebo_tirage_et" => p0[2], "placebo_enq" => p1[1], "placebo_enq_et" => p1[2], "marche" => m[1],
       "marche_formule" => (1 * 4 - 1 * 1) / (4 + 1), "cor_residu" => round(cor(p, m[3]), digits = 8) + 0.0, "cor_erreur" => cor(p, ud),
       "memoire" => r[1], "memoire_formule" => (0.5 + 0.4) / (1 + 0.5 * 0.4)]
for (nom, val) in res
    @printf("%-18s %.10g\n", nom, val)
end
