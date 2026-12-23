# Identification par instruments, équations (2.3) à (2.10), bibliothèque standard
using LinearAlgebra, Statistics, DelimitedFiles, Printf

d = readdlm("../donnees/poisson.csv", ',', Float64, header = true)[1]; n = size(d, 1)
y, x, J, mer = log.(d[:, 3]), log.(d[:, 2]), d[:, 4:7], d[:, 8]; forte = Float64.(mer .> 4.5)
function estime(y, x, z = x, W = zeros(n, 0))                  # (2.6) et (2.10) ; z = x donne les moindres carrés
    X, Z = [ones(n) x W], [ones(n) z W]; A = inv(Z'X); b = A * Z'y; e = y - X * b; S = Z .* e
    V = A * (S'S) * A' * n / (n - size(X, 2))
    b[2], sqrt(V[2, 2]), e
end
mco, vague = estime(y, x), estime(y, x, mer); jours, mj = estime(y, x, mer, J), estime(y, x, x, J)
ecart(v) = mean(v[forte .== 1]) - mean(v[forte .== 0])
dx, dy, w = ecart(x), ecart(y), estime(y, x, forte)            # (2.5)
p1, r1 = estime(x, mer), estime(y, mer)                        # effets de la mer sur le prix, puis sur la quantité
f1, f2 = estime(x, forte), estime(y, forte)
r2(v, W) = (M = [ones(n) W]; e = v - M * (M \ v); 1 - e'e / sum((v .- mean(v)) .^ 2))
res = ["jours" => n, "forte" => sum(forte), "mco" => mco[1], "mco_et" => mco[2], "mco_jours" => mj[1], "mco_jours_et" => mj[2],
       "prix" => dx, "prix_et" => f1[2], "quantite" => dy, "quantite_et" => f2[2], "wald" => dy / dx, "wald_iv" => w[1], "wald_et" => w[2],
       "vague_prix" => p1[1], "vague_prix_et" => p1[2], "vague_qte" => r1[1], "vague_qte_et" => r1[2], "rapport" => r1[1] / p1[1], "iv" => vague[1], "iv_et" => vague[2],
       "iv_jours" => jours[1], "iv_jours_et" => jours[2], "cor_zx" => cor(x, mer), "cor_forte" => cor(x, forte), "cor_ze" => round(cor(mer, vague[3]), digits = 8) + 0.0,
       "r2_mer_jours" => r2(mer, J)]
for (nom, val) in res
    @printf("%-14s %.10g\n", nom, val)
end
