# Variables omises et erreurs de mesure, équations (6.2) à (6.9), bibliothèque standard
using LinearAlgebra, DelimitedFiles, Printf

d = readdlm("../donnees/star_suite.csv", ',', Float64, header = true)[1]; n = size(d, 1)
moyenne(v) = sum(v) / length(v); centre(v) = v .- moyenne(v)
s(v) = centre(v) / sqrt(sum(centre(v) .^ 2) / (n - 1))         # note centrée et réduite
cor(a, b) = centre(a)'centre(b) / sqrt(sum(centre(a) .^ 2) * sum(centre(b) .^ 2))
y, lec, mat, cant, petite = s(d[:, 4]), s(d[:, 2]), s(d[:, 3]), d[:, 5], d[:, 6]
code = Dict(e => i for (i, e) in enumerate(unique(d[:, 1]))); g = [code[e] for e in d[:, 1]]
function estime(X, Z = X)                                      # (6.9) ; Z = X donne les moindres carrés
    X, Z = [ones(n) X], [ones(n) Z]; A = inv(Z'X); b = A * Z'y; e = y - X * b
    G, k = length(code), size(X, 2); S = zeros(G, k)
    for i in 1:n, j in 1:k; S[g[i], j] += Z[i, j] * e[i]; end
    V = A * (S'S) * A' * G / (G - 1) * (n - 1) / (n - k)       # par école, (5.6)
    b[2:end], sqrt.(diag(V))[2:end], sqrt.(abs.(e'e / (n - k) * diag(A)))[2:end], n - k
end
residu(v, w) = (W = [ones(n) w]; v - W * (W \ v))
m0, m1, m2 = estime(cant), estime([cant lec]), estime([cant lec], [cant mat])
p0, p1, p2 = estime(petite)[1][1], estime([petite cant])[1][1], estime([petite lec])[1][1]
r2y = cor(residu(y, cant), residu(lec, cant))^2; r2d = cor(cant, lec)^2     # R2 partiels de la variable omise
biais = -m0[3][1] * sqrt(m0[4] * r2y * r2d / (1 - r2d))        # (6.4), signe donné par (6.3)
f2 = (m1[1][1] / m1[3][1])^2 / m1[4]; rv = (sqrt(f2^2 + 4 * f2) - f2) / 2      # (6.5)
l1, l2 = estime(lec), estime(lec, mat)
res = ["eleves" => n, "cant_seul" => m0[1][1], "cant_seul_et" => m0[2][1], "cant_lec" => m1[1][1], "cant_lec_et" => m1[2][1],
       "cant_corr" => m2[1][1], "cant_corr_et" => m2[2][1], "niv_lec" => m1[1][2], "niv_corr" => m2[1][2],
       "biais" => m0[1][1] - m1[1][1], "biais_formule" => biais, "r2_note" => r2y, "r2_cantine" => r2d, "robustesse" => rv,
       "fiabilite" => cor(lec, mat), "pente" => l1[1][1], "pente_corr" => l2[1][1], "pente_corr_et" => l2[2][1],
       "petite" => p0, "petite_cant" => p1, "petite_lec" => p2]
for (nom, val) in res
    @printf("%-16s %.10g\n", nom, val)
end
