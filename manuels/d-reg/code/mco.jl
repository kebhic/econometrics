# Moindres carrés en Julia, bibliothèque standard, équations (2.6) à (2.10)
using LinearAlgebra, Statistics, DelimitedFiles, Printf

d, _ = readdlm("../donnees/engel.csv", ',', Float64, header = true)
y = d[:, 2]
X = [ones(length(y)) d[:, 1]]
n, k = size(X)

F  = qr(X)                                # X = QR
b  = F \ y                                # coefficients
e  = y - X * b                            # résidus
s2 = dot(e, e) / (n - k)                  # variance estimée
Ri = inv(UpperTriangular(F.R))
A  = Ri * Ri'                             # (X'X)^{-1}
V  = s2 * A                               # variance classique
W  = n / (n - k) * A * ((X .* e)' * (X .* e)) * A    # variance HC1
R2 = 1 - dot(e, e) / sum(abs2, y .- mean(y))

res = ["constante" => b[1], "pente" => b[2],
       "et_constante" => sqrt(V[1, 1]), "et_pente" => sqrt(V[2, 2]),
       "hc1_pente" => sqrt(W[2, 2]), "R2" => R2,
       "orthogonalite" => maximum(abs, X' * e) / sum(abs, X .* y)]
for (nom, v) in res
    @printf("%-14s %.10g\n", nom, v)
end
