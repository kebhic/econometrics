# Régression multiple, équations (4.4) à (4.9), bibliothèque standard
using LinearAlgebra, Statistics, DelimitedFiles, Printf

p, nom = readdlm("../donnees/production_2019.csv", ',', header = true)
col(c) = p[:, findfirst(==(c), vec(nom))]
L  = Float64.(col("emploi"))
y  = log.(Float64.(col("pib")) ./ L)              # production par travailleur
x1 = log.(Float64.(col("capital")) ./ L)          # capital par travailleur
x2 = log.(Float64.(col("capital_humain")))        # indice de capital humain
iso, n, un = String.(col("iso")), length(y), ones(length(y))

function mco(X, y)                                # coefficients, résidus
    b = (X'X) \ (X'y)
    b, y - X * b
end

X = [un x1 x2]; k = size(X, 2)
b, e    = mco(X, y)                               # les deux variables
seul, _ = mco([un x2], y)                         # capital humain seul
aux, _  = mco([un x2], x1)                        # capital sur capital humain

_, r  = mco([un x1], x2)                          # ce que x1 n'explique pas de x2
_, ry = mco([un x1], y)                           # ce que x1 n'explique pas de y

s2  = e'e / (n - k)
A   = inv(X'X)
HC1 = n / (n - k) * A * (X' * Diagonal(e.^2) * X) * A
SCT = sum(abs2, y .- mean(y))
v   = iso .!= "VEN"

res = ["constante" => b[1], "capital" => b[2], "humain" => b[3],
       "humain_fwl" => (r'ry) / (r'r),            # (4.4)
       "et_humain" => sqrt(s2 / (r'r)),           # (4.6)
       "hc1_humain" => sqrt(HC1[3, 3]),
       "humain_seul" => seul[2],
       "delta" => aux[2],
       "decomposition" => b[3] + b[2] * aux[2],   # (4.7)
       "vif" => sum(abs2, x2 .- mean(x2)) / (r'r),
       "R2" => 1 - e'e / SCT,
       "R2_ajuste" => 1 - s2 / (SCT / (n - 1)),   # (4.9)
       "humain_sans_ven" => mco(X[v, :], y[v])[1][3],
       "residu_algerie" => e[findfirst(==("DZA"), iso)]]
for (c, val) in res
    @printf("%-16s %.10g\n", c, val)
end
