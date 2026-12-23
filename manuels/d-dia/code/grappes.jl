# Inférence par grappes, équations (5.3) à (5.6), bibliothèque standard
using LinearAlgebra, DelimitedFiles, Printf

d, _ = readdlm("../donnees/star_maternelle.csv", ',', header = true)
y = Float64.(d[:, 3]); n = length(y); moyenne(v) = sum(v) / length(v)
function somme(z, g)
    s = zeros(maximum(g), size(z, 2))
    for i in 1:n, j in 1:size(z, 2); s[g[i], j] += z[i, j]; end
    s
end
function grappes(x, g)
    X = [ones(n) x]; A = inv(X'X); b = A * X'y; e = y - X * b
    S = somme(X .* e, g); G, k = size(S)                       # une somme par grappe
    V = A * (S'S) * A * G / (G - 1) * (n - 1) / (n - k)        # (5.6)
    b[2], e, sqrt(e'e / (n - k) * A[2, 2]), sqrt(V[2, 2])
end
function rho(e, g)                                             # (5.5), analyse de la variance
    t = vec(somme(ones(n), g)); m = vec(somme(e, g)) ./ t; G = length(t)
    W = (e'e - sum(t .* m .^ 2)) / (n - G); B = sum(t .* (m .- moyenne(e)) .^ 2) / (G - 1)
    n0 = (n - sum(t .^ 2) / n) / (G - 1); (B - W) / (B + (n0 - 1) * W)
end
function moulton(x, r, g)                                      # (5.4)
    z = x .- moyenne(x); S = z'z; sqrt(1 + r * (sum(somme(z, g) .^ 2) - S) / S)
end
numeros(v) = (u = Dict(c => i for (i, c) in enumerate(unique(v))); [u[c] for c in v])
g = numeros(d[:, 1]); petite = Float64.(d[:, 2] .== "petite")
res = Pair{String,Float64}["eleves" => n, "ecoles" => maximum(g), "rho" => rho(y .- moyenne(y), g)]
for (nom, x) in ("fille" => Float64.(d[:, 4]), "petite" => petite, "rural" => Float64.(d[:, 5]))
    b, e, cl, gr = grappes(x, g)
    append!(res, [nom => b, nom * "_cl" => cl, nom * "_gr" => gr, nom * "_rapport" => gr / cl, nom * "_moulton" => moulton(x, rho(e, g), g)])
end
v = Dict(res)
append!(res, ["t_rural_cl" => v["rural"] / v["rural_cl"], "t_rural_gr" => v["rural"] / v["rural_gr"],
              "petite_classe" => grappes(petite, numeros(collect(zip(g, petite))))[4]])
for (nom, val) in res
    @printf("%-16s %.10g\n", nom, val)
end
