# Instruments faibles, équations (4.2) à (4.10), bibliothèque standard
using LinearAlgebra, Statistics, DelimitedFiles, Printf

d = readdlm("../donnees/etudes.csv", ',', Float64, header = true)[1]; m = readdlm("../donnees/poisson.csv", ',', Float64, header = true)[1]
y, x, ex = log.(d[:, 1]), d[:, 2], d[:, 3] / 10; c95 = 1.959963984540054^2; res = Pair{String, Float64}[]
W = [ex ex .^ 2 d[:, 5:8] reduce(hcat, [Float64.(d[:, 9] .== r) for r in 2:9])]
reste(v, W) = (M = [ones(size(v, 1)) W]; v - M * ((M'M) \ (M'v)))
function un(nom, y, x, z, W = zeros(length(y), 0))             # un instrument : F robuste (4.2), intervalles (4.8) et (4.10)
    n, k = length(y), 2 + size(W, 2); z, x, y = reste(z, W), reste(x, W), reste(y, W); zz = z'z
    pi, r, g = z'x / zz, z'y / zz, n / (n - k) / zz^2; e, f = x - pi * z, y - r * z
    Vp, Vr, C = g * sum(z .^ 2 .* e .^ 2), g * sum(z .^ 2 .* f .^ 2), g * sum(z .^ 2 .* e .* f); b = r / pi
    et = sqrt(Vr - 2b * C + b^2 * Vp) / abs(pi)
    a2, a1, a0 = pi^2 - c95 * Vp, r * pi - c95 * C, r^2 - c95 * Vr; D = a1^2 - a2 * a0                         # (4.9)
    append!(res, [nom * "_b" => b, nom * "_et" => et, nom * "_F" => pi^2 / Vp, nom * "_a" => a2, nom * "_bas" => (a1 - sqrt(D)) / a2, nom * "_haut" => (a1 + sqrt(D)) / a2])
end
un("long", y, x, d[:, 10], W); un("court", y, x, d[:, 11], W); q, p = log.(m[:, 3]), log.(m[:, 2]); un("vagues", q, p, m[:, 8]); un("vent", q, p, m[:, 9])
etat = Ref(20261224); u() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
# Des instruments inventés : 200 colonnes de hasard ajoutées à la proximité d'une université
n = length(y); H = [u() - 0.5 for i in 1:n, j in 1:200]; Zr = reste([d[:, 10] H], W); xr, yr = reste(x, W), reste(y, W)
push!(res, "mco" => xr'yr / xr'xr)
for l in (0, 10, 50, 200)
    Z = Zr[:, 1:1+l]; xh = Z * ((Z'Z) \ (Z'xr)); k = 1 + l
    append!(res, ["hasard$l" => xh'yr / xh'xr, "hasard$(l)_F" => (xh'xh / k) / (sum((xr - xh) .^ 2) / (n - 15 - k))])
end
# Couverture des intervalles à 95 %, 20 000 tirages de la loi limite (4.5), corrélation 0,9
z() = (a = u(); sqrt(-2 * log(a)) * cos(2 * pi * u()))
T = zeros(20000, 2); for i in 1:20000; T[i, 1] = z(); T[i, 2] = z(); end
v = T[:, 1]; w = 0.9 * v + sqrt(1 - 0.9^2) * T[:, 2]
for mu in (1, 2, 3, 5, 10)
    dl = w ./ (mu .+ v)
    append!(res, ["mu$mu" => median(dl), "mu$(mu)_couv" => mean(abs.(dl .* (mu .+ v)) .<= sqrt.(c95 * (1 .- 2 * 0.9 * dl + dl .^ 2)))])
end
push!(res, "ar_couv" => mean(w .^ 2 .<= c95))
for (nom, val) in res
    @printf("%-13s %.10g\n", nom, val)
end
