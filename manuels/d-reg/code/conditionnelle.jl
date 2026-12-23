# Moyennes conditionnelles et droite, équations (1.13) à (1.16), bibliothèque standard
using LinearAlgebra, Statistics, DelimitedFiles, Printf

w, _ = readdlm("../donnees/wilayas_2008.csv", ',', header = true)
zone, pop = String.(w[:, 3]), Float64.(w[:, 4])
x, y = Float64.(w[:, 5]), Float64.(w[:, 6])
zones = ["Nord", "Hauts-Plateaux", "Sud"]

D = Float64.(zone .== permutedims(zones))        # indicatrices, 48 x 3
m = (D' * D) \ (D' * y)                          # (D'D)^{-1} D'y
u = y - D * m                                    # écart à la moyenne de sa zone

SCT = sum(abs2, y .- mean(y))                    # dispersion totale
SCI = sum(abs2, u)                               # dispersion dans les zones
pente(a, b) = sum((a .- mean(a)) .* (b .- mean(b))) / sum(abs2, a .- mean(a))
dans(z) = pente(x[zone .== z], y[zone .== z])

res = ["moyenne" => mean(y), "moyenne_pop" => sum(pop .* y) / sum(pop),
       "m_nord" => m[1], "m_plateaux" => m[2], "m_sud" => m[3],
       "SCT" => SCT, "SCI" => SCI, "part_zones" => 1 - SCI / SCT,
       "orthogonalite" => maximum(abs, D' * u) / sum(abs, y),
       "pente" => pente(x, y), "constante" => mean(y) - pente(x, y) * mean(x),
       "pente_nord" => dans("Nord"), "pente_plateaux" => dans("Hauts-Plateaux"),
       "pente_sud" => dans("Sud")]
for (nom, v) in res
    @printf("%-15s %.10g\n", nom, v)
end
