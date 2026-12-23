# Régression simple, équations (3.3) à (3.12), bibliothèque standard
using Statistics, DelimitedFiles, Printf

p, _ = readdlm("../donnees/pays_2019.csv", ',', header = true)
iso, x, y = String.(p[:, 1]), Float64.(p[:, 3]), Float64.(p[:, 4])
n = length(y)

S(a, b) = sum((a .- mean(a)) .* (b .- mean(b)))
Sxx, Syy, Sxy = S(x, x), S(y, y), S(x, y)

b1 = Sxy / Sxx                                    # (3.3)
b0 = mean(y) - b1 * mean(x)
e  = y .- b0 .- b1 .* x                           # résidus
s2 = sum(abs2, e) / (n - 2)                       # (3.8)

reste = x .<= 60                                  # sans les 12 pays les plus riches
dz = findfirst(==("DZA"), iso)

res = ["constante" => b0, "pente" => b1,
       "et_constante" => sqrt(s2 * (1 / n + mean(x)^2 / Sxx)),
       "et_pente" => sqrt(s2 / Sxx),              # (3.9)
       "hc1_pente" => sqrt(n / (n - 2) * sum((x .- mean(x)).^2 .* e.^2) / Sxx^2),
       "s" => sqrt(s2), "R2" => 1 - sum(abs2, e) / Syy,
       "r_carre" => Sxy^2 / (Sxx * Syy),          # (3.10)
       "pente_inverse" => Sxy / Syy,              # (3.11)
       "elasticite" => b1 * mean(x) / mean(y),    # (3.12)
       "pente_163" => S(x[reste], y[reste]) / S(x[reste], x[reste]),
       "ajuste_algerie" => b0 + b1 * x[dz],
       "residu_algerie" => e[dz]]
for (nom, v) in res
    @printf("%-15s %.10g\n", nom, v)
end
