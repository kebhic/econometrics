# Variables indicatrices et interactions, équations (7.2) à (7.8), bibliothèque standard
using LinearAlgebra, Statistics, DelimitedFiles, Printf

p, nom = readdlm("../donnees/continents_2019.csv", ',', header = true)
col(c) = p[:, findfirst(==(c), vec(nom))]
L = Float64.(col("emploi"))
y = log.(Float64.(col("pib")) ./ L)               # production par travailleur
x = log.(Float64.(col("capital")) ./ L)           # capital par travailleur
continent = String.(col("continent"))
D = Float64.(continent .== "Afrique")             # (7.1)
n, un = length(y), ones(length(y))

function mco(X, y)
    A = inv(X'X); b = A * (X'y); e = y - X * b
    nu = size(X, 1) - size(X, 2)
    b, e'e / nu * A, e'e, nu
end

function queue(f, q, nu; N = 4000)                # P(F > f), chapitre 6
    function aire(a)
        t = range(a, pi / 2, length = N + 1)
        g = sin.(t).^(q - 1) .* abs.(cos.(t)).^(nu - 1)
        step(t) / 3 * (g[1] + g[end] + 4sum(g[2:2:end-1]) + 2sum(g[3:2:end-2]))
    end
    aire(atan(sqrt(q * f / nu))) / aire(0.0)
end

b_b, V_b, _, _    = mco([un D], y)                # (7.2)
b_n, V_n, _, nu_n = mco([un x D], y)              # (7.3)
b_l, V_l, SCR, nu = mco([un x D D .* x], y)       # (7.4)
SCR0 = mco([un x], y)[3]                          # une seule droite
a = D .== 1
b_a = mco([un x][a, :], y[a])[1]                  # Afrique seule

g = [0, 0, 1, mean(x[a])]                         # écart au capital moyen de l'Afrique
ec, et_e = g'b_l, sqrt(g' * V_l * g)              # (7.5) et (7.6)
chow = ((SCR0 - SCR) / 2) / (SCR / nu)            # (7.7)

C = Float64.(continent .== ["Amérique" "Asie" "Europe" "Océanie"])
b_c, _, SCR_c, nu_c = mco([un C], y)              # (7.2), référence : Afrique
Fc = ((sum(abs2, y .- mean(y)) - SCR_c) / 4) / (SCR_c / nu_c)

et_n = sqrt(V_n[3, 3])
res = ["moy_autres" => b_b[1], "moy_afrique" => mean(y[a]),
       "ecart_brut" => b_b[2], "et_brut" => sqrt(V_b[2, 2]),
       "pourcent" => 100 * (exp(b_b[2]) - 1),     # (7.8)
       "ecart_net" => b_n[3], "et_net" => et_n, "p_net" => queue((b_n[3] / et_n)^2, 1, nu_n),
       "delta0" => b_l[3], "delta1" => b_l[4],
       "pente_afrique" => b_l[2] + b_l[4], "pente_separee" => b_a[2],
       "ecart_moyen" => ec, "et_ecart" => et_e,
       "F_chow" => chow, "p_chow" => queue(chow, 2, nu),
       "europe" => b_c[4], "F_continents" => Fc]
for (c, val) in res
    @printf("%-16s %.10g\n", c, val)
end
