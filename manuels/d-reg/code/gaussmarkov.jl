# Théorème de Gauss-Markov, équations (5.3) à (5.7), bibliothèque standard
using LinearAlgebra, Statistics, DelimitedFiles, Printf

m, _ = readdlm("../donnees/engel.csv", ',', Float64, header = true)
m = m[sortperm(m[:, 1]), :]
x, y = m[:, 1], m[:, 2]
n = length(x)

# Trois pentes linéaires en y : trois listes de poids
w_mco = (x .- mean(x)) ./ sum(abs2, x .- mean(x))
w_extreme = [-1; zeros(n - 2); 1] ./ (x[end] - x[1])
h = n ÷ 2
w_groupes = [-ones(h); zeros(n - 2h); ones(h)]
w_groupes ./= sum(x[end-h+1:end]) - sum(x[1:h])
W = [w_mco w_extreme w_groupes]

pente = W'y                                       # estimations
@assert all(abs.(sum(W, dims = 1)) .< 1e-9) && all(abs.(W'x .- 1) .< 1e-9)   # (5.3)
v = vec(sum(abs2, W, dims = 1))                   # variance / sigma^2
d = w_groupes - w_mco

# Si V(u_i | x) est proportionnelle à x_i^2 : moindres carrés pondérés
X, P = [ones(n) x], Diagonal(1 ./ x.^2)
A = inv(X'X)
V_mco = A * (X' * Diagonal(x.^2) * X) * A         # (5.6)
V_mcp = inv(X' * P * X)                           # (5.7)
b_mcp = V_mcp * (X' * (P * y))

res = ["pente_mco" => pente[1], "pente_extreme" => pente[2], "pente_groupes" => pente[3],
       "rapport_extreme" => v[2] / v[1], "rapport_groupes" => v[3] / v[1],
       "pythagore" => (v[1] + d'd) / v[3],        # (5.5)
       "constante_mcp" => b_mcp[1], "pente_mcp" => b_mcp[2],
       "rapport_mco_mcp" => V_mco[2, 2] / V_mcp[2, 2]]
for (nom, val) in res
    @printf("%-16s %.10g\n", nom, val)
end
