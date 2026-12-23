# Inférence, équations (6.4) à (6.11), bibliothèque standard
using LinearAlgebra, DelimitedFiles, Printf

p, nom = readdlm("../donnees/production_2019.csv", ',', header = true)
col(c) = p[:, findfirst(==(c), vec(nom))]
lg(c) = log.(Float64.(col(c)))
y = lg("pib")
X = [ones(length(y)) lg("capital") lg("emploi") lg("capital_humain")]
n, k = size(X); nu = n - k

function queue(f, q, nu; N = 4000)                # P(F > f), équation (6.9)
    function aire(a)                              # méthode de Simpson
        t = range(a, pi / 2, length = N + 1)
        g = sin.(t).^(q - 1) .* abs.(cos.(t)).^(nu - 1)
        step(t) / 3 * (g[1] + g[end] + 4sum(g[2:2:end-1]) + 2sum(g[3:2:end-2]))
    end
    aire(atan(sqrt(q * f / nu))) / aire(0.0)
end

function critique(alpha, nu)                      # seuil bilatéral, par dichotomie
    a, b = 0.0, 1000.0
    for _ in 1:80
        c = (a + b) / 2
        queue(c^2, 1, nu) > alpha ? (a = c) : (b = c)
    end
    (a + b) / 2
end

function mco(X, y)
    A = inv(X'X); b = A * (X'y); e = y - X * b
    A, b, e, e'e, sqrt.(e'e / (size(X, 1) - size(X, 2)) .* diag(A))
end

A, b, e, SCR, et = mco(X, y)
s2 = SCR / nu
HC1 = n / nu * A * (X' * Diagonal(e.^2) * X) * A

# Student : le capital humain a-t-il un effet ?
t_cl = b[4] / et[4]                               # (6.4)
t_rb = b[4] / sqrt(HC1[4, 4])                     # (6.11)
crit = critique(0.05, nu)

# Rendements constants : capital + emploi = 1
a = [0, 1, 1, 0]
som, et_s = a'b, sqrt(s2 * a' * A * a)

# Fisher : rendements constants ET aucun effet du capital humain
SCR0 = mco([ones(n) X[:, 2] - X[:, 3]], y - X[:, 3])[4]
F2 = ((SCR0 - SCR) / 2) / s2                      # (6.6)
R = [a'; [0 0 0 1]]
d = R * b - [1, 0]
Fw = d' * ((s2 * R * A * R') \ d) / 2             # (6.7)

v = String.(col("iso")) .!= "VEN"                 # sans le Venezuela
sv = mco(X[v, :], y[v])
res = ["humain" => b[4], "et" => et[4], "t" => t_cl, "p_valeur" => queue(t_cl^2, 1, nu),
       "critique" => crit, "ic_bas" => b[4] - crit * et[4], "ic_haut" => b[4] + crit * et[4],
       "t_robuste" => t_rb, "p_robuste" => queue(t_rb^2, 1, nu),
       "somme" => som, "et_somme" => et_s, "p_somme" => queue(((som - 1) / et_s)^2, 1, nu),
       "F_scr" => F2, "F_wald" => Fw, "p_F" => queue(F2, 2, nu),
       "humain_sans_ven" => sv[2][4], "et_sans_ven" => sv[5][4]]
for (c, val) in res
    @printf("%-16s %.10g\n", c, val)
end
