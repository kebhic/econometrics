# Multicolinéarité, équations (1.2) à (1.6), bibliothèque standard
using LinearAlgebra, Statistics, DelimitedFiles, Printf

d, _ = readdlm("../donnees/longley.csv", ',', Float64, header = true)
y = d[:, 2]
X = d[:, [3, 4, 5, 6, 7, 1]]                      # PNB, prix, chômeurs, armée, population, année

function mco(X, y)                                # variables centrées, décomposition QR
    Xc, yc = X .- mean(X, dims = 1), y .- mean(y)
    F = qr(Xc); b = F.R \ (Matrix(F.Q)'yc); e = yc - Xc * b; Ri = inv(F.R)
    nu = length(y) - size(X, 2) - 1
    (b = b, SCR = e'e, nu = nu, V = e'e / nu * Ri * Ri')
end
vif(X) = diag(inv(cor(X)))                        # (1.4)
function queue(f, q, nu; N = 4000)                # P(F > f), volume D-REG, chapitre 6
    function aire(a)
        t = range(a, pi / 2, length = N + 1)
        g = sin.(t).^(q - 1) .* abs.(cos.(t)).^(nu - 1)
        step(t) / 3 * (g[1] + g[end] + 4sum(g[2:2:end-1]) + 2sum(g[3:2:end-2]))
    end
    aire(atan(sqrt(q * f / nu))) / aire(0.0)
end

m, v = mco(X, y), vif(X)
l = eigvals(Symmetric(cor(X)))                    # valeurs propres
trois = [1, 3, 4]                                 # PNB, chômeurs, armée
m3 = mco(X[:, trois], y)
F3 = ((m3.SCR - m.SCR) / 3) / (m.SCR / m.nu)      # faut-il garder les trois autres ?
s62 = mco(X[1:end-1, :], y[1:end-1])              # sans l'année 1962

# Production de 144 pays : l'effet total est plus précis que chaque effet
p, _ = readdlm("../donnees/production_2019.csv", ',', header = true)
P = log.(Float64.(p[:, [4, 5, 6]]))
g = mco(P, log.(Float64.(p[:, 3])))
a, w = [1, 1, 0], [1, -1, 0]

res = ["vif_pnb" => v[1], "vif_annee" => v[6], "vif_armee" => v[4],
       "kappa" => sqrt(maximum(l) / minimum(l)),  # (1.6)
       "pnb_6" => m.b[1], "et_6" => sqrt(m.V[1, 1]), "pnb_3" => m3.b[1], "et_3" => sqrt(m3.V[1, 1]),
       "vif_3" => vif(X[:, trois])[1],
       "F_trois" => F3, "p_trois" => queue(F3, 3, m.nu),
       "popul" => m.b[5], "popul_62" => s62.b[5],
       "vif_capital" => vif(P)[1], "capital" => g.b[1], "et_capital" => sqrt(g.V[1, 1]),
       "et_emploi" => sqrt(g.V[2, 2]), "somme" => a'g.b,
       "et_somme" => sqrt(a' * g.V * a),          # (1.5)
       "et_ecart" => sqrt(w' * g.V * w)]
for (nom, val) in res
    @printf("%-16s %.10g\n", nom, val)
end
