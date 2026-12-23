# Autocorrélation, équations (3.4) à (3.8), bibliothèque standard
using LinearAlgebra, Statistics, DelimitedFiles, Printf

d, _ = readdlm("../donnees/algerie_mensuel.csv", ',', Float64, header = true)
annuel(v) = 100 * (log.(v[13:end]) - log.(v[1:end-12]))        # variation sur douze mois, en %
infl, monnaie = annuel(d[:, 3]), annuel(d[:, 4])
n = length(infl)

function hac(X, e, L)                                          # (3.6), Newey et West
    A, z = inv(X'X), X .* e
    S = z'z
    for l in 1:L
        G = z[l+1:end, :]' * z[1:end-l, :]
        S += (1 - l / (L + 1)) * (G + G')
    end
    A * S * A
end
retard(e, l) = [zeros(l); e[1:end-l]]

X = [ones(n) monnaie]
b = X \ infl; e = infl - X * b; SCR = e'e
et_cl = sqrt(SCR / (n - 2) * inv(X'X)[2, 2])
et = [sqrt(hac(X, e, L)[2, 2]) for L in (0, 4, 12, 24)]
rho = [e'retard(e, l) / SCR for l in (1, 6, 12)]               # (3.7)
Z = [X retard(e, 1) retard(e, 2)]
r = e - Z * (Z \ e)

un, m = ones(n, 1), mean(infl)                                 # inflation moyenne
res = ["obs" => n, "pente" => b[2], "et_classique" => et_cl, "et_hc0" => et[1], "et_nw4" => et[2],
       "et_nw12" => et[3], "et_nw24" => et[4], "t_classique" => b[2] / et_cl, "t_nw12" => b[2] / et[3],
       "rho1" => rho[1], "rho6" => rho[2], "rho12" => rho[3],
       "durbin_watson" => sum(abs2, diff(e)) / SCR,
       "breusch_godfrey" => n * (1 - r'r / SCR),               # (3.8)
       "moyenne" => m, "et_moy_cl" => std(infl) / sqrt(n),
       "et_moy_nw12" => sqrt(hac(un, infl .- m, 12)[1, 1])]
for (nom, val) in res
    @printf("%-16s %.10g\n", nom, val)
end
