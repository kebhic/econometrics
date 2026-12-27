# Régression quantile, équations (7.1) à (7.10) : méthode exacte du simplexe, courbe d'Engel, plan d'épargne, wilayas et simulation, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270417); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
normales(n) = (v = [u01() for _ in 1:n]; a = sqrt.(-2 * log.(v[1:2:end])); [a .* cos.(2pi * v[2:2:end]); a .* sin.(2pi * v[2:2:end])])
mco(X, y, w = ones(length(y))) = (X' * (X .* w)) \ (X' * (w .* y))
function depart(X, y, w)                                             # p points proches de la droite des moindres carrés, sans répétition
    r = ifelse.(w .> 0, abs.(y - X * mco(X, y, w)), Inf); h = Int[]; Q = Vector{Float64}[]
    for i in sortperm(r)
        z = X[i, :]
        for q in Q; z = z - dot(q, z) * q; end
        if norm(z) > 1e-6 * norm(X[i, :]); push!(h, i); push!(Q, z / norm(z)); end
        length(h) == size(X, 2) && return h
    end
end
function quantile_reg(X, y, tau, w = ones(length(y)))                # minimum exact de (7.4) : la solution passe par p points ; on en change un à la fois
    h = depart(X, y, w); petit = 1e-10 * (1 + maximum(abs.(y)))
    for _ in 1:5000
        I = inv(X[h, :]); b = I * y[h]; u = y - X * b; Z = X * I; v = abs.(u) .<= petit; v[h] .= false; s = w .* (tau .- (u .< 0)); s[h] .= 0; s[v] .= 0; g = Z' * s
        P = max.(Z[v, :], 0); M = max.(-Z[v, :], 0); haut = w[h] * (1 - tau) - g + ((1 - tau) * P + tau * M)' * w[v]; bas = w[h] * tau + g + (tau * P + (1 - tau) * M)' * w[v]      # pente de la perte si la droite monte au point j, et si elle descend
        m = min.(haut, bas); j = argmin(m); m[j] > -1e-9 && return b
        z = haut[j] <= bas[j] ? Z[:, j] : -Z[:, j]; k = (u .* z .> 0) .& (w .> 0) .& .!v; k[h] .= false; k = findall(k); k = k[sortperm(u[k] ./ z[k])]
        h[j] = k[findfirst(>=(0), m[j] .+ cumsum(w[k] .* abs.(z[k])))]                # on avance tant que la perte baisse
    end
end
const z_ = Dict(0.1 => 1.2815515655446004, 0.25 => 0.6744897501960817, 0.5 => 0.0, 0.75 => 0.6744897501960817, 0.9 => 1.2815515655446004)
bord(X, y, tau, j, cote) = quantile_reg([X; (1:size(X, 2) .== j)'], [y; cote * 10], tau, [ones(length(y)); 1e-6])[j]      # s'il y a plusieurs solutions, la plus petite (cote = -1) ou la plus grande (cote = 1) pour le coefficient j
largeur(n, tau) = (z = z_[tau]; f = exp(-z^2 / 2) / sqrt(2pi); min(n^(-1 / 3) * 1.959963985^(2 / 3) * (1.5 * f^2 / (2 * z^2 + 1))^(1 / 3), 0.75 * min(tau, 1 - tau)))
function estimer(X, y, tau)                                          # coefficients, écarts-types (7.6) et inverse de D
    h = largeur(length(y), tau); g = X * (quantile_reg(X, y, tau + h) - quantile_reg(X, y, tau - h)); f = [v > 0 ? 2 * h / v : 0.0 for v in g]; D = inv(X' * (X .* f)); (b = quantile_reg(X, y, tau), s = sqrt.(tau * (1 - tau) * diag(D * (X' * X) * D)), D = D)
end
perte(u, tau) = sum(u .* (tau .- (u .< 0)))
comparer(X, a, b, s, t, j) = (b.b[j] - a.b[j]) / sqrt(a.s[j]^2 + b.s[j]^2 - 2 * (s - s * t) * (a.D * (X' * X) * b.D)[j, j])      # (7.8), s < t
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
lire(f, c) = (M = readdlm(f, ',', header = true); n = vec(M[2]); [Float64.(M[1][:, findfirst(==(k), n)]) for k in c])
const T = (0.1, 0.25, 0.5, 0.75, 0.9); nom_(t) = string(round(Int, 100t))

function exemples()                                                  # cinq nombres, puis quatre points
    y = [1.0, 2, 3, 4, 20]
    for tau in (0.5, 0.75), q in (2, 3, 4, 20); sortir("nombres_" * nom_(tau), ["en_$q" => perte(y .- q, tau)]); end
    x = 1.0:4; y = [1.0, 2, 6, 4]; X = [ones(4) x]; sortir("main", ["mco_pente" => mco(X, y)[2]])
    for i in 1:3, j in i+1:4; b = X[[i, j], :] \ y[[i, j]]; sortir("main_$i$j", ["pente" => b[2], "perte" => perte(y - X * b, 0.5)]); end
    for tau in (0.5, 0.75); b = quantile_reg(X, y, tau); sortir("main_$(nom_(tau))_solution", ["pente" => b[2], "en_4" => b[1] + 4 * b[2], "perte" => perte(y - X * b, tau)]); end
end
exemples()
function engel()                                                     # 235 ménages
    x, y = lire("../donnees/engel.csv", ("revenu", "alimentation")); n = length(y); X = [ones(n) x]; L = [ones(n) log.(x)]; sortir("engel", ["moyenne" => mco(X, y)[2]]); E = Dict()
    for t in T; e = E[t] = estimer(X, y, t); b = e.b; sortir("engel_" * nom_(t), ["constante" => b[1], "pente" => b[2], "ecart" => e.s[2], "sous" => 100 * mean(y .< X * b .- 1e-6), "revenu_500" => b[1] + 500 * b[2], "revenu_2000" => b[1] + 2000 * b[2], "elasticite" => quantile_reg(L, log.(y), t)[2]]); end
    sortir("engel", ["difference" => E[0.9].b[2] - E[0.1].b[2], "z" => comparer(X, E[0.1], E[0.9], 0.1, 0.9, 2)])
    B = zeros(400, 3)                                                # bootstrap : on retire des ménages au hasard, avec remise
    for r in 1:400; w = zeros(n); for _ in 1:n; w[floor(Int, u01() * n)+1] += 1; end; B[r, :] = [quantile_reg(X, y, t, w)[2] for t in (0.1, 0.5, 0.9)]; end
    e = vec(std(B, dims = 1)); sortir("engel_bootstrap", ["ecart_10" => e[1], "ecart_50" => e[2], "ecart_90" => e[3], "ecart_difference" => std(B[:, 3] - B[:, 1])])
end
engel()
function plan()                                                      # 9 275 ménages
    el, y, r, a, m, k = lire("../donnees/epargne.csv", ("eligible", "patrimoine", "revenu", "age", "marie", "taille")); n = length(y); X = [ones(n) el r / 10 r .^ 2 / 1000 a / 10 a .^ 2 / 100 m k]; sortir("plan", ["moyenne" => mco(X, y)[2]]); E = Dict()
    y = y + 1e-4 * [u01() - 0.5 for _ in 1:n]                        # au plus 5 cents par ménage, pour séparer les montants égaux
    for t in T; e = E[t] = estimer(X, y, t); sortir("plan_" * nom_(t), ["effet" => e.b[2], "ecart" => e.s[2]]); end
    sortir("plan", ["z_10_90" => comparer(X, E[0.1], E[0.9], 0.1, 0.9, 2), "z_50_90" => comparer(X, E[0.5], E[0.9], 0.5, 0.9, 2)])
end
plan()
function wilayas()                                                   # 48 wilayas, avec et sans Tipaza
    p, a, c, l, s = lire("../donnees/wilayas.csv", ("population", "analphabetisme", "creations", "littoral", "sud")); y = 1000 * c ./ p; X = [ones(48) a l s]; m = y .< maximum(y); y2 = y + 10 * (y .== maximum(y)); e = estimer(X, y, 0.5)
    sortir("wilayas", ["moyenne" => mco(X, y)[3], "moyenne_sans" => mco(X[m, :], y[m])[3], "moyenne_erreur" => mco(X, y2)[3], "mediane_min" => bord(X, y, 0.5, 3, -1), "mediane_max" => bord(X, y, 0.5, 3, 1), "ecart" => e.s[3], "mediane_sans_min" => bord(X[m, :], y[m], 0.5, 3, -1), "mediane_sans_max" => bord(X[m, :], y[m], 0.5, 3, 1), "mediane_erreur_min" => bord(X, y2, 0.5, 3, -1), "mediane_erreur_max" => bord(X, y2, 0.5, 3, 1), "analphabetisme" => e.b[2], "ecart_analphabetisme" => e.s[2]])
end
wilayas()
function simuler(monde, n, R = 1000)                                 # y = 1 + x + hasard ; pente moyenne et pente médiane égales à 1
    vrai = monde == "eventail" ? 1 + 0.5 * z_[0.9] : 1.0; f = zeros(8)
    for _ in 1:R
        x = [2 * u01() for _ in 1:n]; e = normales(n); y = 1 .+ x + (monde == "eventail" ? 0.5 * (1 .+ x) .* e : e .* [u01() < 0.1 ? 5 : 1 for _ in 1:n]); X = [ones(n) x]; b = mco(X, y)[2]; q = estimer(X, y, 0.5); r = estimer(X, y, 0.9)
        f += [b, (b - 1)^2, q.b[2], (q.b[2] - 1)^2, abs(q.b[2] - 1) < 1.96 * q.s[2], r.b[2], (r.b[2] - vrai)^2, abs(r.b[2] - vrai) < 1.96 * r.s[2]]
    end
    f /= R; sortir("$(monde)_$n", ["moyenne" => f[1], "erreur_moyenne" => sqrt(f[2]), "mediane" => f[3], "erreur_mediane" => sqrt(f[4]), "couverture_mediane" => 100 * f[5], "quantile_90" => f[6], "erreur_90" => sqrt(f[7]), "couverture_90" => 100 * f[8]])
end
for monde in ("eventail", "extremes"), n in (50, 200); simuler(monde, n); end
