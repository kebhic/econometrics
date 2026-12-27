# Comparaison des principes, équations (8.1) à (8.9) : cinq estimations de la même élasticité, test de l'écart, ménages d'Engel, wilayas et simulations, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270418); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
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
largeur(n) = min(n^(-1 / 3) * 1.959963985^(2 / 3) * (1.5 / (2pi))^(1 / 3), 0.375)
function mediane(Z, y)                                               # (8.4) : droite médiane du logarithme ; chaque méthode rend l'estimation et la part de chaque observation (8.5)
    l = log.(y); h = largeur(length(y)); g = Z * (quantile_reg(Z, l, 0.5 + h) - quantile_reg(Z, l, 0.5 - h)); f = [v > 0 ? 2 * h / v : 0.0 for v in g]; b = quantile_reg(Z, l, 0.5); u = l - Z * b; (b = b, p = (Z .* ifelse.(abs.(u) .< 1e-9, 0, 0.5 .- (u .< 0))) * inv(Z' * (Z .* f)))
end
logarithme(Z, y) = (l = log.(y); b = mco(Z, l); (b = b, p = (Z .* (l - Z * b)) * inv(Z' * Z)))
function moments(Z, y, lam)                                          # (8.2) : 0 moindres carrés non linéaires, 1 Poisson, 2 gamma ; on part du logarithme, puis de Poisson
    b = mco(Z, log.(y)); mu(v) = exp.(Z * v)
    for l in (1, lam); for _ in 1:300
        m = mu(b); d = (Z' * (Z .* m .^ (2 - l))) \ (Z' * (m .^ (1 - l) .* (y - m))); d /= max(1, 2 * maximum(abs.(d)))
        if l == 0; for _ in 1:40; sum(abs2, y - mu(b + d)) <= sum(abs2, y - m) * (1 + 1e-12) && break; d /= 2; end; end      # moindres carrés : le pas est coupé en deux tant que la somme des carrés monte
        b += d; maximum(abs.(d)) < 1e-13 && break
    end; end
    m = mu(b); (b = b, p = (Z .* (m .^ (1 - lam) .* (y - m))) * inv(Z' * (Z .* (m .^ (2 - lam) + (lam - 1) * m .^ (1 - lam) .* (y - m)))))
end
const NOMS = ("carres", "poisson", "gamma", "logarithme", "mediane")
methode(k, Z, y) = k == "carres" ? moments(Z, y, 0) : k == "poisson" ? moments(Z, y, 1) : k == "gamma" ? moments(Z, y, 2) : k == "logarithme" ? logarithme(Z, y) : mediane(Z, y)
ecart(p, j) = norm(p[:, j])
comparer(a, b, j) = (a.b[j] - b.b[j]) / ecart(a.p - b.p, j)          # (8.6) et (8.7)
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
lire(f, c) = (M = readdlm(f, ',', header = true); n = vec(M[2]); [Float64.(M[1][:, findfirst(==(k), n)]) for k in c])
function tableau(nom, Z, y, J)
    E = Dict(k => methode(k, Z, y) for k in NOMS)
    for (v, j) in J
        for k in NOMS; sortir("$(nom)_$(v)_$k", ["b" => E[k].b[j], "ecart" => ecart(E[k].p, j)]); end
        for k in NOMS; k == "poisson" || sortir("$(nom)_$v", ["z_$k" => comparer(E[k], E["poisson"], j)]); end
    end
    E
end

function exemples()                                                  # cinq nombres, puis deux groupes
    y = [1.0, 2, 3, 4, 20]; a = y .- 6; b = clamp.(y .- 3.25, -3, 3) / 0.8; d = (a - b) / 5; sortir("main", ["ecart_moyenne" => norm(a) / 5, "ecart_huber" => norm(b) / 5, "difference" => 6 - 3.25, "ecart_difference" => norm(d), "z" => 2.75 / norm(d)])
    A = [1.0, 2, 6]; B = [2.0, 6, 10]; Z = [ones(6) [0, 0, 0, 1, 1, 1]]; y = [A; B]; r(l) = exp(moments(Z, y, l).b[2])                  # trois méthodes donnent le même rapport
    sortir("groupes", ["moyennes" => mean(B) / mean(A), "geometriques" => exp(mean(log.(B)) - mean(log.(A))), "medianes" => median(B) / median(A), "carres" => r(0), "poisson" => r(1), "gamma" => r(2)])
end
exemples()
function gmm(Z, W, y)                                                # plus de conditions que de paramètres : poids optimaux, à partir de Poisson
    n = length(y); b = moments(Z, y, 1).b; h = W .* (y - exp.(Z * b)); V = inv(h' * h / n); D = W' * Z
    for _ in 1:100; m = exp.(Z * b); D = W' * (Z .* m) / n; g = W' * (y - m) / n; b += (D' * V * D) \ (D' * V * g); end
    g = W' * (y - exp.(Z * b)) / n; ["b" => b[2], "ecart" => sqrt(inv(D' * V * D)[2, 2] / n), "J" => n * g' * V * g]
end
function engel()                                                     # 235 ménages, avec et sans le plus riche
    x, y = lire("../donnees/engel.csv", ("revenu", "alimentation")); l = log.(x / 1000); Z = [ones(length(x)) l]; m = x .< maximum(x); E = tableau("engel", Z, y, ["tous" => 2]); sortir("engel_tous", ["z_gamma_logarithme" => comparer(E["gamma"], E["logarithme"], 2)]); tableau("engel", Z[m, :], y[m], ["sans" => 2])
    sortir("engel_tous_gmm", gmm(Z, [Z l .^ 2], y)); sortir("engel_sans_gmm", gmm(Z[m, :], [Z l .^ 2][m, :], y[m]))
end
engel()
function wilayas()                                                   # 48 wilayas : nombre d'entreprises créées
    p, a, c = lire("../donnees/wilayas.csv", ("population", "analphabetisme", "creations")); tableau("wilayas", [ones(48) log.(p / 1e6) a / 10], c, ["population" => 2, "analphabetisme" => 3])
end
wilayas()
function simuler(monde, n = 200, R = 1000)                           # quatre mondes, élasticité vraie 0,8
    f = zeros(11)
    for _ in 1:R
        l = [2 * u01() for _ in 1:n]; e = normales(n); m = exp.(1 .+ 0.8 * l); s = 0.2 .+ 0.3 * l
        y = monde == "multiplie" ? m .* exp.(0.5 * e .- 0.125) : monde == "ajoute" ? max.(m + 0.6 * e, 0.01) : monde == "change" ? m .* exp.(s .* e - s .^ 2 / 2) : m .* exp.(0.2 * e .- 0.02) .* [u01() < 0.05 ? 10 : 1 for _ in 1:n]
        Z = [ones(n) l]; E = [methode(k, Z, y) for k in NOMS]; b = [q.b[2] for q in E]; f += [b; (b .- 0.8) .^ 2; abs(comparer(E[4], E[2], 2)) > 1.96]
    end
    f /= R; sortir("$(monde)_moyenne", collect(zip(NOMS, f[1:5]))); sortir("$(monde)_erreur", collect(zip(NOMS, sqrt.(f[6:10])))); sortir(monde, ["rejet_ecart" => 100 * f[11]])
end
for monde in ("multiplie", "ajoute", "change", "extremes"); simuler(monde); end
function chercher(n = 100, R = 2000)                                 # aucun effet : combien de fois trouve-t-on un effet « significatif » ?
    f = zeros(5)
    for _ in 1:R
        l = [2 * u01() for _ in 1:n]; y = exp.(1 .+ 0.8 * normales(n)); Z = [ones(n) l]; f += accumulate(max, [(q = methode(k, Z, y); Float64(abs(q.b[2]) > 1.96 * ecart(q.p, 2))) for k in ("poisson", "logarithme", "mediane", "gamma", "carres")])
    end
    sortir("recherche", ["essais_$k" => 100 * f[k] / R for k in 1:5])
end
chercher()
