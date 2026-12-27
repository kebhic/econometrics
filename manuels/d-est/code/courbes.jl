# Moindres carrés non linéaires, équations (6.1) à (6.9) : deux points, courbe d'Engel, fonction de production CES, durée d'un cycle et simulation, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270416); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
normales(n) = (v = [u01() for _ in 1:n]; a = sqrt.(-2 * log.(v[1:2:end])); [a .* cos.(2pi * v[2:2:end]); a .* sin.(2pi * v[2:2:end])])
function ajuster(f, y, t, finir = 60)                                          # f(t) rend la courbe m et ses dérivées M ; pas amortis (6.6), puis Gauss-Newton (6.5)
    l = 1e-3; m, M = f(t); u = y - m; S = dot(u, u)
    for _ in 1:500
        A = M' * M; pas = (A + l * Diagonal(diag(A))) \ (M' * u); m1, M1 = f(t + pas); u1 = y - m1; S1 = dot(u1, u1)
        if S1 < S; t = t + pas; m, M, u, S = m1, M1, u1, S1; l /= 10; all(abs.(pas) .< 1e-7 * (1 .+ abs.(t))) && break; elseif l > 1e12; break; else; l *= 10; end
    end
    for _ in 1:finir; m, M = f(t); t = t + (M' * M) \ (M' * (y - m)); end
    m, M = f(t); u = y - m; I = inv(M' * M); X = M .* u; e(V) = sqrt.(diag(V)); (t = t, S = dot(u, u), e = e(I * dot(u, u) / (length(y) - length(t))), r = e(I * (X' * X) * I), I = I)      # (6.4)
end
puissance(x) = t -> (p = x .^ t[2]; (t[1] * p, [p (t[1] * p .* log.(x))]))
mco(y, X) = (b = (X' * X) \ (X' * y); (b = b, S = sum((y - X * b) .^ 2)))
couper(f, a, b) = (for _ in 1:60; c = (a + b) / 2; (f(a) > 0) == (f(c) > 0) ? (a = c) : (b = c); end; (a + b) / 2)      # f change de signe entre a et b
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
lire(f, c) = (M = readdlm(f, ',', header = true); n = vec(M[2]); [Float64.(M[1][:, findfirst(==(k), n)]) for k in c])

function deuxpoints()                                                # deux points, y = x^t : trois pas de Gauss-Newton à partir de 1
    x = [2.0, 4]; y = [3.0, 8]; t = 1.0; pas(t) = (m = x .^ t; M = m .* log.(x); dot(M, y - m) / dot(M, M))
    for i in 0:3; sortir("main_$i", ["theta" => t, "somme" => sum((y - x .^ t) .^ 2), "pas" => pas(t)]); t += pas(t); end
    for _ in 1:100; t += pas(t); end; sortir("main", ["theta" => t, "somme" => sum((y - x .^ t) .^ 2), "logarithme" => dot(log.(x), log.(y)) / dot(log.(x), log.(x))])
end
deuxpoints()
function engel()                                                     # 235 ménages : dépense alimentaire = a revenu^b
    x, y = lire("../donnees/engel.csv", ("revenu", "alimentation")); x /= 1000; n = length(y); q = ajuster(puissance(x), y, [500.0, 1]); j = x .< maximum(x)
    sortir("engel", ["a" => q.t[1], "b" => q.t[2], "ecart_b" => q.e[2], "robuste_b" => q.r[2], "somme" => q.S / 1e6, "somme_droite" => mco(y, [ones(n) x]).S / 1e6, "log_b" => mco(log.(y), [ones(n) log.(x)]).b[2], "sans_riche" => ajuster(puissance(x[j]), y[j], [500.0, 1]).t[2]])
end
engel()
function ces(k, rho = nothing)                                       # (6.8), en logarithme ; rho fixé si on le donne
    t -> (r = rho === nothing ? t[3] : rho; p = k .^ r; q = t[2] * p .+ 1 .- t[2]; M = [ones(length(k)) ((p .- 1) ./ (r * q))]; rho === nothing && (M = [M (t[2] * p .* log.(k) ./ (r * q) - log.(q) / r^2)]); (t[1] .+ log.(q) / r, M))
end
function production(n = 144)                                         # 144 pays : fonction CES
    pib, cap, emp, hum = lire("../donnees/production_2019.csv", ("pib", "capital", "emploi", "capital_humain")); cor(I) = I[1, 2] / sqrt(I[1, 1] * I[2, 2])
    for (nom, L) in (("ces", emp), ("humain", emp .* hum))
        y = log.(pib ./ L); k = cap ./ L; g = exp(mean(log.(k))); cd = mco(y, [ones(n) log.(k)]); q = ajuster(ces(k / g), y, [mean(y), 0.5, 0.5]); r = q.t[3]; w = 1.9769315 * q.e[3] / (1 - r); f(z) = ajuster(ces(k / g, z), y, [mean(y), q.t[2]]).S - q.S * (1 + 1.9769315^2 / (n - 3))      # intervalle (6.7)
        sortir(nom, ["cobb_douglas" => cd.b[2], "somme_cd" => cd.S, "delta" => q.t[2], "ecart_delta" => q.e[2], "rho" => r, "ecart_rho" => q.e[3], "robuste_rho" => q.r[3], "somme" => q.S, "F" => (cd.S - q.S) / (q.S / (n - 3)), "sigma" => 1 / (1 - r), "ecart_sigma" => q.e[3] / (1 - r)^2, "sigma_bas" => 1 / (1 - couper(f, r - 0.81, r)), "sigma_haut" => 1 / (1 - couper(f, r, r + 0.81)), "wald_bas" => (1 - w) / (1 - r), "wald_haut" => (1 + w) / (1 - r), "correlation" => cor(q.I)])
        q = ajuster(ces(k), y, [mean(y), 0.5, 0.5]); sortir("$(nom)_brut", ["delta" => q.t[2], "ecart_delta" => q.e[2], "rho" => q.t[3], "somme" => q.S, "correlation" => cor(q.I)])
    end
end
production()
function durees()                                                    # un cycle de 20 trimestres, observé 80 trimestres
    T = collect(1:80); y = cos.(2pi * T / 20) + 0.8 * normales(80); base(p) = (a = 2pi * T / p; [ones(80) cos.(a) sin.(a)]); cycle(t) = (a = 2pi * T / t[4]; B = base(t[4]); (B * t[1:3], [B ((t[2] * sin.(a) - t[3] * cos.(a)) .* a / t[4])]))
    P = (80:800) / 10; S = [mco(y, base(p)).S for p in P]; sortir("cycle", ["minima" => sum(S[i] < S[i-1] && S[i] < S[i+1] for i in 2:length(P)-1), "meilleur" => P[argmin(S)], "somme_meilleur" => minimum(S), "somme_constante" => sum((y .- mean(y)) .^ 2)])      # concentration : la somme selon la durée seule
    pente(p) = ((m, M) = cycle([mco(y, base(p)).b; p]); dot(M[:, 4], y - m))      # nulle au fond d'une vallée
    for p in (10, 14, 18, 24, 30, 45); t = ajuster(cycle, y, [mco(y, base(p)).b; p], 0).t[4]; t = couper(pente, t - 0.3, t + 0.3); sortir("depart_$p", ["duree" => t, "somme" => mco(y, base(t)).S]); end
end
durees()
function simuler(monde, n, R = 2000)                                 # y = 2 x^0,8, avec une erreur ajoutée ou multipliée
    f = zeros(6); q = n == 20 ? 2.1009220 : 1.9844675
    for _ in 1:R
        x = [0.5 + 3.5 * u01() for _ in 1:n]; e = normales(n); y = monde == "ajoutee" ? max.(2 * x .^ 0.8 + 0.3 * e, 0.01) : 2 * x .^ 0.8 .* exp.(0.3 * e); r = ajuster(puissance(x), y, [1.0, 1]); b = mco(log.(y), [ones(n) log.(x)]).b[2]; h = r.t[2] - 0.8; f += [r.t[2], h^2, abs(h) < q * r.e[2], abs(h) < q * r.r[2], b, (b - 0.8)^2]
    end
    f /= R; sortir("$(monde)_$n", ["courbe" => f[1], "erreur_courbe" => sqrt(f[2]), "couverture" => 100 * f[3], "couverture_robuste" => 100 * f[4], "logarithme" => f[5], "erreur_logarithme" => sqrt(f[6])])
end
for monde in ("ajoutee", "multipliee"), n in (20, 100); simuler(monde, n); end
