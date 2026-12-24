# ARIMA et SARIMA, équations (4.1) à (4.12) : indice des prix à Alger, saison et mois de Ramadan, bibliothèque standard
using Dates, DelimitedFiles, LinearAlgebra, Printf, Statistics

d = readdlm("../donnees/algerie_mensuel.csv", ',', Float64, header = true)[1]; an = Int.(d[:, 1]); mois = Int.(d[:, 2]); ipc = d[:, 3]; y = 100 * log.(ipc); n = length(y)
lune(a, m) = 1 + (59 * (m - 1) + 1) ÷ 2 + 354 * (a - 1) + (3 + 11 * a) ÷ 30 + 1948439                                                  # jour julien du 1er du mois lunaire m, calendrier musulman arithmétique (4.10)
debut = [Dates.value(Date(a, m)) + 1721425 for (a, m) in zip(an, mois)]; fin = [Dates.value(Date(a, m) + Month(1)) + 1721425 for (a, m) in zip(an, mois)]
function part(m)                                                     # part du mois lunaire m tombée dans chaque mois civil
    r = zeros(n)
    for h in 1420:1449
        i = lune(h, m); j = lune(h + m ÷ 12, m % 12 + 1); r += max.(0, min.(fin, j) - max.(debut, i)) / (j - i)
    end
    r
end
function poids(b, forme)                                             # poids des chocs (1 + theta L)(1 + Theta L^12), et leurs dérivées
    r, s = 'r' in forme, 's' in forme; t = r ? b[1] : 0.0; T = s ? b[end] : 0.0; v(i, a) = (g = zeros(14); g[i] = a; g); D = Vector{Float64}[]
    r && push!(D, v([2, 14], [1, T])); s && push!(D, v([13, 14], [1, t])); v([1, 2, 13, 14], [1, t, T, t * T]), D
end
bande(g, m) = [abs(i - j) < 14 ? g[abs(i-j)+1] : 0.0 for i in 1:m, j in 1:m]                                                             # matrice des autocovariances d'un MA(13)
croise(a, b) = [a[1:14-k]'b[k+1:14] for k in 0:13]
diff2(v) = v[14:end] - v[13:end-1] - v[2:end-12] + v[1:end-13]       # différence simple et saisonnière (4.4)
function niveau(b, forme, w, X)                                      # vraisemblance exacte (4.8), avec coefficient des régresseurs concentré
    m = length(w); c, D = poids(b, forme); C = cholesky(Symmetric(bande(croise(c, c), m))).L; I = inv(Symmetric(C * C')); q = sq = Float64[]; e = w
    if size(X, 2) > 0; A = X' * I * X; q = A \ (X' * I * w); e = w - X * q; end
    u = I * e; s2 = e'u / m; size(X, 2) > 0 && (sq = sqrt.(s2 * diag(inv(A))))
    (l = -m / 2 * (log(2π * s2) + 1) - sum(log.(diag(C))), s2 = s2, u = u, I = I, C = C, e = e, q = q, sq = sq, c = c, D = D)
end
function sarima(w, forme, X = zeros(length(w), 0))                   # score de Fisher (4.9)
    m = length(w); p = length(forme); b = fill(-0.3, p); f = niveau(b, forme, w, X); H = zeros(p, p)
    for _ in 1:(p > 0 ? 200 : 0)
        M = [f.I * bande(croise(g, f.c) + croise(f.c, g), m) for g in f.D]; t = [LinearAlgebra.tr(a) for a in M]
        g = [f.e' * a * f.u / (2 * f.s2) for a in M] - t / 2; H = [sum(a .* c') / 2 for a in M, c in M] - t * t' / (2m); s = H \ g; pas = 1.0
        while maximum(abs.(b + pas * s)) >= 1 || niveau(b + pas * s, forme, w, X).l < f.l - 1e-10; pas /= 2; end
        b += pas * s; f = niveau(b, forme, w, X)
        maximum(abs.(s)) < 1e-12 && break
    end
    k = 1 + p + size(X, 2); merge(f, (b = b, se = p > 0 ? sqrt.(diag(inv(H))) : Float64[], aic = -2 * f.l + 2k, bic = -2 * f.l + k * log(m)))
end
function prevoir(f, z, H, xf = zeros(H))                             # prévision de y à 1, ..., H mois (4.5)
    m = length(f.u); g = croise(f.c, f.c); z = copy(z); q = isempty(f.q) ? 0.0 : f.q[1]
    for h in 1:H; push!(z, z[end] + z[end-11] - z[end-12] + sum(g[m+h-i+1] * f.u[i] for i in m+h-13:m) + xf[h] * q); end
    z[end-H+1:end]
end
acf(v, m) = (c = v .- mean(v); [c[l+1:end]'c[1:end-l] for l in 1:m] / c'c)
function ljung(e, m, k)                                              # test global des résidus, m - k degrés, m - k pair
    N = length(e); q = N * (N + 2) * sum(acf(e, m) .^ 2 ./ (N .- (1:m))); q, exp(-q / 2) * sum((q / 2)^i / factorial(i) for i in 0:(m-k)÷2-1)
end
sortir(nom, t) = for (c, val) in t; @printf("%-20s %.10g\n", "$(nom)_$c", val); end
x = diff(y); w = diff2(y); r = acf(w, 13); X = reshape(diff2(part(9)), :, 1)
sortir("main", ["copie" => 1.6, "moyenne" => (1.6 + 1.0 + 0.4) / 3, "lisse" => 0.4 * 1.6 + 0.6 * (0.4 * 1.0 + 0.6 * 0.4), "psi12" => 1.4, "var12" => 12, "var13" => 12 + 1.4^2])     # calcul à la main
sortir("differences", ["sd_y" => std(y), "sd_x" => std(x), "sd_w" => std(w), "n" => length(w), "r1" => r[1], "r12" => r[12], "r13" => r[13], "x12" => acf(x, 13)[12]])
M = ["aucun" => sarima(w, ""), "regulier" => sarima(w, "r"), "saison" => sarima(w, "s"), "deux" => sarima(w, "rs"), "ramadan" => sarima(w, "s", X)]
for (nom, f) in M
    e = f.C \ f.e; a, b = ljung(e, 13, 1), ljung(e, 25, 1)
    sortir(nom, [["aic" => f.aic, "bic" => f.bic, "sigma" => sqrt(f.s2), "q13" => a[1], "p13" => a[2], "q25" => b[1], "p25" => b[2], "r13" => acf(e, 13)[13]]; ["b$i" => f.b[i] for i in eachindex(f.b)]; ["se$i" => f.se[i] for i in eachindex(f.b)]])
end
sortir("ramadan", ["effet" => M[5][2].q[1], "se_effet" => M[5][2].sq[1]])
sortir("placebo", ["t$k" => (f = sarima(w, "s", reshape(diff2(part(k)), :, 1)); f.q[1] / f.sq[1]) for k in 1:12])                      # placebo : les douze mois lunaires
f = sarima(w[1:251], "s", X[1:251, :]); g = prevoir(f, y[1:264], 12, X[252:263, 1]); s = sqrt.(f.s2 * (1:12))                          # 2024 prévue fin 2023
sortir("an2024", ["prevu" => exp(g[12] / 100), "vrai" => ipc[276], "bas" => exp((g[12] - 1.96 * s[12]) / 100), "haut" => exp((g[12] + 1.96 * s[12]) / 100), "infl_prevue" => 100 * (exp((g[12] - y[264]) / 100) - 1), "infl_vraie" => 100 * (ipc[276] / ipc[264] - 1), "dedans" => sum(abs.(y[265:276] - g) .< 1.96 * s)])
function dehors()                                                    # hors échantillon : 2019 à 2024, coefficients réestimés chaque année
    E = Dict(h => Vector{Float64}[] for h in (1, 3, 12)); A = Dict(1 => 0, 3 => 0, 12 => 0); fs = fr = [0.0]
    for t in 204:n-1
        j = 1:t-13; (t - 204) % 12 == 0 && (fs = sarima(w[j], "s").b; fr = sarima(w[j], "s", X[j, :]).b)
        H = min(12, n - t); a = niveau(fs, "s", w[j], zeros(t - 13, 0)); b = niveau(fr, "s", w[j], X[j, :]); m = [mean(x[1:t-1][mois[2:t] .== k]) for k in 1:12]
        P = [prevoir(a, y[1:t], H), prevoir(b, y[1:t], H, X[t-13 .+ (1:H), 1]), y[t] .+ cumsum(m[mod.(mois[t] .+ (0:H-1), 12) .+ 1]), y[t] .+ mean(x[1:t-1]) * (1:H), y[t-12 .+ (1:H)] .+ y[t] .- y[t-12]]
        for h in (1, 3, 12)
            h <= H && (push!(E[h], [y[t+h] - p[h] for p in P]); A[h] += abs(E[h][end][2]) < 1.96 * sqrt(b.s2 * h))
        end
    end
    for h in (1, 3, 12)
        sortir("dehors$h", [["sarima", "ramadan", "mois", "derive", "copie"] .=> sqrt.(mean([e .^ 2 for e in E[h]])); "n" => length(E[h]); h == 3 ? [] : ["dedans" => A[h] / length(E[h])]])
    end
end
dehors()
