# Projections locales, équations (4.1) à (4.10) : une série à la main, puis pétrole, monnaie et prix en Algérie, et deux simulations, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270504); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
normales(n) = (v = [u01() for _ in 1:2cld(n, 2)]; a = sqrt.(-2 * log.(v[1:2:end])); [a .* cos.(2pi * v[2:2:end]); a .* sin.(2pi * v[2:2:end])][1:n])
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
function var_(Y, D, p)                                               # le VAR du chapitre 1
    n, k = size(Y); d = size(D, 2); Z = hcat(D[p+1:n, :], (Y[p+1-i:n-i, :] for i in 1:p)...); y = Y[p+1:n, :]; B = (Z' * Z) \ (Z' * y); U = y - Z * B
    (B = B, U = U, V = U' * U / (n - p - size(Z, 2)), A = [Matrix(B[d+k*(i-1)+1:d+k*i, :]') for i in 1:p])
end
function effet_var(m, H, cumul = true)                               # le VAR structurel du chapitre 3 : une hausse de 1 de la série 1, qui passe d'abord ; la ligne 1 est la date du choc
    A = m.A; b = m.V[:, 1] / m.V[1, 1]; R = [Matrix(1.0I, length(b), length(b))]; for h in 1:H; push!(R, sum(A[i] * R[h+1-i] for i in 1:min(h, length(A)))); end
    T = reduce(vcat, [(M * b)' for M in R]); cumul ? cumsum(T, dims = 1) : T
end
function locale(Y, D, i, h, p; cumul = true, garde = trues(size(Y, 1)), signe = false)      # (4.2) : la série i, h dates plus tard, sur la série 1 d'aujourd'hui et p retards de toutes les séries
    n = size(Y, 1); t = [s for s in p+1:n-h if garde[s]]; C = [0; cumsum(Y[:, i])]; y = cumul ? C[t.+h.+1] - C[t] : Y[t.+h, i]      # (4.4)
    X = hcat(Y[t, 1], (signe ? [min.(Y[t, 1], 0)] : [])..., D[t, :], (Y[t.-r, :] for r in 1:p)...); I_ = inv(X' * X); b = I_ * (X' * y); u = y - X * b; N, m = size(X)
    w = X * I_[:, 1:2] .* u; r = w ./ (1 .- vec(sum(X * I_ .* X, dims = 2))); s = w[:, 1]; L = h + 1; nw = s's + 2sum((1 - q / (L + 1)) * (s[q+1:N]' * s[1:N-q]) for q in 1:L)      # (4.7), (4.8)
    (b = b[1], ecart = norm(r[:, 1]), simple = sqrt(u'u / (N - m) * I_[1, 1]), nw = sqrt(nw * N / (N - m)), n = N, d = b[2], ecart_d = norm(r[:, 2]))
end
function exemple()                                                   # à la main : huit chocs, puis dix dates
    x = [1, -1, 1, 1, 1, -1, -1, -1]; y = [2, -1, 1, 3, 3, 0, -3, -3, -2, -1]; for h in 0:2; z = y[h+1:h+8]; sortir("main_$h", ["somme" => x'z, "effet" => x' * (z .- mean(z)) / x'x]); end
    for h in (1, 4, 8); a = h * 0.5^(h - 1) * sqrt(0.75); b = sqrt((1 - 0.25^h) / 0.75); sortir("prudence_$h", ["var" => a, "locale" => b, "rapport" => b / a]); end      # (4.9)
end
saisons(n) = [ones(n) [(t % 4 == j) - 0.25 for t in 1:n, j in 1:3]]
function donnees()
    M = readdlm("../donnees/algerie_petrole.csv", ',', header = true)[1]; q(j) = reshape(Float64.(M[:, j]), 3, :); diff(100 * log.([vec(mean(q(3), dims = 1)) q(4)[3, :] vec(mean(q(5), dims = 1))]), dims = 1)
end
function algerie(Y)                                                  # un choc de 10 % sur le pétrole
    n = size(Y, 1); D = saisons(n); m = var_(Y, D, 2); V = 10effet_var(m, 8)
    for (i, a) in ((2, "monnaie"), (3, "prix")), h in 0:8; r = locale(Y, D, i, h, 2); sortir("$(a)_$h", ["var" => V[h+1, i], "locale" => 10r.b, "ecart" => 10r.ecart, "bas" => 10(r.b - 1.96r.ecart), "haut" => 10(r.b + 1.96r.ecart), "dates" => r.n]); end
    for h in (1, 4, 8); r = locale(Y, D, 2, h, 2); sortir("trois_ecarts_$h", ["simple" => 10r.simple, "robuste" => 10r.ecart, "newey_west" => 10r.nw]); end
    for p in 1:4; v = 10effet_var(var_(Y, D, p), 8); for h in (4, 8); sortir("retards_$p", ["var_$h" => v[h+1, 2], "locale_$h" => 10locale(Y, D, 2, h, p).b]); end; end
    t = 1:n; for (a, g) in (("sans_crise", (t .< 27) .| (t .> 30)), ("avant_2014", t .< 50), ("depuis_2014", t .>= 50)), h in (1, 4); r = locale(Y, D, 2, h, 2; garde = g); sortir("periode_$(a)_$h", ["effet" => 10r.b, "ecart" => 10r.ecart, "dates" => r.n]); end
    signe(nom, r) = sortir("signe_" * nom, ["hausse" => 10r.b, "baisse" => 10(r.b + r.d), "difference" => 10r.d, "ecart" => 10r.ecart_d, "z" => r.d / r.ecart_d])      # (4.10)
    for (i, a) in ((2, "monnaie"), (3, "prix")), h in (1, 4, 8); signe("$(a)_$h", locale(Y, D, i, h, 2; signe = true)); end
    for (a, g) in (("sans_crise", (t .< 27) .| (t .> 30)), ("avant_2014", t .< 50), ("depuis_2014", t .>= 50)); signe("prix_4_" * a, locale(Y, D, 3, 4, 2; garde = g, signe = true)); end
    for p in (1, 3, 4); signe("prix_4_retards_$p", locale(Y, D, 3, 4, p; signe = true)); end
    m, V
end
function resume(S, v, noms)                                          # moyenne, dispersion, erreur typique et couverture, à partir de 1 000 histoires
    for j in eachindex(noms)
        for (k, a) in ((1, "var"), (2, "locale")); e = S[3j-3+k, :]; sortir("$(noms[j])_$a", ["moyenne" => mean(e), "dispersion" => std(e, corrected = false), "erreur" => sqrt(mean((e .- v[j]) .^ 2))]); end
        sortir(noms[j], ["vrai" => v[j], "couverture" => 100mean(abs.(S[3j-1, :] .- v[j]) .< 1.96S[3j, :])])
    end
end
function juste(m, L, X)                                              # premier monde : le VAR(2) estimé est vrai
    e = reshape(normales(3 * 141), 3, :)' * L'; W = zeros(141, 3); for s in 3:141; W[s, :] = vec([X[s, :]; W[s-1, :]; W[s-2, :]]' * m.B) + e[s, :]; end
    W = W[51:141, :]; E = X[51:141, :]; v = effet_var(var_(W, E, 2), 8); reduce(vcat, [(r = locale(W, E, 2, h, 2); 10 * [v[h+1, 2], r.b, r.ecart]) for h in (1, 4, 8)])
end
function oubli(n)                                                    # second monde : un effet arrive quatre dates plus tard, et le VAR n'a que deux retards
    v = Matrix(reshape(normales(2 * (n + 50)), 2, :)'); W = copy(v); for s in 5:n+50; W[s, 2] = 0.5W[s-1, 2] + 0.2v[s-1, 1] + 0.4v[s-4, 1] + v[s, 2]; end
    W = W[51:end, :]; E = ones(n, 1); a = effet_var(var_(W, E, 2), 8, false); reduce(vcat, [(r = locale(W, E, 2, h, 2; cumul = false); [a[h+1, 2], r.b, r.ecart]) for h in (1, 4)])
end
exemple(); m, V = algerie(donnees()); L = cholesky(Symmetric(m.V)).L; X = saisons(141)
resume(reduce(hcat, [juste(m, L, X) for _ in 1:1000]), V[[2, 5, 9], 2], ["juste_$h" for h in (1, 4, 8)])
vrai(h) = 0.2 * 0.5^(h - 1) * (h > 0) + 0.4 * 0.5^(h - 4) * (h > 3)
for n in (91, 400); resume(reduce(hcat, [oubli(n) for _ in 1:1000]), vrai.([1, 4]), ["oubli_$(n)_$h" for h in (1, 4)]); end
