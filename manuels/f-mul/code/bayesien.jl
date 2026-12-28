# VAR bayésiens, équations (9.1) à (9.10) : un coefficient à la main, neuf séries américaines et un examen de prévision, le pétrole et la monnaie en Algérie, puis des mondes où l'on connaît la vérité, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270509); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
normales(n) = (v = [u01() for _ in 1:2cld(n, 2)]; a = sqrt.(-2 * log.(v[1:2:end])); [a .* cos.(2pi * v[2:2:end]); a .* sin.(2pi * v[2:2:end])][1:n])
tableau(n, k) = Matrix(reshape(normales(n * k), k, n)')
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
bloc(Y, p, F = nothing) = (T = size(Y, 1); X = hcat([Y[p-l+1:T-l, :] for l in 1:p]..., ones(T - p)); (F === nothing ? X : hcat(X, F[p+1:T, :]), Y[p+1:T, :]))      # (9.2) : retards, constante, saison
mco(X, Z) = (X' * X) \ (X' * Z)
tailles(Y, p = 4) = [((X, z) = bloc(Y[:, j:j], p); sum(abs2, z - X * mco(X, z)) / (size(z, 1) - p - 1)) for j in 1:size(Y, 2)]      # la variance des surprises de chaque série, prise seule
const GRILLE = Any[0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1, 2, 10]
function bayes(Y, p, lam, d, F = nothing, s2 = tailles(Y))           # (9.3) à (9.9) : l'idée de départ, puis les données
    X, Z = bloc(Y, p, F); n = size(Y, 2); T, K = size(X); w = fill(1e-6, K); for l in 1:p; w[(l-1)*n+1:l*n] = l^2 * s2 / lam^2; end
    B0 = zeros(K, n); for j in 1:n; B0[j, j] = d[j]; end; A = Symmetric(X' * X + Diagonal(w)); B = A \ (X' * Z + w .* B0); E = Z - X * B; D = B - B0; S = Symmetric(diagm(s2) + E' * E + D' * (w .* D))
    (B = B, A = A, S = S, nu = T + n + 2, T = T, p = p, lam = lam, note = n / 2 * sum(log.(w)) - n / 2 * logdet(cholesky(A)) + (n + 2) / 2 * sum(log.(s2)) - (T + n + 2) / 2 * logdet(cholesky(S)))
end
choix(L) = L[argmax([r.note for r in L])]
meilleur(Y, p, d, F = nothing) = (s2 = tailles(Y); choix([bayes(Y, p, l, d, F, s2) for l in GRILLE]))      # (9.9) : la force que les données préfèrent
function prevoir(Y, B, p, H)
    L = [Y[end-p+i, :] for i in 1:p]; for _ in 1:H; push!(L, vec([vcat([L[end+1-l] for l in 1:p]...); 1.0]' * B)); end; Matrix(hcat(L[p+1:end]...)')
end
function tirer(r)                                                    # (9.7) : un tirage de la loi a posteriori
    n = size(r.S, 1); W = tableau(r.nu, n); C = cholesky(r.S).L; S = Symmetric(C * inv(W' * W) * C'); r.B + cholesky(Symmetric(inv(r.A))).L * tableau(size(r.B, 1), n) * cholesky(S).L', S
end
function effets(B, S, p, H, choc = 10)                               # une surprise sur la première série ; effets cumulés
    n = size(S, 1); c = Vector(cholesky(Symmetric(S)).L[:, 1]); I = [choc * c / c[1]]; for h in 1:H; push!(I, sum(B[(l-1)*n+1:l*n, :]' * I[h-l+1] for l in 1:min(p, h))); end; cumsum(Matrix(hcat(I...)'), dims = 1)
end
quantile_(v, a) = sort(v)[floor(Int, a * (length(v) + 1) + 1e-9)]

function main()                                                      # un coefficient, à la main
    x = ones(4); y = [1.0, 0, 1, 0]; xy = x'y; xx = x'x; sortir("main", ["mco" => xy / xx, "vers_0" => xy / (xx + 4), "vers_1" => (xy + 4) / (xx + 4), "fort" => xy / (xx + 36), "faible" => xy / (xx + 0.25), "ligne" => [x; 2]' * [y; 0] / sum(abs2, [x; 2])])
end
function etats_unis()                                                # États-Unis, neuf séries, 1959 à 2009
    d, N = readdlm("../donnees/etats_unis_9.csv", ',', header = true); delta = [0.0, 0, 1, 1, 0, 0, 0, 0, 0]; noms = ("pib", "prix", "chomage"); Y = hcat([N[j] in ("chomage", "taux") ? d[2:end, j] : 400 * diff(log.(d[:, j])) for j in 3:11]...)
    for n in (3, 4, 9); s2 = tailles(Y[:, 1:n]); L = [bayes(Y[:, 1:n], 4, l, delta[1:n], nothing, s2).note for l in GRILLE]; m = maximum(L); sortir("us_$n", ["coefficients" => n * (4n + 1); "force" => GRILLE[argmax(L)]; ["note_$l" => v - m for (l, v) in zip(GRILLE, L)]]); end
    P = Dict{String,Vector{Matrix{Float64}}}(); Q = Dict{String,Vector{Float64}}(); ordre = String[]; H = 4      # l'examen : on prévoit sans connaître la suite, puis on compare
    for t in 100:size(Y, 1)-4
        W = Y[1:t, :]; V = Y[t+1:t+H, 1:3]; note(k) = k in ordre || push!(ordre, k); faute(k, M) = (note(k); push!(get!(P, k, Matrix{Float64}[]), M[:, 1:3] - V))
        faute("simple", repeat([delta[j] == 1 ? W[t, j] : mean(W[:, j]) for j in 1:9]', H)); faute("seule", hcat([(w = W[:, j:j]; prevoir(w, mco(bloc(w, 4)...), 4, H)) for j in 1:3]...))
        for n in (3, 4, 9)
            w = W[:, 1:n]; s2 = tailles(w); faute("mco_$n", prevoir(w, mco(bloc(w, 4)...), 4, H)); L = [bayes(w, 4, l, delta[1:n], nothing, s2) for l in GRILLE]; r = choix(L); faute("bayes_$n", prevoir(w, r.B, 4, H)); note("force_$n"); push!(get!(Q, "force_$n", Float64[]), r.lam)
            if n == 9; for z in L; faute("fixe_$(z.lam)", prevoir(w, z.B, 4, H)); end; end
        end
        faute("un_retard_9", prevoir(W, mco(bloc(W, 1)...), 1, H))
    end
    for k in ordre; if haskey(Q, k); sortir("examen_$k", ["min" => minimum(Q[k]), "max" => maximum(Q[k])]); else; e = sqrt.(mean([M .^ 2 for M in P[k]])); sortir("examen_$k", ["$(noms[j])_$h" => e[h, j] for h in (1, 4) for j in 1:3]); end; end
    function duel(a, b, j, h, fin)                                   # l'écart entre deux méthodes dépasse-t-il le hasard ? moyenne des différences, écart-type robuste
        q = [P[a][i][h, j]^2 - P[b][i][h, j]^2 for i in 1:fin]; u = q .- mean(q); mean(q) / sqrt((u'u + 2 * sum((1 - i / 5) * (u[i+1:end]' * u[1:end-i]) for i in 1:4)) / fin^2)
    end
    tout = length(P["simple"]); avant = 92                           # examens dont le dernier trimestre à prévoir est avant 2008
    for (a, b) in (("mco_9", "bayes_9"), ("bayes_9", "seule"), ("bayes_9", "bayes_3")), h in (1, 4), j in 1:3; sortir("duel_$(a)_$b", ["$(noms[j])_$h" => duel(a, b, j, h, tout), "$(noms[j])_$(h)_avant" => duel(a, b, j, h, avant)]); end
end
function algerie()                                                   # Algérie, par trimestre
    d = readdlm("../donnees/algerie_petrole.csv", ',', header = true)[1]; q3(j) = reshape(Float64.(d[:, j]), 3, :); Y = 100 * diff(log.([vec(mean(q3(3), dims = 1)) q3(4)[3, :] vec(mean(q3(5), dims = 1))]), dims = 1); F = [(i % 4 == j) - 0.25 for i in 0:size(Y, 1)-1, j in 0:2]
    for p in 1:8
        r = meilleur(Y, p, zeros(3), F); X, Z = bloc(Y, p, F); b = mco(X, Z); e = Z - X * b; A = effets(r.B, r.S / (r.T + 1), p, 8); C = effets(b, e' * e / (size(Z, 1) - size(X, 2)), p, 8); sortir("alg_$p", ["force" => r.lam, "bayes_4" => A[5, 2], "bayes_8" => A[9, 2], "mco_4" => C[5, 2], "mco_8" => C[9, 2], "prix_bayes_4" => A[5, 3], "prix_mco_4" => C[5, 3]])
    end
    h = [0, 1, 2, 4, 6, 8]                                           # ce que l'on sait vraiment : 999 tirages
    for (nom, p, l) in (("bayes_2", 2, 0), ("bayes_4", 4, 0), ("vague_4", 4, 10), ("strict_4", 4, 0.05))
        r = l == 0 ? meilleur(Y, p, zeros(3), F) : bayes(Y, p, l, zeros(3), F); L = hcat([effets(tirer(r)..., p, 8)[h.+1, 2] for _ in 1:999]...)
        for i in 1:6; sortir("tirages_$nom", ["$c$(h[i])" => quantile_(L[i, :], a) for (c, a) in (("bas", 0.025), ("milieu", 0.5), ("haut", 0.975))]); end; sortir("tirages_$nom", ["positif" => 100mean(L[4, :] .> 0)])
    end
end
function monde(nom, A1, A2)                                          # six séries, 80 dates : l'erreur que l'on pouvait éviter, et la confiance à donner aux intervalles
    n = 6; C = zeros(8); B = [A1'; A2'; zeros(1, n)]
    for _ in 1:500
        e = tableau(102, n); for t in 3:102; e[t, :] += A1 * e[t-1, :] + A2 * e[t-2, :]; end
        y = e[21:102, :]; X, Z = bloc(y, 2); b = mco(X, Z); r = meilleur(y, 2, zeros(n)); v = [y[82, :]; y[81, :]; 1]; u = Z - X * b; I = inv(X' * X); J = inv(r.A); f(Q) = mean(abs2, v' * (Q - B)); s = u'u / (size(Z, 1) - size(X, 2)); z = r.S / (r.T + 1)
        ok(Q, M, s, k, j) = abs(Q[k, j] - B[k, j]) < 1.96 * sqrt(M[k, k] * s[j, j]); C += [f(b), f(r.B), f(0 * B), ok(b, I, s, 1, 1), ok(r.B, J, z, 1, 1), ok(b, I, s, 8, 1), ok(r.B, J, z, 8, 1), r.lam]
    end
    sortir("monde_$nom", ["erreur_mco" => C[1] / 500, "erreur_bayes" => C[2] / 500, "erreur_moyenne" => C[3] / 500, "propre_mco" => C[4] / 5, "propre_bayes" => C[5] / 5, "croise_mco" => C[6] / 5, "croise_bayes" => C[7] / 5, "force" => C[8] / 500])
end
main(); etats_unis(); algerie()
I6 = Matrix(1.0I, 6, 6); G6 = I6[:, [6; 1:5]]; monde("calme", 0.5I6 + 0.1G6, 0I6); monde("croise", 0I6, 0.7G6)
