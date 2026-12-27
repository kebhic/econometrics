# Modèles VAR, équations (1.1) à (1.13) : deux séries fabriquées, puis pétrole, monnaie et prix en Algérie par trimestre, et deux simulations, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270501); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
normales(n) = (v = [u01() for _ in 1:2cld(n, 2)]; a = sqrt.(-2 * log.(v[1:2:end])); [a .* cos.(2pi * v[2:2:end]); a .* sin.(2pi * v[2:2:end])][1:n])
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
empiler(Y, D, p, P) = (n = size(Y, 1); hcat(D[P+1:n, :], (Y[P+1-i:n-i, :] for i in 1:p)...))                # (1.7) : une ligne par date, à partir de P + 1
function var_(Y, D, p, P = p)                                        # moindres carrés, toutes les équations d'un coup (1.8)
    Z = empiler(Y, D, p, P); y = Y[P+1:end, :]; I = inv(Z' * Z); B = I * Z' * y; U = y - Z * B; T, k = size(y); d = size(D, 2); V = U' * U / (T - size(Z, 2))
    (B = B, U = U, S = U' * U / T, V = V, se = sqrt.(diag(I) * diag(V)'), A = [Matrix(B[d+k*(i-1)+1:d+k*i, :]') for i in 1:p], T = T, k = k, p = p, Z = Z)
end
compagne(A) = (k = size(A[1], 1); p = length(A); F = zeros(k * p, k * p); F[1:k, :] = hcat(A...); for i in 1:k*(p-1); F[k+i, i] = 1; end; F)      # (1.3)
rayon(A) = maximum(abs.(eigvals(compagne(A))))
reponses(A, H) = (R = [Matrix(1.0I, size(A[1])...)]; for h in 1:H; push!(R, sum(A[i] * R[h+1-i] for i in 1:min(h, length(A)))); end; R)      # (1.6)
criteres(Y, D, P) = reduce(vcat, [(m = var_(Y, D, p, P); q = m.k * size(m.Z, 2); l = log(det(m.S)); [l + 2q / m.T l + log(m.T) * q / m.T]) for p in 0:P])      # (1.10) : même échantillon pour tous les ordres
hosking(m, H) = (U = m.U; T = m.T; C0 = inv(U' * U / T); T^2 * sum((C = U[h+1:T, :]' * U[1:T-h, :] / T; tr(C' * C0 * C * C0) / (T - h)) for h in 1:H))      # (1.11) : reste-t-il de la mémoire ?
function prevoir(m, Y, D, H)                                         # (1.12) ; D contient les lignes futures
    for h in 1:H; z = vcat(D[h, :], (Y[end+1-i, :] for i in 1:m.p)...); Y = vcat(Y, z' * m.B); end
    Y[end-H+1:end, :]
end

function exemple()                                                   # deux séries fabriquées
    A = [0.5 0.2; 0.1 0.4]; y = [1.0, 0]; l = sort(real.(eigvals(A))); G = inv(I - A); sortir("main", ["valeur_1" => l[2], "valeur_2" => l[1]])
    for h in 1:3; y = A * y; sortir("main_date$h", ["x" => y[1], "y" => y[2]]); end
    sortir("main_total", ["xx" => G[1, 1], "xy" => G[1, 2], "yx" => G[2, 1], "yy" => G[2, 2]]); sortir("main", ["instable" => rayon([[0.9 0.2; 0.2 0.9]])])
end
exemple()
const nom = ("petrole", "monnaie", "prix")
function donnees()                                                   # hausses trimestrielles en %, saisons centrées
    M = readdlm("../donnees/algerie_petrole.csv", ',', header = true)[1]; q(j) = reshape(Float64.(M[:, j]), 3, :); N = 100 * log.([vec(mean(q(3), dims = 1)) q(4)[3, :] vec(mean(q(5), dims = 1))]); Y = diff(N, dims = 1)
    Y, [ones(size(Y, 1) + 8) [(t % 4 == j) - 0.25 for t in 1:size(Y, 1)+8, j in 1:3]]
end
function algerie(Y, D)
    n = size(Y, 1); for j in 1:3; sortir("serie_" * nom[j], ["moyenne" => mean(Y[:, j]), "ecart_type" => std(Y[:, j])]); end
    C = criteres(Y, D[1:n, :], 4); for p in 0:4; sortir("ordre_$p", ["aic" => C[p+1, 1], "bic" => C[p+1, 2]]); end
    m = var_(Y, D[1:n, :], 2); sortir("var", ["T" => m.T, "coefficients" => length(m.B), "rayon" => rayon(m.A), "hosking_8" => hosking(m, 8), "hosking_4" => hosking(m, 4)])
    for i in 1:3
        for r in 0:1, j in 1:3; sortir("eq_$(nom[i])_$(nom[j])_$(r + 1)", ["b" => m.B[4+3r+j, i], "ecart" => m.se[4+3r+j, i]]); end
        y = Y[3:n, i]; sortir("eq_" * nom[i], ["r2" => 1 - sum(abs2, m.U[:, i]) / sum(abs2, y .- mean(y)), "sigma" => sqrt(m.V[i, i])])
    end
    c(i, j) = m.V[i, j] / sqrt(m.V[i, i] * m.V[j, j]); sortir("correlation", ["petrole_monnaie" => c(1, 2), "petrole_prix" => c(1, 3), "monnaie_prix" => c(2, 3)])
    date = 3:n                                                       # le lien pétrole, monnaie tient-il si l'on retire la crise de 2008-2009, ou sur chaque moitié ?
    for (v, g) in (("sans_crise", (date .< 27) .| (date .> 30)), ("avant_2014", date .< 50), ("depuis_2014", date .>= 50)); Z = m.Z[g, :]; y = Y[3:n, 2][g]; J = inv(Z' * Z); b = J * Z' * y; u = y - Z * b; sortir("robuste_" * v, ["n" => length(u), "b" => b[5], "ecart" => sqrt(sum(abs2, u) / (length(u) - 10) * J[5, 5])]); end
    R = reponses(m.A, 40); K = cumsum(R); for h in (1, 2, 4, 8, 40); sortir("surprise_$h", ["petrole" => 10K[h+1][1, 1], "monnaie" => 10K[h+1][2, 1], "prix" => 10K[h+1][3, 1]]); end      # 10 % de surprise sur le pétrole, effet cumulé
    P = prevoir(m, Y, D[n+1:end, :], 4); for h in 1:4; M = sum(R[i] * m.V * R[i]' for i in 1:h); sortir("prevision_$h", ["monnaie" => P[h, 2], "ecart_monnaie" => sqrt(M[2, 2]), "prix" => P[h, 3], "ecart_prix" => sqrt(M[3, 3])]); end      # (1.13)
    m
end
function dehors(Y, D)                                                # le VAR prévoit-il mieux ? on réestime à chaque date depuis 2014
    n = size(Y, 1); E = Dict(1 => Matrix{Float64}[], 4 => Matrix{Float64}[])
    for t in 47:n-1
        y = Y[1:t, :]; d = D[1:t, :]; g = D[t+1:t+4, :]; v = prevoir(var_(y, d, 2), y, g, 4); s = reduce(hcat, [prevoir(var_(y[:, j:j], d, 2), y[:, j:j], g, 4) for j in 1:3]); c = prevoir(var_(y, d, 0), y, g, 4)
        for h in (1, 4); t + h <= n && push!(E[h], reduce(vcat, [(Y[t+h:t+h, :] - f[h:h, :]) .^ 2 for f in (v, s, c)])); end
    end
    for h in (1, 4); e = sqrt.(mean(E[h])); sortir("dehors_$h", ["n" => length(E[h])]); for (i, a) in enumerate(("var", "seul", "moyenne")); sortir("dehors_$(h)_$a", [nom[j] => e[i, j] for j in 1:3]); end; end
end
function simuler(T, m, R = 500)                                      # si notre VAR(2) était vrai, le retrouverait-on ? 500 histoires fabriquées
    L = cholesky(Symmetric(m.V)).L; b = m.B; X = [ones(T + 50) [(t % 4 == j) - 0.25 for t in 0:T+49, j in 1:3]]; F = zeros(12); ici = 51:T+50
    for _ in 1:R
        e = Matrix(reshape(normales(3 * (T + 50)), 3, :)') * L'; W = zeros(T + 50, 3); for t in 3:T+50; W[t, :] = vec([X[t, :]; W[t-1, :]; W[t-2, :]]' * b) + e[t, :]; end
        C = criteres(W[ici, :], X[ici, :], 4); a = [argmin(C[:, j]) - 1 for j in 1:2]; f = var_(W[ici, :], X[ici, :], 2); F += [a[1] .== 0:2; a[1] > 2; a[2] .== 0:2; a[2] > 2; rayon(f.A); abs(f.B[5, 2] - b[5, 2]) < 1.96 * f.se[5, 2]; abs(f.B[5, 2]) > 1.96 * f.se[5, 2]; f.B[9, 2]]
    end
    F /= R; sortir("simulation_$T", ["aic_0" => 100F[1], "aic_1" => 100F[2], "aic_2" => 100F[3], "aic_plus" => 100F[4], "bic_0" => 100F[5], "bic_1" => 100F[6], "bic_2" => 100F[7], "bic_plus" => 100F[8], "rayon" => F[9], "couverture" => 100F[10], "detecte" => 100F[11], "monnaie_2" => F[12]])
end
Y, D = donnees(); m = algerie(Y, D); dehors(Y, D); simuler(91, m); simuler(400, m)
