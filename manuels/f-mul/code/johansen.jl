# Méthode de Johansen et modèles VECM, équations (6.1) à (6.11) : huit dates à la main, Brent et WTI, demande de monnaie au Danemark, puis pétrole, monnaie et prix en Algérie, et trois simulations, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270506); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
normales(n) = (v = [u01() for _ in 1:2cld(n, 2)]; a = sqrt.(-2 * log.(v[1:2:end])); [a .* cos.(2pi * v[2:2:end]); a .* sin.(2pi * v[2:2:end])][1:n])
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
reste(W, Z) = W - Z * ((Z' * Z) \ (Z' * W))
saison(n, s) = [(t % s == j) - 1 / s for t in 0:n-1, j in 0:s-2]
function nettoyer(Y, p, cas, s = 1)                                  # (6.5) : on retire les variations passées et la saison ; cas 2 : constante dans la corde ; cas 3 : constante libre
    d = diff(Y, dims = 1); n = size(d, 1); t = p+1:n; Z = hcat([d[t.-i, :] for i in 1:p]..., saison(n - p, s)); R1 = Y[t, :]; cas == 2 ? (R1 = [R1 ones(n - p)]) : (Z = [Z ones(n - p)])
    size(Z, 2) > 0 ? (reste(d[t, :], Z), reste(R1, Z), Z) : (d[t, :], R1, Z)
end
function propres(R0, R1)                                             # (6.6) et (6.7) : valeurs propres et cordes, de la plus nette à la moins nette
    q = qr(R1); A = Matrix(q.Q)' * R0; M = A * ((R0' * R0) \ A'); e = eigen(Symmetric((M + M') / 2)); k = min(size(R0, 2), size(R1, 2)); reverse(e.values)[1:k], (q.R\e.vectors)[:, end:-1:end-k+1]
end
trace_(l, n) = -n * reverse(cumsum(reverse(log.(1 .- l))))           # (6.9)
plus(l, n) = -n * log.(1 .- l)                                       # (6.10)
const SEUIL = Dict(2 => [9.1645, 20.2618, 35.1928, 54.0790], 3 => [3.8415, 15.4943, 29.7961, 47.8545])      # seuils à 5 % de la trace, pour 1, 2, 3, 4 promenades restantes
rang(l, n, cas) = (k = length(l); r = findfirst(trace_(l, n) .< SEUIL[cas][k:-1:1]); isnothing(r) ? k : r - 1)      # premier r que la trace ne rejette pas
function corriger(R0, R1, b, m)                                      # (6.8) : réactions et statistiques t, pour une corde b ; m : nombre de coefficients par équation
    z = R1 * b; a = R0' * z / (z'z); E = R0 - z * a'; a, a ./ sqrt.(vec(sum(abs2, E, dims = 1)) / (length(z) - m) / (z'z))
end
restreint(R0, R1, H, l) = size(R0, 1) * log((1 - propres(R0, R1 * H)[1][1]) / (1 - l[1]))                                  # (6.11) : la corde a-t-elle la forme demandée ?
function ecrire(nom, Y, p, cas, s, N = 0)                            # une étude complète ; la corde est écrite avec 1 pour la première série
    R0, R1, Z = nettoyer(Y, p, cas, s); l, B = propres(R0, R1); n, k = size(R0); b = B[:, 1] / B[1, 1]; a, t = corriger(R0, R1, b, size(Z, 2) + 1); u = trace_(l, n); r = Any["T"=>n]
    for i in 1:k; push!(r, "valeur$i" => l[i], "trace$(i - 1)" => u[i], "max$(i - 1)" => plus(l, n)[i], "seuil$(i - 1)" => SEUIL[cas][k-i+1]); end
    push!(r, "rang" => rang(l, n, cas)); append!(r, ["b$i" => b[i] for i in eachindex(b)]); append!(r, ["a$i" => a[i] for i in 1:k]); append!(r, ["t$i" => t[i] for i in 1:k]); push!(r, "reste" => 1 + a' * b[1:k])
    if N > 0; q, c = rejouer(Y, p, cas, s, u[1], N); push!(r, "rejeu" => q, "rejeu_seuil" => c); end
    sortir(nom, r); R0, R1, l
end
function rejouer(Y, p, cas, s, t0, N)                                # histoires fabriquées sans aucune corde, avec les mêmes surprises
    d = diff(Y, dims = 1); Z = nettoyer(Y, p, cas, s)[3]; k = size(Y, 2); D0 = d[p+1:end, :]; G = (Z' * Z) \ (Z' * D0); E = D0 - Z * G; E = E .- mean(E, dims = 1); F = Z[:, k*p+1:end] * G[k*p+1:end, :]; n = size(E, 1); L = zeros(N)
    for q in 1:N
        D = [d[1:p, :]; F + E[[floor(Int, u01() * n) + 1 for _ in 1:n], :]]; for t in p+1:n+p, i in 1:p; D[t, :] += G[(i-1)*k+1:i*k, :]' * D[t-i, :]; end
        R0, R1, _ = nettoyer([zeros(1, k); cumsum(D, dims = 1)] .+ Y[1:1, :], p, cas, s); L[q] = trace_(propres(R0, R1)[1], n)[1]
    end
    (1 + count(L .>= t0)) / (N + 1), sort(L)[ceil(Int, 0.95N)]
end

function exemples()
    R1 = [1.0 1; 1 1; 1 -1; 1 -1; -1 1; -1 1; -1 -1; -1 -1]; R0 = [1.0 3; -1 -1; -1 -2; -3 2; 3 2; 1 -2; 1 -3; -1 1]      # huit dates, à la main
    l, B = propres(R0, R1); b = B[:, 1] / B[1, 1]; a, _ = corriger(R0, R1, b, 1); u = trace_(l, 8); sortir("main", ["valeur1" => l[1], "valeur2" => l[2], "b2" => b[2], "a1" => a[1], "a2" => round(a[2], digits = 9) + 0.0, "trace0" => u[1], "trace1" => u[2], "max0" => plus(l, 8)[1], "un" => restreint(R0, R1, [1; -0.5;;], l)])
    d = readdlm("../donnees/petroles.csv", ',', header = true)[1]; an = d[:, 1]; Y = log.(d[:, 3:4])      # Brent et WTI, par mois
    for (nom, g) in (("tout", an .> 0), ("avant", an .< 2011), ("depuis", an .>= 2011)), p in (1, 4); R0, R1, l = ecrire("petroles_$(nom)_$p", Y[g, :], p, 2, 1); sortir("petroles_$(nom)_$p", ["pente_un" => restreint(R0, R1, [1 0; -1 0; 0 1], l)]); end
    Y = readdlm("../donnees/danemark.csv", ',', header = true)[1][:, 3:6]; R0, R1, l = ecrire("danemark", Y, 1, 2, 4, 499)      # Danemark, 1974 à 1987
    J = Matrix(1.0I, 5, 5); sortir("danemark", ["revenu_un" => restreint(R0, R1, [J[:, 1] - J[:, 2] J[:, 3:5]], l), "ecart_taux" => restreint(R0, R1, [J[:, 1] - J[:, 2] J[:, 3] - J[:, 4] J[:, 5]], l)])
end
aic(Y, p, cas, s) = (R = nettoyer(Y, p, cas, s); (n, k) = size(R[1]); E = reste(R[1], R[2]); log(det(E' * E / n)) + 2k * (k + size(R[3], 2)) / n)
function algerie()                                                   # par trimestre
    d = readdlm("../donnees/algerie_petrole.csv", ',', header = true)[1]; q(j) = reshape(Float64.(d[:, j]), 3, :); Y = log.([q(4)[3, :] vec(mean(q(3), dims = 1)) vec(mean(q(5), dims = 1))]); for p in 0:4; ecrire("algerie_$p", Y, p, 3, 4, 499); end
    sortir("algerie", ["aic" => argmin([aic(Y[5-p:end, :], p, 3, 4) for p in 0:4]) - 1]); ecrire("algerie_sans_petrole", Y[:, [1, 3]], 1, 3, 4)      # variations passées choisies par l'AIC, de 0 à 4, sur les mêmes dates
end
function seuils(m)                                                   # les seuils, retrouvés avec des promenades sans aucune corde
    f(Y, cas) = (R = nettoyer(Y, 0, cas); l = propres(R[1], R[2])[1]; [trace_(l, 200)[1], plus(l, 200)[1]]); L = zeros(4, 2000)
    for i in 1:2000; Y = [zeros(1, m); cumsum(reshape(normales(200m), m, 200)', dims = 1)]; L[1:2, i] = f(Y, 2); Y[:, 1] += 2 * (0:200); L[3:4, i] = f(Y, 3); end
    c = [sort(L[j, :])[1900] for j in 1:4]; sortir("seuils_$m", ["trace_2" => c[1], "max_2" => c[2], "trace_3" => c[3], "max_3" => c[4]])
end
function cordes(n, r)                                                # trois séries, 0, 1 ou 2 vraies cordes : combien en trouve-t-on ?
    m = [r < 2 ? 1 : 0.7, r < 1 ? 1 : 0.7, 1]; C = zeros(2, 4)
    for _ in 1:500
        z = Matrix(reshape(normales(3n), 3, n)'); for t in 2:n; z[t, :] += z[t-1, :] .* m; end
        Y = z + z[:, 3] * [r > 1 r > 0 0]; for (i, p) in ((1, 1), (2, 4)); R = nettoyer(Y, p, 2); C[i, rang(propres(R[1], R[2])[1], size(R[1], 1), 2)+1] += 0.2; end
    end
    for (i, p) in ((1, 1), (2, 4)); sortir("cordes_$(n)_$(r)_retards$p", ["zero" => C[i, 1], "une" => C[i, 2], "deux" => C[i, 3], "trois" => C[i, 4]]); end
end
exemples(); algerie(); foreach(seuils, 1:3); for n in (92, 400), r in 0:2; cordes(n, r); end
