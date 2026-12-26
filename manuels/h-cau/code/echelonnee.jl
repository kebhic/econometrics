# Adoption échelonnée, équations (5.1) à (5.9) : deux effets fixes, poids négatifs, décomposition, effets par groupe et par date, imputation, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270405); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()))
function melange(v); v = copy(v); n = length(v); for i in 1:n; j = i + floor(Int, u01() * (n - i + 1)); v[i], v[j] = v[j], v[i]; end; v; end                                                                      # mélange de Fisher et Yates
moins(A) = A .- mean(A, dims = 2) .- mean(A, dims = 1) .+ mean(A)
const JAMAIS = 9999
traitement(G, t) = Float64.(t' .>= G)
deux_effets(Y, G, t) = (D = moins(traitement(G, t)); q = sum(abs2, D); (sum(D .* Y) / q, D / q))                                        # (5.2) ; et les poids (5.4)
function decomposer(Y, G, t)                                         # poids des comparaisons (5.5) : avec les jamais touchés, avec les pas encore touchés, interdites
    S = sort(unique(G)); V = mean(abs2, moins(traitement(G, t))); n = [mean(G .== g) for g in S]; b = [mean(t .>= g) for g in S]; w = zeros(3); e = zeros(3); m(g, q) = mean(Y[G .== g, q])
    ajouter(j, poids, effet) = (w[j] += poids; e[j] += poids * effet)
    for i in 1:length(S)-1, h in i+1:length(S)
        k, l = S[i], S[h]; c = n[i] * n[h] / V; avant = t .< k; milieu = (t .>= k) .& (t .< l); apres = t .>= l
        if l == JAMAIS; ajouter(1, c * b[i] * (1 - b[i]), m(k, milieu) - m(k, avant) - m(l, milieu) + m(l, avant)); continue; end
        ajouter(2, c * (b[i] - b[h]) * (1 - b[i]), m(k, milieu) - m(k, avant) - m(l, milieu) + m(l, avant)); ajouter(3, c * (b[i] - b[h]) * b[h], m(l, apres) - m(l, milieu) - m(k, apres) + m(k, milieu))
    end
    w, e
end
adoptants(G) = sort(unique(G[G .!= JAMAIS])); base(Y, g, t) = Y .- Y[:, findlast(t .< g)]
par_groupe(Y, G, t) = Dict(g => (Z = base(Y, g, t); vec(mean(Z[G .== g, :], dims = 1) - mean(Z[G .== JAMAIS, :], dims = 1))) for g in adoptants(G))                                                             # effet (5.6) pour chaque groupe g et chaque date
function agreger(Y, G, t, choix)                                     # moyenne (5.7) des cases choisies, et écart-type (5.8)
    C = G .== JAMAIS; S = filter(g -> any(choix(g)), adoptants(G)); N = sum(sum(G .== g) * sum(choix(g)) for g in S); e = 0.0; v = 0.0; z = zeros(sum(C))
    for g in S; s = vec(sum(base(Y, g, t)[:, choix(g)], dims = 2)); T = G .== g; a = sum(T) / N; e += a * mean(s[T]); z += a * s[C]; v += a^2 * var(s[T]) / sum(T); end
    e - mean(z), sqrt(v + var(z) / sum(C))
end
function imputer(Y, G, t)                                            # (5.9) : on estime les effets fixes sur les cases non touchées, puis on devine y0 dans les autres
    D = traitement(G, t); O = 1 .- D; n = vec(sum(O, dims = 2)); A = diagm(vec(sum(O, dims = 1))) - O' * (O ./ n); m = vec(sum(O .* Y, dims = 2)) ./ n; c = vec(sum(O .* (Y .- m), dims = 1)); L = [0.0; A[2:end, 2:end] \ c[2:end]]; a = m - O * L ./ n
    sum(D .* (Y .- a .- L')) / sum(D)
end
function moyenne(Y, G, t); R = par_groupe(Y, G, t); S = adoptants(G); sum(sum(G .== g) * sum(R[g][t .>= g]) for g in S) / sum(sum(G .== g) * sum(t .>= g) for g in S); end
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end

function exemple()                                                    # deux groupes, trois dates, tous les effets sont positifs
    b, w = deux_effets([0.0 2 8; 0 0 2], [2, 3], [1, 2, 3]); sortir("main", ["deux_effets" => b, "permise" => (2 - 0) - (0 - 0), "interdite" => (2 - 0) - (8 - 2), "effet_moyen" => (2 + 8 + 2) / 3, "poids_tot_2" => w[1, 2], "poids_tot_3" => w[1, 3], "poids_tard_3" => w[2, 3]])
end
exemple()
function emploi()                                                    # 500 comtés américains, salaire minimum et emploi des jeunes
    M = readdlm("../donnees/salaire_minimum.csv", ',', Float64, header = true)[1]; Y = Matrix(reshape(M[:, 4], 5, 500)'); G = Int.(M[1:5:end, 3]); G[G .== 0] .= JAMAIS; t = collect(2003:2007)
    b, w = deux_effets(Y, G, t); p, e = decomposer(Y, G, t); D = traitement(G, t) .== 1; s, q = agreger(Y, G, t, g -> t .>= g)
    sortir("emploi", ["deux_effets" => b, "part_jamais" => 100 * p[1], "part_pas_encore" => 100 * p[2], "part_interdite" => 100 * p[3], "somme" => sum(e), "cases_negatives" => sum(w[D] .< 0), "cases" => sum(D), "effet" => s, "ecart_type" => q, "imputation" => imputer(Y, G, t)])
    for k in -3:3; s, q = agreger(Y, G, t, g -> t .- g .== k); sortir((k < 0 ? "emploi_recul" : "emploi_avance") * string(abs(k)), ["effet" => s, "ecart_type" => q]); end                                         # k années après la hausse
    R = par_groupe(Y, G, t); for g in adoptants(G); sortir("emploi", ["groupe$(g)_$a" => R[g][j] for (j, a) in enumerate(t) if a >= g]); end
    A = G .!= JAMAIS; b, w = deux_effets(Y[A, :], G[A], t); p, e = decomposer(Y[A, :], G[A], t); D = traitement(G[A], t) .== 1; sortir("sans_jamais", ["deux_effets" => b, "part_interdite" => 100 * p[3], "cases_negatives" => sum(w[D] .< 0), "cases" => sum(D)])     # les mêmes comtés, sans ceux qui n'ont jamais augmenté
end
emploi()
function tramways()                                                  # tramways : six wilayas, quatre dates d'ouverture
    M = readdlm("../donnees/creations.csv", ',', header = true)[1]; T = readdlm("../donnees/tramways.csv", ',', header = true)[1]; O = Dict(string(T[i, 1]) => Int(T[i, 2]) for i in axes(T, 1)); C = Dict((string(M[i, 1]), Int(M[i, 2])) => Float64(M[i, 4]) for i in axes(M, 1))
    W = sort(unique(string.(M[:, 1]))); t = filter(!=(2020), sort(unique(Int.(M[:, 2])))); Y = [log(C[(a, c)]) for a in W, c in t]; G = [(g = get(O, a, JAMAIS); g <= 2022 ? g : JAMAIS) for a in W]
    b, w = deux_effets(Y, G, t); p, e = decomposer(Y, G, t); s = moyenne(Y, G, t); c = zeros(2); B = 2000; for _ in 1:B; H = melange(G); c += [abs(deux_effets(Y, H, t)[1]) >= abs(b) - 1e-9, abs(moyenne(Y, H, t)) >= abs(s) - 1e-9]; end
    sortir("tramway", ["deux_effets" => b, "part_interdite" => 100 * p[3], "effet" => s, "imputation" => imputer(Y, G, t), "p_deux_effets" => c[1] / B, "p_effet" => c[2] / B]); R = par_groupe(Y, G, t)
    sortir("tramway", ["groupe$g" => mean(R[g][t .>= g]) for g in adoptants(G)]); sortir("tramway", ["alger_$a" => R[2011][j] for (j, a) in enumerate(t) if a <= 2014])
end
tramways()
function simulation()                                                # simulation : 40 régions, 10 dates ; effet constant, puis effet qui grandit
    t = collect(1:10); G = [fill(4, 15); fill(7, 15); fill(JAMAIS, 10)]; D = traitement(G, t)
    for (nom, E) in (("constant", 2 * D), ("croissant", D .* (t' .- G .+ 1)))
        F = zeros(300, 3); for r in 1:300; a = [normale() for _ in 1:40]; l = [normale() for _ in 1:10]; e = Matrix(reshape([normale() for _ in 1:400], 10, 40)'); Y = a .+ l' + E + e; F[r, :] = [deux_effets(Y, G, t)[1], moyenne(Y, G, t), imputer(Y, G, t)]; end
        m = vec(mean(F, dims = 1)); s = vec(std(F, dims = 1, corrected = false)); sortir(nom, ["vrai" => sum(E) / sum(D), "deux_effets" => m[1], "effet" => m[2], "imputation" => m[3], "deux_effets_dispersion" => s[1], "effet_dispersion" => s[2], "imputation_dispersion" => s[3]])
    end
end
simulation()
