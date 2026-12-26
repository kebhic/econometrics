# Différences de différences, équations (4.1) à (4.9) : quatre moyennes, panel à effets fixes, étude d'événement, permutation, fausses lois, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270404); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
function tirer(n, k); v = collect(1:n); for i in 1:k; j = i + floor(Int, u01() * (n - i + 1)); v[i], v[j] = v[j], v[i]; end; v[1:k]; end   # k groupes tirés au sort parmi n, sans remise
ecart(v, T) = mean(v[T]) - mean(v[.!T])
neyman(v, T) = sqrt(var(v[T]) / sum(T) + var(v[.!T]) / sum(.!T))     # (2.2), appliquée aux variations
variation(Y, P) = vec(mean(Y[:, P], dims = 2) - mean(Y[:, .!P], dims = 2))                                                             # (4.6) : un nombre par groupe
function permutation(v, T, B)                                        # (4.9)
    t = abs(ecart(v, T)); n = length(v); k = sum(T); s = sum(v); c = 0; for _ in 1:B; m = sum(v[tirer(n, k)]); c += abs(m / k - (s - m) / (n - k)) >= t - 1e-9; end; c / B
end
function panel(Y, T, P)                                              # (4.5) : effets fixes de groupe et de date ; écart-type naïf, puis par groupe
    N, K = size(Y); D = (T .- mean(T)) * (P .- mean(P))'; Z = Y .- mean(Y, dims = 2) .- mean(Y, dims = 1) .+ mean(Y); q = sum(abs2, D); b = sum(D .* Z) / q; r = Z - b * D
    b, sqrt(sum(abs2, r) / (N * K - N - K) / q), sqrt(sum(abs2, sum(D .* r, dims = 2)) * N / (N - 1)) / q
end
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
nombres(M) = (r = M[1]; Dict(c => Float64.(r[:, j]) for (j, c) in enumerate(vec(M[2]))))

function main()
    a = [6.0, 4, 5, 1, 3, 2]; T = Bool[1, 1, 1, 0, 0, 0]
    sortir("main", ["double" => (52 - 40) - (57 - 50), "niveaux" => (30 - 20) - (50 - 40), "logarithmes" => log(30 / 20) - log(50 / 40), "groupes" => ecart(a, T), "groupes_ecart_type" => neyman(a, T)])
end
main()
function accidents()                                                 # accidents du travail : hauts et bas salaires, avant et après la hausse du plafond
    d = nombres(readdlm("../donnees/accidents.csv", ',', header = true))
    for (nom, k) in (("kentucky", 1), ("michigan", 0))
        i = d["kentucky"] .== k; G = d["haut_salaire"][i] .== 1; A = d["apres"][i] .== 1; r = Any["dossiers" => sum(i)]
        for (c, y) in (("log", log.(d["duree"][i])), ("semaines", d["duree"][i]), ("indemnite", d["indemnite"][i]))
            C = [y[G .& A], y[G .& .!A], y[.!G .& A], y[.!G .& .!A]]; m = mean.(C); append!(r, [c => (m[1] - m[2]) - (m[3] - m[4]), c * "_ecart_type" => sqrt(sum(var(q) / length(q) for q in C))])                      # (4.1)
            append!(r, ["$(c)_$n" => v for (n, v) in zip(("haut_apres", "haut_avant", "bas_apres", "bas_avant"), m)])
        end
        sortir(nom, r)
    end
end
accidents()
function tableau(noms, dates, val); L = sort(unique(noms)); D = sort(unique(dates)); Y = zeros(length(L), length(D)); for (a, b, c) in zip(noms, dates, val); Y[findfirst(==(a), L), findfirst(==(b), D)] = c; end; L, D, Y; end
function dons()                                                      # don d'organes : 27 États, six trimestres ; la Californie change au quatrième
    M = readdlm("../donnees/dons.csv", ',', header = true)[1]; L, D, Y = tableau(string.(M[:, 1]), Int.(M[:, 2]), Float64.(M[:, 3])); T = L .== "California"; P = D .> 3; v = variation(Y, P); b, naif, groupe = panel(Y, T, P)
    autres = [v[i] - mean(v[1:27 .!= i]) for i in 1:27]; loin = abs.(autres) .>= abs(b) - 1e-9; s = std(v[.!T])
    sortir("dons", ["avant" => mean(Y[T, .!P]), "apres" => mean(Y[T, P]), "autres_avant" => mean(Y[.!T, .!P]), "autres_apres" => mean(Y[.!T, P]), "double" => b, "naif" => naif, "par_groupe" => groupe, "etats_plus_loin" => sum(loin), "p_permutation" => mean(loin), "dispersion_autres" => s, "ecart_type_un_seul" => s * sqrt(1 + 1 / 26)])
    sortir("dons", ["trimestre$j" => ecart(Y[:, j] - Y[:, 3], T) for j in 1:6])                                                       # (4.7)
end
dons()
function sud()                                                       # créations d'entreprises : dix wilayas du Sud et 38 autres ; 2020 est retirée
    M = readdlm("../donnees/creations.csv", ',', header = true)[1]; noms = string.(M[:, 1]); L, A, C = tableau(noms, Int.(M[:, 2]), Float64.(M[:, 4])); S = Set(noms[M[:, 3] .== 1]); T = [l in S for l in L]; g = A .!= 2020; C = C[:, g]; A = A[g]
    Y = log.(C); P = A .>= 2013; v = variation(Y, P); w = variation(C, P); b, naif, groupe = panel(Y, T, P)
    sortir("sud", ["double" => ecart(v, T), "panel" => b, "naif" => naif, "par_groupe" => groupe, "ecart_type" => neyman(v, T), "p_permutation" => permutation(v, T, 4000), "niveaux" => ecart(w, T), "niveaux_ecart_type" => neyman(w, T), "sud_avant" => mean(C[T, .!P]), "sud_apres" => mean(C[T, P]), "autres_avant" => mean(C[.!T, .!P]), "autres_apres" => mean(C[.!T, P])])
    for (j, an) in enumerate(A); z = Y[:, j] - Y[:, findfirst(==(2012), A)]; sortir("annee$an", ["ecart" => ecart(z, T), "ecart_type" => neyman(z, T)]); end
    Y = Y[:, A .<= 2014]; A = A[A .<= 2014]; R = zeros(3); B = 2000                                                                   # fausses lois : dix wilayas et une date au hasard, 2003 à 2014
    for _ in 1:B; F = falses(48); F[tirer(48, 10)] .= true; Q = A .>= 2006 + floor(Int, u01() * 6); b, naif, groupe = panel(Y, F, Q); v = variation(Y, Q); R += [abs(b / naif) > 1.96, abs(b / groupe) > 2.01, abs(ecart(v, F) / neyman(v, F)) > 2.01]; end
    sortir("fausses_lois", zip(("naif", "par_groupe", "variations"), 100 * R / B))
end
sud()
function formation()                                                 # la formation du chapitre 3 : comparer des variations
    d = nombres(readdlm("../donnees/formation.csv", ',', header = true)); i = (d["formation"] .== 1) .| (d["tirage"] .== 0); s = Dict(k => v[i] for (k, v) in d); f = s["formation"]; T = f .== 1
    X = hcat(ones(length(f)), s["age"] / 10, s["age"] .^ 2 / 100, s["sans_diplome"], s["marie"], s["revenu74"] / 1000, s["revenu74"] .== 0); beta = zeros(7)
    for _ in 1:50; p = 1 ./ (1 .+ exp.(-X * beta)); h = ((X .* (p .* (1 .- p)))' * X) \ (X' * (f - p)); beta += h; maximum(abs, h) < 1e-11 && break; end
    p = 1 ./ (1 .+ exp.(-X * beta)); w = p[.!T] ./ (1 .- p[.!T]); w /= sum(w); X0 = X[.!T, :]
    function conditionnel(y); r = y - X * ((X0' * X0) \ (X0' * y[.!T])); e = mean(r[T]) - dot(w, r[.!T]); h = ifelse.(T, r .- e, -p ./ (1 .- p) .* r); e, std(h) * sqrt(length(y)) / sum(T); end                              # (4.8) : la formule double du chapitre 3, appliquée à une variation
    y = s["revenu78"] - s["revenu75"]; e, q = conditionnel(y); sortir("formation", ["passe" => ecart(s["revenu75"] - s["revenu74"], T), "double" => ecart(y, T), "conditionnel" => e, "conditionnel_ecart_type" => q])
end
formation()
