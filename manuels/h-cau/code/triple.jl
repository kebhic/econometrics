# Triple différence et études d'événement, équations (6.1) à (6.9) : écart interne, essai à blanc, année de référence, sensibilité, test préalable, bibliothèque standard
using DelimitedFiles, Printf, Statistics

const etat = Ref(20270406); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()))
function tirer(n, k); v = collect(1:n); for i in 1:k; j = i + floor(Int, u01() * (n - i + 1)); v[i], v[j] = v[j], v[i]; end; v[1:k]; end   # k régions tirées au sort parmi n, sans remise
ecart(v, T) = mean(v[T]) - mean(v[.!T])
neyman(v, T) = sqrt(var(v[T]) / sum(T) + var(v[.!T]) / sum(.!T))
rupture(d, s, pas) = (V = maximum(abs, diff(d)); (V, abs(s) / (pas * V)))                                                              # (6.8) : plus grande secousse d'avant, puis M à partir duquel l'effet peut être nul
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
lignes(v, K) = Matrix(reshape(v, K, :)')

function exemple()                                                   # deux wilayas, jeunes et adultes ; puis un calcul de sensibilité
    V, m = rupture([-0.5, -0.3, 0], 1.2, 1); j = (42 - 30) - (31 - 28); a = (67 - 60) - (60 - 58)
    sortir("main", ["double_jeunes" => j, "double_adultes" => a, "triple" => j - a, "interne" => (42 - 67) - (30 - 60) - ((31 - 60) - (28 - 58)), "secousse" => V, "rupture_0" => m, "rupture_1" => rupture([-0.5, -0.3, 0], 2.0, 2)[2]])
end
exemple()
function alcool()                                                    # 48 États américains, âge légal pour acheter de l'alcool
    M = readdlm("../donnees/alcool.csv", ',', header = true); J = Dict(c => j for (j, c) in enumerate(vec(M[2]))); f(c) = lignes(Float64.(M[1][:, J[c]]), 7); an = 1982:1988; L = f("age_legal")
    A = vec(all(L .== 21, dims = 2)); T = vec(all(L[:, 1:3] .< 21, dims = 2)) .& (L[:, 7] .== 21); garde = A .| T; G = T[garde]; P0 = an .<= 1984; P1 = an .>= 1987; sortir("alcool", ["toujours" => sum(A), "releves" => sum(T)])
    function periode(c, a); N = f("$(c)_$a")[garde, :]; Q = f("pop_$a")[garde, :]; t(P) = log.(vec(sum(N[:, P], dims = 2)) ./ vec(sum(Q[:, P], dims = 2))); t(P1) - t(P0); end                                        # variation du logarithme du taux, une par État
    R = Dict{String,Vector{Float64}}()
    for c in ("nuit", "jour"); j, a = periode(c, "18_20"), periode(c, "21_24"); R[c] = j - a; sortir(c, ["jeunes" => ecart(j, G), "jeunes_ecart_type" => neyman(j, G), "aines" => ecart(a, G), "aines_ecart_type" => neyman(a, G), "triple" => ecart(j - a, G), "triple_ecart_type" => neyman(j - a, G)]); end     # (6.1), avec (6.4)
    s = R["nuit"]; t0 = abs(ecart(s, G)); c = 0; for _ in 1:4000; H = falses(length(s)); H[tirer(length(s), sum(G))] .= true; c += abs(ecart(s, H)) >= t0 - 1e-9; end
    q = R["nuit"] - R["jour"]; sortir("nuit", ["p_permutation" => c / 4000, "moins_jour" => ecart(q, G), "moins_jour_ecart_type" => neyman(q, G)])                                                                # (6.9)
    taux(c, a) = log.((f("$(c)_$a")[garde, :] .+ 0.5) ./ f("pop_$a")[garde, :]); Z = taux("nuit", "18_20") - taux("nuit", "21_24"); B = vec(mean(Z[:, P0], dims = 2)); E = zeros(7)                                    # écart interne, année par année
    for (h, a) in enumerate(an); u = Z[:, h] - Z[:, 3]; w = Z[:, h] - B; E[h] = ecart(u, G); sortir("an$a", ["ref_1984" => E[h], "ref_1984_ecart_type" => neyman(u, G), "ref_moyenne" => ecart(w, G), "ref_moyenne_ecart_type" => neyman(w, G)]); end     # (6.5) et (6.6)
    V, m = rupture(E[1:3], E[6], 3); sortir("alcool", ["secousse" => V, "rupture_1987" => m])
end
alcool()
function emploi()                                                    # chapitre 5 : salaire minimum et emploi des jeunes
    M = readdlm("../donnees/salaire_minimum.csv", ',', Float64, header = true)[1]; Y = lignes(M[:, 4], 5); H = Int.(M[1:5:end, 3]); C = H .== 0; D = zeros(8)
    for r in -4:3; e = 0.0; w = 0.0; for g in (2004, 2006, 2007); if 2003 <= g + r <= 2007; S = H .== g; z = Y[:, g+r-2002] - Y[:, g-2003]; e += sum(S) * (mean(z[S]) - mean(z[C])); w += sum(S); end; end; D[r+5] = e / w; end
    sortir("emploi", ["secousse" => rupture(D[1:4], 1, 1)[1]; ["rupture_$r" => rupture(D[1:4], D[r+5], r + 1)[2] for r in 0:3]])
end
emploi()
function sud()                                                       # chapitre 4 : le Sud algérien, référence 2012
    M = readdlm("../donnees/creations.csv", ',', header = true)[1]; M = M[M[:, 2] .<= 2014, :]; Y = log.(lignes(Float64.(M[:, 4]), 12)); S = M[1:12:end, 3] .== 1; e = [ecart(Y[:, h] - Y[:, 10], S) for h in 1:12]
    V, m = rupture(e[1:10], e[12], 2); sortir("sud", ["secousse" => V, "rupture_2014" => m])
end
sud()
function prealable()                                                 # test préalable : 40 régions, dates de -3 à 2, aucun effet, mais une pente de 0,3 par date chez les touchées
    T = 1:40 .<= 20; F = zeros(1000, 3)
    for b in 1:1000; Y = lignes([normale() for _ in 1:240], 6) + 0.3 * T * (-3:2)'; z = Y .- Y[:, 3]; r = [ecart(z[:, h], T) / neyman(z[:, h], T) for h in (1, 2, 6)]; F[b, :] = [max(abs(r[1]), abs(r[2])) <= 1.96, ecart(z[:, 6], T), abs(r[3]) > 1.96]; end
    ok = F[:, 1] .== 1; sortir("test", ["rassure" => 100 * mean(ok), "effet" => mean(F[:, 2]), "effet_si_rassure" => mean(F[ok, 2]), "fausse_alerte" => 100 * mean(F[:, 3]), "fausse_alerte_si_rassure" => 100 * mean(F[ok, 3])])
end
prealable()
