# Résultats potentiels et graphes causaux, équations (1.1) à (1.8) : décomposition d'un écart, formule de la porte arrière, quatre graphes simulés, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
y1, y0, T = [5.0, 6, 4, 7, 8, 6], [2.0, 3, 1, 6, 7, 5], Bool[1, 1, 1, 0, 0, 0]; t = y1 - y0                                            # six personnes dont on verrait tout
sortir("main", ["moyen" => mean(t), "traites" => mean(t[T]), "autres" => mean(t[.!T]), "ecart" => mean(y1[T]) - mean(y0[.!T]), "depart" => mean(y0[T]) - mean(y0[.!T]), "effets" => mean(.!T) * (mean(t[T]) - mean(t[.!T]))])
m1, m0, n1, n0 = [5.0, 9], [3.0, 8], [40, 10], [10, 40]; nf = n1 + n0                                                                  # cent fermes, petites puis grandes
sortir("ferme", ["ecart" => dot(m1, n1) / sum(n1) - dot(m0, n0) / sum(n0), "moyen" => dot(m1 - m0, nf) / sum(nf), "traites" => dot(m1 - m0, n1) / sum(n1)])

g = readdlm("../donnees/admissions.csv", ',', header = true)[1]; F = g[:, 2] .== 1; n = Float64.(g[:, 3]); a = Float64.(g[:, 4]); p = a ./ n                                             # 4 526 candidatures, six départements
pf = sum(a[F]) / sum(n[F]); ph = sum(a[.!F]) / sum(n[.!F]); w = (n[F] + n[.!F]) / sum(n); vp = p .* (1 .- p) ./ n
sortir("admission", ["femmes" => 100 * pf, "hommes" => 100 * ph, "ecart" => 100 * (pf - ph), "erreur" => 100 * sqrt(pf * (1 - pf) / sum(n[F]) + ph * (1 - ph) / sum(n[.!F])), "a_departement_egal" => 100 * dot(w, p[F] - p[.!F]), "erreur_egal" => 100 * sqrt(sum(w .^ 2 .* (vp[F] + vp[.!F])))])
for (k, x) in enumerate('A':'F'); sortir("dep_$x", ["femmes" => 100 * p[F][k], "hommes" => 100 * p[.!F][k], "part_femmes" => 100 * n[F][k] / sum(n[F]), "part_hommes" => 100 * n[.!F][k] / sum(n[.!F])]); end

g, tete = readdlm("../donnees/formation.csv", ',', Float64, header = true); col(c) = g[:, findfirst(==(c), vec(tete))]; y = col("revenu78"); T = col("formation") .== 1                      # 185 hommes formés, 260 candidats non tirés, 15 992 hommes d'une enquête
groupes = ["tirage" => (.!T) .& (col("tirage") .== 1), "enquete" => col("tirage") .== 0]; classe(x, bornes) = [count(<=(v), bornes) for v in x]
age, r74, r75 = classe(col("age"), (22, 27, 35)), classe(col("revenu74"), (1, 5000, 10000)), classe(col("revenu75"), (1, 3000, 8000)); profil = age + 10 * col("sans_diplome") + 100 * col("marie")
portes = ["aucune" => 0.0 * age, "profil" => profil, "revenus" => r74 + 10.0 * r75, "toutes" => profil + 1000 * r74 + 10000 * r75]; v(G) = var(y[G]) / sum(G)
for (nom, C) in groupes
    for (porte, s) in portes                                         # effet pour les formés (1.6) : écart dans chaque case, pesé par le nombre de formés
        cases = intersect(unique(s[T]), unique(s[C])); q = [count(==(k), s[T]) for k in cases]; e = [mean(y[T .& (s .== k)]) - mean(y[C .& (s .== k)]) for k in cases]; sortir(nom, [porte => dot(q, e) / sum(q), porte * "_compares" => sum(q), porte * "_cases" => length(cases)])
    end
    s = portes[3][2]; k = [j for j in unique(s[T]) if sum(T .& (s .== j)) > 1 && sum(C .& (s .== j)) > 1]; sortir(nom, ["erreur_aucune" => sqrt(v(T) + v(C)), "erreur_revenus" => sqrt(sum((sum(T .& (s .== j)) / sum(T))^2 * (v(T .& (s .== j)) + v(C .& (s .== j))) for j in k))])
end
for (j, x) in ("formes" => T, "tires" => groupes[1][2], "enquete" => groupes[2][2]); sortir("avant_$j", ["revenu74" => mean(col("revenu74")[x]), "revenu75" => mean(col("revenu75")[x]), "sans_revenu" => 100 * mean(col("revenu74")[x] .== 0)]); end

const etat = Ref(20270401); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()))
pente(y, X...) = (hcat(ones(length(y)), X...)\y)[2]
function essai()                                                     # 500 observations ; vrai effet total : 1 ; sans contrôle, puis avec
    e = permutedims(reshape([normale() for _ in 1:2500], 5, 500)); x = e[:, 1]; d = x + e[:, 2]; y = d + x + e[:, 3]; r = [pente(y, d), pente(y, d, x)]                      # fourche : x agit sur d et sur y
    d = e[:, 1]; m = d + e[:, 2]; y = m + e[:, 3]; append!(r, [pente(y, d), pente(y, d, m)])                                            # chaîne : d agit par m
    d = e[:, 1]; y = d + e[:, 2]; c = d + y + e[:, 3]; append!(r, [pente(y, d), pente(y, d, c)])                                        # collision : d et y agissent sur c
    d = e[:, 1] + e[:, 2]; y = d + e[:, 3] + e[:, 4]; x = e[:, 1] + e[:, 3] + e[:, 5]; append!(r, [pente(y, d), pente(y, d, x)])        # forme en M : x vient avant d, mais c'est une collision
end
B = mean([essai() for _ in 1:200]); sortir("sim", [a * b for a in ("fourche", "chaine", "collision", "forme_m") for b in ("", "_controle")] .=> B)
