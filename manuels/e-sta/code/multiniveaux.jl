# Modèles multiniveaux, équations (7.1) à (7.9) : trois niveaux, pentes par pays, estimation rapprochée, prévision, simulations, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

intra(Z) = Z .- mean(Z, dims = 2)
lignes(Z) = vec(sum(Z, dims = 2))
function pentes(Y, X)                                                # une régression par individu : pente, variance (7.3)
    x = intra(X); z = intra(Y); S = lignes(x .^ 2); b = lignes(x .* z) ./ S; b, lignes((z - b .* x) .^ 2) / (size(Y, 2) - 2) ./ S
end
function ajuste(b, v, t, Z)                                          # moindres carrés pondérés par 1 / (tau2 + v), et dérivée de la vraisemblance restreinte
    w = 1 ./ (t .+ v); A = inv(Z' * (w .* Z)); g = A * (Z' * (w .* b)); r = b - Z * g; sum(w) - tr(A * (Z' * (w .^ 2 .* Z))) - sum(w .^ 2 .* r .^ 2), g, sqrt.(diag(A))
end
function reml(b, v, Z = ones(length(b), 1))                          # variance des pentes par vraisemblance restreinte : on cherche le zéro de la dérivée par dichotomie
    bas = 0.0; haut = 10 * var(b); if ajuste(b, v, 0.0, Z)[1] >= 0; haut = 0.0; end
    if haut > 0; for _ in 1:80; m = (bas + haut) / 2; if ajuste(b, v, m, Z)[1] < 0; bas = m; else; haut = m; end; end; end
    t = (bas + haut) / 2; _, g, e = ajuste(b, v, t, Z); t, g, e
end
rapprocher(b, v, t, m) = (p = t ./ (t .+ v); (p .* b .+ (1 .- p) .* m, p))                                       # (7.6)
sortir(nom, t) = for (c, val) in t; @printf("%-28s %.10g\n", "$(nom)_$c", val); end

b = [0.2, 0.2, 0.5, 1.1]; v = [0.04, 0.04, 0.04, 0.12]; t = var(b) - mean(v); _, m, e = ajuste(b, v, t, ones(4, 1)); r, p = rapprocher(b, v, t, m[1])                                        # calcul à la main : quatre pays
sortir("main", ["tau2" => t, "moyenne" => m[1], "ecart_type" => e[1], "poids_A" => p[1], "poids_D" => p[4], "rapprochee_A" => r[1], "rapprochee_C" => r[3], "rapprochee_D" => r[4]])
d = readdlm("../donnees/panel.csv", ',', header = true)[1]; garde = d[1:30:end, 1] .!= "VEN"; codes = d[1:30:end, 1][garde]; col(j) = permutedims(reshape(Float64.(d[:, j]), 30, 144))[garde, :]   # sans le Venezuela (chapitre 2)
q, tete = readdlm("../donnees/pays.csv", ',', header = true); ici(c) = findfirst(==(c), vec(tete)); continent = Dict(zip(q[:, ici("code")], q[:, ici("continent")])); ou = [continent[c] for c in codes]
y = log.(col(5) ./ col(8)); k = log.(col(6) ./ col(8)); h = log.(col(9)); l = log.(col(8)); diffe(Z) = Z[:, 2:end] - Z[:, 1:end-1]
function niveaux(Z)                                                  # parts de la variance : continent, pays, temps (7.2)
    N, T = size(Z); m = vec(mean(Z, dims = 2)); G = [findall(==(c), ou) for c in unique(ou)]; J = length(G); s = sum((Z .- m) .^ 2) / (N * (T - 1))
    P = T * sum(sum((m[i] .- mean(m[i])) .^ 2) for i in G) / (N - J); C = T * sum(length(i) * (mean(m[i]) - mean(m))^2 for i in G) / (J - 1); n0 = (N - sum(length(i)^2 for i in G) / N) / (J - 1)
    p = max(0, (P - s) / T); c = max(0, (C - P) / (T * n0)); ["continent" => c / (c + p + s), "pays" => p / (c + p + s), "temps" => s / (c + p + s)]
end
for (nom, Z) in (("production", y), ("capital", k), ("education", h), ("croissance", diffe(y))); sortir("niveaux_" * nom, niveaux(Z)); end

variation(Z) = (D = diffe(Z); D .- mean(D, dims = 1))                # variation annuelle, moins la moyenne mondiale de l'année
dy = variation(y); dk = variation(k); dl = variation(l); b, v = pentes(dy, dk); t, m, e = reml(b, v); r, p = rapprocher(b, v, t, m[1]); tau = sqrt(t)
sortir("pentes", ["moyenne" => m[1], "ecart_type" => e[1], "tau" => tau, "tau_swamy" => sqrt(var(b) - mean(v)), "effets_fixes" => sum(intra(dk) .* dy) / sum(intra(dk) .^ 2), "dispersion_propres" => std(b), "dispersion_rapprochees" => std(r), "negatives_propres" => sum(b .< 0), "negatives_rapprochees" => sum(r .< 0), "bas" => m[1] - 1.96 * tau, "haut" => m[1] + 1.96 * tau])
for c in ("DZA", "MAR", "CHN", "RUS", "CAF"); i = findfirst(==(c), codes); sortir("pays_" * c, ["propre" => b[i], "ecart_type" => sqrt(v[i]), "poids" => p[i], "rapprochee" => r[i]]); end
a = vec(mean(h, dims = 2)); th, gh, eh = reml(b, v, [ones(143) a .- mean(a)]); sortir("education", ["pente" => gh[2], "ecart_type" => eh[2], "tau" => sqrt(th)])                          # la pente dépend-elle de l'éducation du pays ? (7.8)
part = vec(var(dl, dims = 2) ./ var(dk, dims = 2)); i = findfirst(==("DZA"), codes); separe(j) = (A = [vec(intra(dk + dl)[j, :]) vec(intra(dl)[j, :])]; z = vec(intra(dy + dl)[j, :]); c = A \ z; (c[1], sqrt(sum((z - A * c) .^ 2) / (length(z) - 2 - length(j)) * inv(A' * A)[1, 1])))
sortir("emploi", ["part_mediane" => median(part), "part_DZA" => part[i], "pente_DZA" => separe([i])[1], "ecart_type_DZA" => separe([i])[2], "pente_tous" => separe(1:143)[1]])             # emploi séparé : production totale sur capital total et emploi
b1, v1 = pentes(dy[:, 1:15], dk[:, 1:15]); b2, _ = pentes(dy[:, 16:29], dk[:, 16:29]); t1, m1, _ = reml(b1, v1); erreur(c) = 100 * sqrt(mean((intra(dy[:, 16:29]) .- c .* intra(dk[:, 16:29])) .^ 2))
sortir("prevision", ["propre" => erreur(b1), "commune" => erreur(m1[1]), "rapprochee" => erreur(rapprocher(b1, v1, t1, m1[1])[1]), "aucune" => erreur(0.0), "correlation" => cor(b1, b2)])       # pentes de 1991 à 2005, erreurs de 2006 à 2019

etat = Ref(20270207); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01())); normales(n) = [normale() for _ in 1:n]
tableau(N, T) = permutedims(reshape(normales(N * T), T, N))
function essai(N, T, tau)
    X = tableau(N, T); c = 0.5 .+ tau * normales(N); b, v = pentes(c .* X + tableau(N, T), X); t, m, _ = reml(b, v)
    [mean((b - c) .^ 2) mean((m[1] .- c) .^ 2) mean((rapprocher(b, v, t, m[1])[1] - c) .^ 2) t == 0]
end
for (nom, N, T, tau) in (("court", 50, 8, 0.3), ("long", 50, 29, 0.3), ("identiques", 50, 8, 0.0), ("cinq_groupes", 5, 8, 0.3))                                                             # 500 panels par cas ; pente moyenne 0,5 ; erreurs de variance 1
    D = vec(mean(reduce(vcat, [essai(N, T, tau) for _ in 1:500]), dims = 1)); sortir("sim_" * nom, ["propre" => sqrt(D[1]), "commune" => sqrt(D[2]), "rapprochee" => sqrt(D[3]), "tau_nul" => D[4]])
end
