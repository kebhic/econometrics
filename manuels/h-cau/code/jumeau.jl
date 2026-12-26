# Contrôle synthétique, équations (8.1) à (8.9) : poids positifs, essais à blanc, tabac en Californie, choc pétrolier de 1986 en Algérie, surajustement, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270408); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()))
function poids(y, X)                                                 # (8.4) et (8.5) : on ajoute un donneur à la fois, on retire ceux dont le poids devient négatif
    E = X .- y; M = E' * E; J = size(M, 1); w = zeros(J); P = [argmin(diag(M))]; w[P] .= 1; tol = 1e-10 * tr(M) / J
    for _ in 1:500
        r = M * w; r .-= dot(w, r); r[P] .= 0; j = argmin(r); (r[j] > -tol || length(P) >= length(y)) && break
        push!(P, j); while true
            s = M[P, P] \ ones(length(P)); s ./= sum(s); if minimum(s) > 1e-12; w .= 0; w[P] = s; break; end
            o = w[P]; i = s .<= 1e-12; v = o + minimum(o[i] ./ (o[i] - s[i])) * (s - o); g = v .> 1e-12; P = P[g]; w .= 0; w[P] = v[g]
        end
    end
    w
end
function ecart(Y, i, D, avant, cst = false)                          # écart entre l'unité i et son jumeau, construit avec les donneurs D sur les dates d'avant ; cst : (8.6)
    y = Y[:, i]; X = Y[:, D]; k = mean(y[avant]) * cst; X = X .- mean(X[avant, :], dims = 1) .* cst; w = poids(y[avant] .- k, X[avant, :]); (w, y .- k .- X * w)
end
rmc(e) = sqrt(mean(abs2, e))
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end

function exemple()                                                   # deux donneurs, deux dates avant, une après
    y = [10.0, 12, 11]; A = [8.0, 9, 12]; B = [14.0, 18, 21]; a = (A-y)[1:2]; b = (B-y)[1:2]; w = -dot(b, a - b) / dot(a - b, a - b); z = w * A[3] + (1 - w) * B[3]
    sortir("main", ["poids_a" => w, "poids_b" => 1 - w, "jumeau" => z, "effet" => y[3] - z, "double_difference" => (11 - 11) - (16.5 - (8 + 9 + 14 + 18) / 4)])
end
exemple()
function etude(nom, Y, an, i, t0, faux, sel)                         # effet, essais à blanc dans l'espace et dans le temps, un donneur en moins
    n = size(Y, 2); D = setdiff(1:n, i); av = an .<= t0; ap = .!av; w, e = ecart(Y, i, D, av); f = ecart(Y, i, D, av, true)[2]; R = [(z = ecart(Y, k, setdiff(D, k), av)[2]; rmc(z[ap]) / rmc(z[av])) for k in 1:n]                     # (8.7) et (8.8)
    dd = Y[:, i] - vec(mean(Y[:, D], dims = 2)); s = [mean(ecart(Y, i, setdiff(D, D[k]), av)[2][ap]) for k in findall(w .> 0.01)]; z = ecart(Y, i, D, an .<= faux)[2]; g = sum(R .>= R[i])
    sortir(nom, ["donneurs" => length(D), "poids_utiles" => sum(w .> 1e-9), "erreur_avant" => rmc(e[av]), "effet_moyen" => mean(e[ap]), "effet_final" => e[end], "effet_constante" => mean(f[ap]), "final_constante" => f[end], "double_difference" => mean(dd[ap]) - mean(dd[av]), "rapport" => R[i], "rang" => g, "p" => g / n, "sans_un_min" => minimum(s), "sans_un_max" => maximum(s), "faux_essai" => mean(z[(an .> faux) .& av]), "faux_essai_final" => z[av][end]])
    for k in sel; w[k] > 1e-9 && sortir(nom * "_poids", [k => w[k]]); end; e
end
function tabac()                                                     # cigarettes, 39 États américains
    M = readdlm("../donnees/tabac.csv", ',', header = true)[1]; an = 1970:2000; Y = reshape(Float64.(M[:, 3]), 31, 39); e = etude("tabac", Y, an, findfirst(==("Californie"), M[1:31:end, 1]), 1988, 1980, 1:38)
    for a in (1989, 1994, 2000); sortir("tabac", ["ecart_$a" => e[a-1969]]); end
end
tabac()
function algerie()                                                   # PIB par habitant, Algérie et donneurs
    M = readdlm("../donnees/pib_algerie.csv", ',', header = true)[1]; an = 1970:1991; G = M[1:22:end, 3]; Y = log.(reshape(Float64.(M[:, 4]), 22, 33)); e = etude("algerie", Y[:, (G .== "algerie") .| (G .== "grand")], an, 1, 1985, 1979, 1:21)
    for a in 1986:1991; sortir("algerie", ["ecart_$a" => e[a-1969]]); end; etude("large", Y, an, 1, 1985, 1979, 1:32); K = abs.(Y[16, :] .- Y[16, 1]) .< log(2)                                          # autres listes : revenu de 1985 entre la moitié et le double
    etude("etroite", Y[:, K], an, 1, 1985, 1979, 1:sum(K)-1); K = K .& ((G .== "algerie") .| (G .== "grand")); etude("stricte", Y[:, K], an, 1, 1985, 1979, 1:sum(K)-1)
end
algerie()
function simulation(J = 20, B = 300)                                 # aucun effet : un facteur commun (8.3), 20 donneurs, 5 dates après
    for T0 in (4, 12, 40)
        Q = zeros(B, 4); av = 1:T0+5 .<= T0
        for b in 1:B
            m = [1 + 0.5 * normale() for _ in 1:J+1]; L = 0.0; Y = zeros(T0 + 5, J + 1); for t in 1:T0+5; L += normale(); Y[t, :] = L * m + [normale() for _ in 1:J+1]; end
            e = ecart(Y, 1, 2:J+1, av)[2]; z = Y[:, 1] - vec(mean(Y[:, 2:end], dims = 2)); z .-= mean(z[av]); Q[b, :] = [rmc(e[av]), rmc(e[.!av]), rmc(z[av]), rmc(z[.!av])]
        end
        sortir("sim_$T0", zip(("avant", "apres", "dd_avant", "dd_apres"), mean(Q, dims = 1)))
    end
end
simulation()
