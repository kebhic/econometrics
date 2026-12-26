# Sélection sur observables, équations (3.1) à (3.10) : score, pondération, appariement, estimateur doublement robuste, poids d'entropie, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270403); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()))
mc(X, y) = (X' * X) \ (X' * y)
function logit(X, d)                                                 # score estimé (3.3), algorithme de Newton
    b = zeros(size(X, 2)); for _ in 1:50; p = 1 ./ (1 .+ exp.(-X * b)); s = ((X .* (p .* (1 .- p)))' * X) \ (X' * (d - p)); b += s; maximum(abs, s) < 1e-11 && break; end
    1 ./ (1 .+ exp.(-X * b))
end
function entropie(X, d)                                              # poids exp(x'λ) des non-traités (3.9) ; Newton avec pas réduit
    Z = X[:, 2:end]; Z = (Z .- mean(Z[d .== 1, :], dims = 1)) ./ std(Z, dims = 1); Z = Z[d .== 0, :]; l = zeros(size(Z, 2)); f(l) = log(sum(exp.(Z * l))); w = zeros(size(Z, 1))
    for _ in 1:100
        w = exp.(Z * l); w /= sum(w); g = Z' * w; H = (Z .* w)' * Z - g * g'; s = H \ g; t = 1.0; maximum(abs, g) < 1e-12 && break
        while f(l - t * s) > f(l) - 1e-4 * t * dot(g, s) && t > 1e-6; t /= 2; end; l -= t * s
    end
    w
end
ecart_std(v, d, w) = (mean(v[d .== 1]) - dot(w, v[d .== 0])) / sqrt((var(v[d .== 1]) + var(v[d .== 0])) / 2)                           # (3.7)
voisins(D) = D .<= minimum(D) + 1e-9                                 # plus proches voisins, tous les ex aequo
function traites(X, y, d)                                            # effet pour les traités, sept façons
    T = d .== 1; n = length(y); n1 = sum(T); p = logit(X, d); m0 = X * mc(X[.!T, :], y[.!T]); w = p[.!T] ./ (1 .- p[.!T]); w /= sum(w); v = entropie(X, d); a = mean(y[T]); c = p[.!T]; y0 = y[.!T]
    score = mean(y1 - mean(y0[voisins(abs.(c .- q))]) for (y1, q) in zip(y[T], p[T])); double = mean((y - m0)[T]) - dot(w, (y - m0)[.!T]); h = ifelse.(T, y - m0 .- double, -p ./ (1 .- p) .* (y - m0))     # (3.8), traités ; h : influence de chaque personne
    r = ["brut" => a - mean(y0), "regression" => mean((y - m0)[T]), "poids" => a - dot(w, y0), "entropie" => a - dot(v, y0), "score" => score, "double" => double, "ecart_type" => std(h) * sqrt(n) / n1, "utiles" => 1 / sum(abs2, w), "utiles_entropie" => 1 / sum(abs2, v), "score_max" => maximum(p)]; r, p, w, v
end
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end; lire(f) = (r = readdlm(f, ',', Float64, header = true); Dict(c => r[1][:, j] for (j, c) in enumerate(vec(r[2]))))
quatre(r) = filter(q -> q[1] in ("brut", "poids", "double", "ecart_type"), r)
hajek(y, f, p) = sum(f .* y ./ p) / sum(f ./ p) - sum((1 .- f) .* y ./ (1 .- p)) / sum((1 .- f) ./ (1 .- p))                            # (3.4), poids ramenés à une somme de 1
double(y, f, p, m1, m0) = m1 - m0 + f .* (y - m1) ./ p - (1 .- f) .* (y - m0) ./ (1 .- p)                                              # (3.8), tous

function fermes()                                                    # cent fermes : petites et grandes, aidées ou non
    N = [40.0, 10, 10, 40]; D = [1, 1, 0, 0]; Y = [5.0, 9, 3, 8]; e = [0.8, 0.2, 0.8, 0.2]; moy(w, k) = sum((w .* N .* Y)[D .== k]) / sum((w .* N)[D .== k]); un = ones(4); o = ifelse.(D .== 1, 1, e ./ (1 .- e)); q = ifelse.(D .== 1, 1 ./ e, 1 ./ (1 .- e))
    sortir("main", ["brut" => moy(un, 1) - moy(un, 0), "tous" => moy(q, 1) - moy(q, 0), "aidees" => moy(o, 1) - moy(o, 0), "utiles" => sum((o .* N)[3:4])^2 / sum((o .^ 2 .* N)[3:4]), "voisins" => mean([9 - 6, 12 - 11, 10 - 9])])
end
fermes()
function formation()                                                 # 185 formés, 15 992 hommes de l'enquête
    d = lire("../donnees/formation.csv"); prendre(i) = Dict(k => v[i] for (k, v) in d)
    function variables(s, avec75 = true); X = hcat(ones(length(s["age"])), s["age"] / 10, s["age"] .^ 2 / 100, s["sans_diplome"], s["marie"], s["revenu74"] / 1000, s["revenu74"] .== 0); avec75 ? hcat(X, s["revenu75"] / 1000, s["revenu75"] .== 0) : X; end
    s = prendre((d["formation"] .== 1) .| (d["tirage"] .== 0)); X = variables(s); y = s["revenu78"]; f = s["formation"]; r, p, w, v = traites(X, y, f); T = f .== 1
    Z = hcat([s[k] for k in ("age", "sans_diplome", "marie", "revenu74", "revenu75")]...); Z = Z ./ std(Z, dims = 1); Z0 = Z[.!T, :]; m0 = X * mc(X[.!T, :], y[.!T]); y0 = y[.!T]; mt = m0[.!T]
    A = [(k = voisins(vec(sum((Z0 .- Z[i:i, :]) .^ 2, dims = 2))); a = y[i] - mean(y0[k]); (a, a - m0[i] + mean(mt[k]))) for i in findall(T)]                                                  # appariement sur les variables elles-mêmes (3.6), puis correction
    sortir("formation", [r; ["variables" => mean(first.(A)), "corrige" => mean(last.(A)), "proches" => sum(p[.!T] .> 0.1), "negligeables" => 100 * mean(p[.!T] .< 0.01), "formes_sous_1" => 100 * mean(p[T] .< 0.01)]])
    un = fill(1 / sum(.!T), sum(.!T))
    for (nom, val) in ("age" => s["age"], "sans_diplome" => s["sans_diplome"], "marie" => s["marie"], "revenu74" => s["revenu74"], "sans_revenu74" => X[:, 7], "revenu75" => s["revenu75"], "sans_revenu75" => X[:, 9]); sortir("equilibre_$nom", ["avant" => ecart_std(val, f, un), "poids" => ecart_std(val, f, w), "entropie" => abs(ecart_std(val, f, v)) < 1e-9]); end
    sortir("placebo", quatre(traites(variables(s, false), s["revenu75"], f)[1]))                                                       # effet « sur » 1975, avant la formation
    z = prendre(d["formation"] .== 0); sortir("sans_formation", quatre(traites(variables(z), z["revenu78"], z["tirage"])[1]))           # 260 candidats non formés contre l'enquête : le vrai effet est nul
end
formation()
function epargne()                                                   # 9 275 ménages, plan d'épargne de l'employeur
    d = lire("../donnees/epargne.csv"); y = d["patrimoine"]; f = d["eligible"]; T = f .== 1; n = length(y); X = hcat(ones(n), d["revenu"] / 10, d["revenu"] .^ 2 / 1000, d["age"] / 10, d["age"] .^ 2 / 100, d["marie"], d["taille"]); r, p, w, v = traites(X, y, f); sortir("epargne", [r; ["score_min" => minimum(p), "part" => 100 * mean(T)]])
    un = fill(1 / sum(.!T), sum(.!T)); for k in ("revenu", "age", "marie", "taille"); sortir("epargne_$k", ["avec" => mean(d[k][T]), "sans" => mean(d[k][.!T]), "avant" => ecart_std(d[k], f, un), "poids" => ecart_std(d[k], f, w)]); end
    m1 = X * mc(X[T, :], y[T]); m0 = X * mc(X[.!T, :], y[.!T]); h = double(y, f, p, m1, m0); sortir("tous", ["regression" => mean(m1 - m0), "poids" => hajek(y, f, p), "double" => mean(h), "ecart_type" => std(h) / sqrt(n)])
    for (i, (a, b)) in enumerate(((0, 20), (20, 30), (30, 40), (40, 60), (60, 999))); k = a .<= d["revenu"] .< b; sortir("tranche$i", ["menages" => sum(k), "effet" => mean(h[k]), "ecart_type" => std(h[k]) / sqrt(sum(k))]); end
end
epargne()
function simulation()                                                # 400 échantillons de 500 personnes ; effet 1 ; x et x² comptent ; le modèle faux oublie x²
    F = zeros(400, 9)
    for i in 1:400
        x = [4 * u01() - 2 for _ in 1:500]; q = 1 ./ (1 .+ exp.(0.5 .- 0.5 * x - 0.3 * x .^ 2)); f = [u01() < a ? 1.0 : 0.0 for a in q]; y = f + x + x .^ 2 + [normale() for _ in 1:500]; T = f .== 1; L = (hcat(ones(500), x, x .^ 2), hcat(ones(500), x))
        M = [(X * mc(X[T, :], y[T]), X * mc(X[.!T, :], y[.!T])) for X in L]; E = [logit(X, f) for X in L]
        F[i, :] = [mean(y[T]) - mean(y[.!T]); [mean(a - b) for (a, b) in M]; [hajek(y, f, p) for p in E]; [mean(double(y, f, p, a, b)) for (a, b) in M for p in E]]
    end
    for (j, c) in enumerate(("brut", "regression_juste", "regression_fausse", "poids_justes", "poids_faux", "double_juste_juste", "double_juste_faux", "double_faux_juste", "double_faux_faux")); sortir("sim", [c => mean(F[:, j]), c * "_dispersion" => std(F[:, j], corrected = false)]); end
end
simulation()
