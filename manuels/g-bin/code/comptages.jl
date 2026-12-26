# Comptages et commerce, équations (7.1) à (7.10) : Poisson, binomial négatif, haie, excès de zéros, PPML avec effets fixes de pays, simulations, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

L(z) = 1 / (1 + exp(-z)); lnL(z) = z > 0 ? -log1p(exp(-z)) : z - log1p(exp(z)); lnfact(k) = sum(log, 1:k; init = 0.0)
function poisson(y, X)                                               # Newton sur (7.4) ; rend les coefficients, les écarts-types simples, puis robustes (7.5), et les moyennes
    b = zeros(size(X, 2)); b[1] = log(mean(y))
    for _ in 1:100; m = exp.(X * b); pas = (X' * (m .* X)) \ (X' * (y - m)); b += pas; maximum(abs, pas) < 1e-12 && break; end
    m = exp.(X * b); A = inv(X' * (m .* X)); G = X .* (y - m); b, sqrt.(diag(A)), sqrt.(diag(A * G' * G * A)), m
end
function sommet(fonction, t, h = 1e-4)                               # maximum par la méthode de Newton ; fonction rend la valeur et le score ; dérivée seconde par différences du score
    k = length(t); pointe(j) = [i == j ? h : 0.0 for i in 1:k]; courbure(t) = reduce(hcat, [(fonction(t + pointe(j))[2] - fonction(t - pointe(j))[2]) / (2 * h) for j in 1:k]); l, g = fonction(t)
    for _ in 1:200
        H = courbure(t); pas = (H + H') \ (-2 * g); a = 1.0; dot(pas, g) < 0 && (pas = g / maximum(abs, g) / 5)                       # le sommet n'est pas dans cette direction : on suit la pente
        local u, m, q
        while true; u = t + a * pas; m, q = fonction(u); (m >= l - 1e-9 || a < 1e-8) && break; a /= 2; end
        t, l, g = u, m, q; maximum(abs, a * pas) < 1e-9 && break
    end
    H = courbure(t); t, sqrt.(diag(inv(-(H + H') / 2))), l
end
function nb(y, X, t)                                                 # logarithme de (7.7) et ses dérivées par rapport à ln mu et à ln alpha ; t : coefficients, puis ln alpha
    m = exp.(X * t[1:end-1]); a = exp(t[end]); r = 1 / a; j = 0:Int(maximum(y))-1; S = [0; cumsum(log.(j .+ r))]; T = [0; cumsum(1 ./ (j .+ r))]; F = [0; cumsum(log.(j .+ 1.0))]; i = Int.(y) .+ 1; c = log1p.(a * m)
    S[i] - F[i] - (r .+ y) .* c + y .* log.(a * m), (y - m) ./ (1 .+ a * m), -r * T[i] + r * c - (r .+ y) .* a .* m ./ (1 .+ a * m) + y
end
binomial_negatif(y, X) = t -> ((l, u, v) = nb(y, X, t); (sum(l), [X' * u; sum(v)]))
haie(y, X) = t -> ((l, u, v) = nb(y, X, t); (l0, u0, v0) = nb(0 * y, X, t); p = exp.(l0); q = p ./ (1 .- p); (sum(l - log.(1 .- p)), [X' * (u + q .* u0); sum(v + q .* v0)]))         # partie positive de (7.8) : binomial négatif sachant y > 0
function zeros_en_trop(y, X)                                         # excès de zéros (7.9) ; t : logit du groupe « jamais », puis binomial négatif
    k = size(X, 2); o = y .== 0
    t -> (z = X * t[1:k]; (l, u, v) = nb(y, X, t[k+1:end]); h = max.(z, l); s = h + log.(exp.(z - h) + exp.(l - h)); w = o .* exp.(z - s); (sum(ifelse.(o, s, l)) + sum(lnL.(-z)), [X' * (w - L.(z)); X' * ((1 .- w) .* u); sum((1 .- w) .* v)]))
end
logit(y, X) = t -> (z = X * t; (sum(y .* z + lnL.(-z)), X' * (y - L.(z))))
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end

pres, loin = [16.0, 4, 1], [6.0, 0, 0]                               # deux comptages de moyenne 2 ; puis six flux de commerce
sortir("main", ["p0" => exp(-2), "p1" => 2 * exp(-2), "nb0" => (1 + 0.5 * 2)^(-2.0), "log_pres" => mean(log.(pres)), "log_loin" => log(6), "pente_log" => mean(log.(pres)) - log(6), "pente_ppml" => log(mean(pres) / mean(loin))])
g, tete = readdlm("../donnees/visites.csv", ',', Float64, header = true); noms = ["constante"; vec(tete)[2:end]]; y = g[:, 1]; n = length(y); X = hcat(ones(n), g[:, 2:end])                       # 4 406 personnes de 66 ans et plus, États-Unis
b, e, r, m = poisson(y, X); lp(k, m) = k * log(m) - m - lnfact(Int(k)); sortir("visites", ["moyenne" => mean(y), "variance" => var(y, corrected = false), "zeros" => mean(y .== 0), "vrais_poisson" => sum(lp.(y, m)), "zeros_poisson" => mean(exp.(-m)), "dispersion" => sum((y - m) .^ 2 ./ m) / (n - 7)])
sortir("poisson", noms .=> b); sortir("simple", noms .=> e); sortir("robuste", noms .=> r); t, e, l = sommet(binomial_negatif(y, X), [b; 0]); sortir("nb", [noms .=> t[1:7]; "alpha" => exp(t[8]); "vrais" => l; "zeros" => mean(exp.(nb(0 * y, X, t)[1]))]); sortir("ecart_nb", noms .=> e[1:7])
X0, X1 = copy(X), copy(X); X0[:, 7] .= 0; X1[:, 7] .= 1; mo(b, Z) = exp.(Z * b); u, _, l1 = sommet(logit(Float64.(y .> 0), X), zeros(7)); i = y .> 0; v, _, l2 = sommet(haie(y[i], X[i, :]), t)
sortir("haie", ["vrais" => l1 + l2; "alpha" => exp(v[8]); "passer_" .* noms .=> u; "nombre_" .* noms .=> v[1:7]])
esp(Z) = (L.(Z * u), mo(v[1:7], Z) ./ (1 .- exp.(nb(0 * y, Z, v)[1]))); (p0, c0), (p1, c1) = esp(X0), esp(X1)
sortir("assurance", ["poisson" => mean(mo(b, X1) - mo(b, X0)), "nb" => mean(mo(t[1:7], X1) - mo(t[1:7], X0)), "haie" => mean(p1 .* c1 - p0 .* c0), "une_visite" => mean(p1 - p0), "nombre" => mean(c1 - c0)])                                       # effet moyen d'une assurance privée, en visites
w, _, l3 = sommet(zeros_en_trop(y, X), [-1; 0; 0; -0.5; 0; 0; -0.5; t]); q = L.(X * w[1:7]); sortir("zinb", ["vrais" => l3; "jamais" => mean(q); "zeros" => mean(q + (1 .- q) .* exp.(nb(0 * y, X, w[8:15])[1])); "jamais_" .* noms .=> w[1:7]; "nombre_" .* noms .=> w[8:14]])
for k in 0:5; sortir("part_$k", ["observee" => mean(y .== k), "poisson" => mean(exp.(lp.(k, m))), "nb" => mean(exp.(nb(0 * y .+ k, X, t)[1]))]); end

P = readdlm("../donnees/pays.csv", ',', header = true)[1]; pays = String.(P[:, 1]); N = length(pays); rang = Dict(c => i for (i, c) in enumerate(pays)); d = readdlm("../donnees/commerce.csv", ',', header = true)[1]                             # 22 588 flux entre 166 pays, 2006, millions de dollars
o, a = [rang[c] for c in d[:, 1]], [rang[c] for c in d[:, 2]]; y = Float64.(d[:, 3]); V = ["distance", "frontiere", "langue", "accord", "monnaie"]; X = hcat(log.(Float64.(d[:, 4])), Float64.(d[:, 5:8])); paire = min.(o, a) * 1000 + max.(o, a)
function moindres(X, z, w, o, a)                                     # moindres carrés pondérés avec un effet par exportateur et un par importateur ; rend les pentes, les variables nettes des effets, la prévision
    k = size(X, 2); M = hcat(X, z); D = zeros(2N, 2N); B = zeros(2N, k + 1)
    for i in eachindex(w); local p, q = o[i], N + a[i]; D[p, p] += w[i]; D[q, q] += w[i]; D[p, q] += w[i]; D[q, p] += w[i]; for c in 1:k+1; B[p, c] += w[i] * M[i, c]; B[q, c] += w[i] * M[i, c]; end; end
    r = setdiff(1:2N, N + 1); C = zeros(2N, k + 1); C[r, :] = Symmetric(D[r, r]) \ B[r, :]; f = C[o, :] + C[N .+ a, :]                 # le premier pays importateur sert de référence
    Xn, zn = X - f[:, 1:k], z - f[:, k+1]; b = (Xn' * (w .* Xn)) \ (Xn' * (w .* zn)); b, Xn, z - zn + Xn * b
end
function groupe(Xn, w, r, c)                                         # écarts-types groupés par paire de pays
    B = inv(Xn' * (w .* Xn)); S = Dict{Int, Vector{Float64}}(); for i in eachindex(r); S[c[i]] = get(S, c[i], zeros(size(Xn, 2))) + Xn[i, :] * r[i]; end; sqrt.(diag(B * sum(s * s' for s in values(S)) * B))
end
function ppml(y, X, o, a)                                            # (7.4) avec des effets fixes : moindres carrés pondérés répétés
    m = (y .+ mean(y)) / 2; b = zeros(size(X, 2)); local Xn
    for _ in 1:200; c, Xn, f = moindres(X, log.(m) + (y - m) ./ m, m, o, a); m = exp.(f); fini = maximum(abs, c - b) < 1e-12; b = c; fini && break; end; b, Xn, m
end
s = y .> 0; un = ones(sum(s)); l, Xn, f = moindres(X[s, :], log.(y[s]), un, o[s], a[s]); sortir("log", V .=> l); sortir("ecart_log", V .=> groupe(Xn, un, log.(y[s]) - f, paire[s])); sortir("un", V .=> moindres(X, log.(y .+ 1), ones(length(y)), o, a)[1])
q, Xn, m = ppml(y, X, o, a); sortir("ppml", V .=> q); sortir("ecart_ppml", V .=> groupe(Xn, m, y - m, paire)); sortir("ppml_sans_zeros", V .=> ppml(y[s], X[s, :], o[s], a[s])[1])
pib = log.(Float64.(P[:, 2])); sortir("ppml_pib", ["constante"; V; "pib_origine"; "pib_destination"] .=> poisson(y / mean(y), hcat(ones(length(y)), X, pib[o], pib[a]))[1])
dz = d[:, 1] .== "DZA"; vois = dz .& in.(d[:, 2], Ref(("TUN", "MAR", "LBY")))
sortir("commerce", ["zeros" => mean(y .== 0), "zeros_algerie" => mean(y[dz] .== 0), "destinations" => sum(dz), "total_algerie" => sum(y[dz]), "prevu_algerie" => sum(m[dz]), "voisins" => sum(y[vois]), "voisins_prevu" => sum(m[vois]), "distance_log" => 2^l[1] - 1, "distance_ppml" => 2^q[1] - 1, "accord_log" => exp(l[4]) - 1, "accord_ppml" => exp(q[4]) - 1])
for c in ("ITA", "FRA", "ESP", "DEU", "USA", "CHN"); local i = findfirst(dz .& (d[:, 2] .== c)); sortir("algerie_$c", ["observe" => y[i], "prevu" => m[i]]); end

d = readdlm("../donnees/pme_2021.csv", ',', header = true)[1]; wil = String.(d[:, 1]); d = Float64.(d[:, 2:end]); y = d[:, 4]; hab = log.(d[:, 1]); X = hcat(ones(48), hab .- mean(hab), d[:, 2] / 10, d[:, 3] / 10); b, e, r, m = poisson(y, X); t, h, _ = sommet(binomial_negatif(y, X), [b; -2.0]); noms = ["constante", "population", "urbanisation", "analphabetisme"]     # entreprises créées en 2021 dans les 48 wilayas
sortir("pme", ["moyenne" => mean(y), "variance" => var(y, corrected = false), "dispersion" => sum((y - m) .^ 2 ./ m) / 44]); for w in ("Alger", "Bejaia", "Tipaza", "Tizi Ouzou", "Djelfa", "Oran"); local i = findfirst(==(w), wil); sortir("pme_" * replace(lowercase(w), " " => "_"), ["observe" => y[i], "prevu" => m[i]]); end
sortir("pme_poisson", noms .=> b); sortir("pme_simple", noms .=> e); sortir("pme_robuste", noms .=> r); sortir("pme_nb", [noms .=> t[1:4]; "alpha" => exp(t[5])]); sortir("pme_ecart_nb", noms .=> h[1:4]); sortir("pme_log", noms .=> (X \ log.(y)))
d = readdlm("../donnees/pme.csv", ',', header = true)[1]; sortir("pme_total", [string(a) => sum(d[d[:, 2] .== a, 4]) for a in (2003, 2014, 2019, 2020, 2021, 2022)])

etat = Ref(20270307); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()))
function comptage(q)                                                 # comptage très dispersé : Poisson dont la moyenne est tirée au hasard, alpha = 1
    h = -log(u01()) * q; w = u01(); k = 0; p = c = exp(-h); while w > c && k < 1000; k += 1; p *= h / k; c += p; end; Float64(k)
end
function essai()                                                     # 500 observations ; pente vraie 1 ; erreur de moyenne 1
    x = zeros(500); z = zeros(500); for i in 1:500; x[i] = normale(); z[i] = normale(); end; q = exp.(x); X = hcat(ones(500), x); res = Float64[]
    for v in (ones(500), 1 ./ q); s2 = log.(1 .+ v); y = q .* exp.(sqrt.(s2) .* z - s2 / 2); c, _, r, _ = poisson(y, X); append!(res, [((X' * X) \ (X' * log.(y)))[2], c[2], abs(c[2] - 1) < 1.96 * r[2]]); end                                     # variance proportionnelle au carré de la moyenne, puis à la moyenne
    c, e, r, _ = poisson(comptage.(q), X); [res; c[2]; abs(c[2] - 1) < 1.96 * e[2]; abs(c[2] - 1) < 1.96 * r[2]]
end
F = reduce(hcat, [essai() for _ in 1:300]); sortir("sim", ["log_carre", "ppml_carre", "couverture_carre", "log_moyenne", "ppml_moyenne", "couverture_moyenne", "comptage", "couverture_simple", "couverture_robuste"] .=> vec(mean(F, dims = 2)))
