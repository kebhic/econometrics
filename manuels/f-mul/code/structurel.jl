# VAR structurels, équations (3.1) à (3.12) : deux séries à la main, puis pétrole, monnaie et prix en Algérie, et une simulation, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270503); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
normales(n) = (v = [u01() for _ in 1:2cld(n, 2)]; a = sqrt.(-2 * log.(v[1:2:end])); [a .* cos.(2pi * v[2:2:end]); a .* sin.(2pi * v[2:2:end])][1:n])
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
function var_(Y, D, p)                                               # le VAR du chapitre 1
    n, k = size(Y); d = size(D, 2); Z = hcat(D[p+1:n, :], (Y[p+1-i:n-i, :] for i in 1:p)...); y = Y[p+1:n, :]; B = (Z' * Z) \ (Z' * y); U = y - Z * B
    (B = B, U = U, V = Symmetric(U' * U / (n - p - size(Z, 2))), A = [Matrix(B[d+k*(i-1)+1:d+k*i, :]') for i in 1:p])
end
reponses(A, H) = (R = [Matrix(1.0I, size(A[1])...)]; for h in 1:H; push!(R, sum(A[i] * R[h+1-i] for i in 1:min(h, length(A)))); end; R)      # les matrices Psi du chapitre 1 ; R[1] est la date du choc
recursif(V, o) = (B = zeros(size(V)); B[o, o] = Matrix(cholesky(Symmetric(V[o, o])).L); B)                               # (3.5) : la première série de la liste agit sur toutes les autres à la même date
longterme(V, A) = (M = I - sum(A); C = inv(M); M * cholesky(Symmetric(C * V * C')).L)                                    # (3.9) : seul le premier choc agit pour toujours sur la première série
parts(T) = (S = sum(x .^ 2 for x in T); 100 * S ./ sum(S, dims = 2))                                                    # (3.7) : ligne = série, colonne = choc
effet(R, B, j) = cumsum(reduce(vcat, [(x * B[:, j])' for x in R]), dims = 1) / B[j, j]      # effet cumulé d'un choc qui déplace la série j de 1 ; la ligne 1 est la date du choc

const nom = ("petrole", "monnaie", "prix"); const A0 = [0.5 0.2; 0.1 0.4]; const W0 = [4.0 -2; 2 6]
function exemple()                                                   # à la main
    V = [25.0 15; 15 25]; R = reponses([A0], 1)
    for (a, o) in (("x_dabord", [1, 2]), ("z_dabord", [2, 1])); B = recursif(V, o); T = [x * B for x in R]; sortir("main_" * a, ["xx" => B[1, 1], "xz" => B[1, 2], "zx" => B[2, 1], "zz" => B[2, 2], "xx_1" => T[2][1, 1], "xz_1" => T[2][1, 2], "zx_1" => T[2][2, 1], "zz_1" => T[2][2, 2], "part_z_1" => parts(T[1:1])[2, 1], "part_z_2" => parts(T)[2, 1]]); end
    g = atan(4, 3); t = range(-g, 0, length = 1001); sortir("signes", ["demande_prix_min" => 5minimum(cos.(t)), "demande_prix_max" => 5maximum(cos.(t)), "offre_prix_min" => 5minimum(sin.(t)), "demande_quantite_min" => 5minimum(cos.(t .+ g)), "demande_quantite_max" => 5maximum(cos.(t .+ g)), "offre_quantite_max" => 5maximum(sin.(t .+ g))])      # (3.10) : tous les angles permis
    S = W0 * W0'; B = longterme(S, [A0]); sortir("long", ["s11" => S[1, 1], "s12" => S[1, 2], "s22" => S[2, 2], "b11" => B[1, 1], "b12" => B[1, 2], "b21" => B[2, 1], "b22" => B[2, 2], "recursif" => S[2, 1] / S[1, 1], "vrai" => W0[2, 1] / W0[1, 1]])
    for a in (0.0, 0.3, 0.6); sortir("courbe_$a", ["effet" => (0.6 - a) / (1 - 0.6a)]); end      # (3.12), corrélation 0,6
end
function donnees()
    M = readdlm("../donnees/algerie_petrole.csv", ',', header = true)[1]; q(j) = reshape(Float64.(M[:, j]), 3, :); Y = diff(100 * log.([vec(mean(q(3), dims = 1)) q(4)[3, :] vec(mean(q(5), dims = 1))]), dims = 1)
    Y, [ones(size(Y, 1)) [(t % 4 == j) - 0.25 for t in 1:size(Y, 1), j in 1:3]]
end
function resume(m)                                                   # les nombres du tableau : effets cumulés et parts à deux ans
    R = reponses(m.A, 8); B = recursif(m.V, 1:3); P = 10effet(R, B, 1); [P[[1, 2, 5, 9], 2]; P[[1, 2, 5, 9], 3]; effet(R, B, 2)[[1, 5, 9], 3]; vec(parts([x * B for x in R[1:8]])')]
end
function algerie(Y, D)
    n = size(Y, 1); m = var_(Y, D, 2); R = reponses(m.A, 8); B = recursif(m.V, 1:3); for i in 1:3; sortir("B_" * nom[i], [nom[j] => B[i, j] for j in 1:3]); end
    for o in ([1, 2, 3], [1, 3, 2], [2, 1, 3], [2, 3, 1], [3, 1, 2], [3, 2, 1]); C = recursif(m.V, o); P = 10effet(R, C, 1); M = effet(R, C, 2); sortir("ordre_" * join("pmx"[o]), ["petrole_monnaie_0" => P[1, 2], "petrole_monnaie_4" => P[5, 2], "petrole_monnaie_8" => P[9, 2], "petrole_prix_8" => P[9, 3], "monnaie_prix_0" => M[1, 3], "monnaie_prix_8" => M[9, 3]]); end      # les six ordres possibles
    P = 10effet(R, longterme(m.V, m.A), 1); sortir("long_algerie", ["monnaie_0" => P[1, 2], "monnaie_4" => P[5, 2], "monnaie_8" => P[9, 2]])
    for p in (1, 3, 4); k = var_(Y, D, p); P = 10effet(reponses(k.A, 8), recursif(k.V, 1:3), 1); sortir("retards_$p", ["monnaie_4" => P[5, 2], "monnaie_8" => P[9, 2]]); end
    Z = [D[3:n, :] Y[2:n-1, :] Y[1:n-2, :]]; b = Z[:, [1, 2, 3, 4, 5, 8]] \ Y[3:n, 1]; G = [Y[3:n, 1] Z] \ Y[3:n, 2:3]      # le pétrole n'écoute que lui-même
    L = [(M = zeros(3, 3); M[1, 1] = b[4+r]; M[2:3, :] = G[3r+3:3r+5, :]' + G[1, :] * M[1, :]'; M) for r in 1:2]
    E = Matrix(1.0I, 3, 3); E[2:3, 1] = G[1, :]; P = 10effet(reponses(L, 8), E, 1); sortir("exogene", ["monnaie_0" => P[1, 2], "monnaie_1" => P[2, 2], "monnaie_4" => P[5, 2], "monnaie_8" => P[9, 2], "prix_8" => P[9, 3]])
    r = resume(m); T = n - 2; cles = [["petrole_$(a)_$h" for a in ("monnaie", "prix") for h in (0, 1, 4, 8)]; ["monnaie_prix_$h" for h in (0, 4, 8)]; ["part_$(a)_$b" for a in nom for b in nom]]
    H = reduce(hcat, [(e = m.U[[1 + floor(Int, T * u01()) for _ in 1:T], :]; W = [Y[1:2, :]; zeros(T, 3)]; for s in 3:n; W[s, :] = vec([D[s, :]; W[s-1, :]; W[s-2, :]]' * m.B) + e[s-2, :]; end; resume(var_(W, D, 2))) for _ in 1:999])      # 999 histoires fabriquées avec les surprises observées
    H = sort(H, dims = 2); for j in eachindex(cles); sortir("effet_" * cles[j], ["estime" => r[j], "bas" => H[j, 25], "haut" => H[j, 975]]); end
    e = m.U * inv(B)'; R = [x * B for x in reponses(m.A, T)]; C = [sum(R[h+1][2, j] * e[t-h, j] for h in 0:t-1) for t in 1:T, j in 1:3]; base = Y[3:n, 2] - vec(sum(C, dims = 2))      # l'histoire de la monnaie, choc par choc (3.8) ; base : sans aucun choc
    for (a, i) in (("crise_2008", 25:29), ("chute_2014", 48:54), ("covid_2020", 70:73), ("hausse_2021", 74:81)); sortir("histoire_" * a, ["pire" => minimum(e[i, 1]), "brent" => sum(Y[i.+2, 1]), "monnaie" => sum(Y[i.+2, 2]), "base" => sum(base[i]), "choc_petrole" => sum(C[i, 1]), "choc_monnaie" => sum(C[i, 2]), "choc_prix" => sum(C[i, 3])]); end
end
function essai(n)                                                    # l'effet vrai du choc 1 sur la série 2 vaut 0,5 : qui le retrouve ?
    v = Matrix(reshape(normales(3 * (n + 50)), 3, :)'); u = v[:, 1:2] * W0'; X = zeros(n + 50, 2); for t in 2:n+50; X[t, :] = A0 * X[t-1, :] + u[t, :]; end
    k = var_(X[51:end, :], ones(n, 1), 1); s = (v[:, 1] + v[:, 3])[52:end]; L = longterme(k.V, k.A); a = k.U' * (s .- mean(s)); [k.V[2, 1] / k.V[1, 1], L[2, 1] / L[1, 1], a[2] / a[1]]      # (3.11) : s est l'instrument
end
exemple(); algerie(donnees()...)
for n in (91, 400); S = sort(reduce(hcat, [essai(n) for _ in 1:1000]), dims = 2); for (j, a) in enumerate(("recursif", "long", "instrument")); sortir("simulation_$(n)_$a", ["mediane" => (S[j, 500] + S[j, 501]) / 2, "bas" => S[j, 25], "haut" => S[j, 975]]); end; end
