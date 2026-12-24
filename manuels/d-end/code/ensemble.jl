# Systèmes : SUR et triples moindres carrés, équations (7.4) à (7.12), bibliothèque standard
using LinearAlgebra, DelimitedFiles, Printf, Statistics

lire(f) = readdlm(f, ',', Float64, header = true)[1]
g, k = lire("../donnees/grunfeld.csv"), lire("../donnees/klein.csv")
centre(v...) = (A = hcat(v...); A .- mean(A, dims = 1))                                                                   # variables centrées : la constante disparaît
function systeme(y, X, Z = nothing; lie = false)                     # lie = false : une équation à la fois ; true : ensemble (7.4), (7.9)
    M, n = length(y), length(y[1]); H = Z === nothing ? Matrix(1.0I, n, n) : Z * ((Z'Z) \ Z')
    U = reduce(hcat, [y[i] - X[i] * ((X[i]' * H * X[i]) \ (X[i]' * H * y[i])) for i in 1:M]); S = U'U / n
    W = inv(lie ? S : Matrix(Diagonal(S)))
    V = inv(reduce(vcat, [reduce(hcat, [W[i, j] * X[i]' * H * X[j] for j in 1:M]) for i in 1:M]))
    b = V * reduce(vcat, [sum(W[i, j] * X[i]' * H * y[j] for j in 1:M) for i in 1:M]); (b, sqrt.(diag(V)), S, V, H)
end
function multiplicateurs(b, h = 20)                                  # effet sur la production d'une dépense publique plus élevée de 1, chaque année
    a, i, w = b[1:3], b[4:6], b[7:9]; P = Y = K = 0.0; r = Float64[]
    A = [1 0 -a[3] 0 -a[1]; 0 1 0 0 -i[1]; 0 0 1 -w[1] 0; -1 -1 0 1 0; 0 0 1 -1 1]                                          # C, I, Wp, Y, P
    for _ in 1:h
        s = A \ [a[2] * P, i[2] * P + i[3] * K, w[2] * Y, 1, 0]; Y, P, K = s[4], s[5], K + s[2]; push!(r, Y)
    end
    r
end
sortir(nom, noms, v) = for (c, val) in zip(noms, v); @printf("%-18s %.10g\n", nom * "_" * c, val); end
colonne(v) = reshape(Float64.(v), :, 1)
b = systeme([[3.0, 1, -3, -1], [5.0, -3, -3, 1]], [colonne([1, 1, -1, -1]), colonne([1, -1, 1, -1])], lie = true)[1]
sortir("main", ["b1", "b2"], b)                                      # calcul à la main
y = [centre(g[:, 2])[:, 1], centre(g[:, 5])[:, 1]]; X = [centre(g[:, 3:4]), centre(g[:, 6:7])]
m, sm, S, _, _ = systeme(y, X); b, s, _, V, _ = systeme(y, X, lie = true); rho = S[1, 2] / sqrt(S[1, 1] * S[2, 2])
for (j, nom) in enumerate(["ge_valeur", "ge_capital", "wh_valeur", "wh_capital"])
    sortir(nom, ["mco", "se", "sur", "se_sur"], [m[j], sm[j], b[j], s[j]])
end
d = b[1:2] - b[3:4]; Q = [1 0 -1 0; 0 1 0 -1]; sortir("lien", ["rho", "LM", "egalite"], [rho, 20 * rho^2, d' * ((Q * V * Q') \ d)])
t = k[:, 1]; P, Pa, Wp, K, Y, Ya, Wg = k[:, 3], k[:, 4], k[:, 5], k[:, 7], k[:, 8], k[:, 9], k[:, 10]
y = [centre(v)[:, 1] for v in (k[:, 2], k[:, 6], Wp)]; X = [centre(P, Pa, Wp + Wg), centre(P, Pa, K), centre(Y, Ya, t)]; Z = centre(k[:, 11:12], Wg, t, K, Pa, Ya)
b2, s2, S, _, H = systeme(y, X, Z); b3, s3, _, _, _ = systeme(y, X, Z, lie = true); D = sqrt.(diag(S)); C = S ./ (D * D')
for (q, nom) in enumerate(["C_P", "C_Pa", "C_W", "I_P", "I_Pa", "I_K", "W_Y", "W_Ya", "W_t"])
    sortir(nom, ["dmc", "se", "tmc", "se_tmc"], [b2[q], s2[q], b3[q], s3[q]])
end
e = reduce(vcat, [y[i] - X[i] * b3[3i-2:3i] for i in 1:3]); sortir("erreurs", ["CI", "CW", "IW", "J"], [C[1, 2], C[1, 3], C[2, 3], e' * kron(inv(S), H) * e])
for (nom, b) in (("mco", systeme(y, X)[1]), ("dmc", b2), ("tmc", b3))
    r = multiplicateurs(b); sortir("k_" * nom, ["an1", "max", "date"], [r[1], maximum(r), argmax(r)])
end
