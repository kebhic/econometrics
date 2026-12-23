# Sélection de modèles et inférence après sélection, équations (8.1) à (8.9), bibliothèque standard
using LinearAlgebra, Statistics, DelimitedFiles, Printf

d = readdlm("../donnees/croissance.csv", ',', Float64, header = true)[1]
y, x, W = d[:, 1], d[:, 2], d[:, 3:end]; n, p = size(W)
function pval(t, nu)                                           # p-valeur de Student : aire, méthode de Simpson
    w = [1; repeat([4, 2], 199); 4; 1]; aire(a, b) = sum(w .* cos.(a .+ (b - a) .* (0:400) ./ 400) .^ (nu - 1)) * (b - a) / 1200
    aire(atan(abs(t) / sqrt(nu)), pi / 2) / aire(0, pi / 2)
end
function mco(y, X)                                             # variables centrées et réduites ; rend les pentes seulement
    X = reshape(X, length(y), :); s = vec(std(X, dims = 1)); X = [ones(length(y)) (X .- mean(X, dims = 1)) ./ s']
    A = inv(X'X); b = A * X'y; e = y - X * b; h = vec(sum((X * A) .* X, dims = 2)); nu = length(y) - size(X, 2)
    hc3 = sqrt.(vec(sum(((X * A) .* (e ./ (1 .- h))) .^ 2, dims = 1)))
    (b = b[2:end] ./ s, e = e, et = sqrt.(e'e / nu * diag(A))[2:end] ./ s, hc3 = hc3[2:end] ./ s, nu = nu)
end
function pas(y, W, garde = nothing)                            # sélection pas à pas par le BIC (8.1)
    n = length(y); r = y .- mean(y); Q = W .- mean(W, dims = 1); q0 = vec(sum(Q .^ 2, dims = 1)); S = Int[]
    if garde !== nothing
        g = normalize(garde .- mean(garde)); r = r - g * (g'r); Q = Q - g * (g'Q)
    end
    while true
        q = vec(sum(Q .^ 2, dims = 1)); gain = [q[j] > 1e-8 * q0[j] ? (Q[:, j]'r)^2 / q[j] : 0.0 for j in eachindex(q)]; gain[S] .= 0; j = argmax(gain)
        n * log((r'r - gain[j]) / r'r) + log(n) >= 0 && return S
        push!(S, j); g = Q[:, j] / sqrt(q[j]); r = r - g * (g'r); Q = Q - g * (g'Q)
    end
end
function lasso(v, lam)                                         # (8.6), une variable à la fois
    Z = W .- mean(W, dims = 1); Z = Z ./ sqrt.(mean(Z .^ 2, dims = 1)); r = v .- mean(v); b = zeros(p)
    while true
        m = 0.0
        for j in 1:p
            a = b[j] + Z[:, j]'r / n; s = sign(a) * max(abs(a) - lam, 0); r = r - Z[:, j] * (s - b[j])
            m = max(m, abs(s - b[j])); b[j] = s
        end
        m < 1e-13 * std(v) && return findall(!=(0), b)
    end
end
function choisir(v)                                            # pénalité (8.8), quantile normal d'ordre 1 - 0,1 / (2 p ln n)
    s = std(v); S = Int[]
    for _ in 1:15
        S = lasso(v, 1.1 * s * 3.5603321257028259 / sqrt(n)); e = isempty(S) ? v .- mean(v) : mco(v, W[:, S]).e
        s1 = sqrt(e'e / (n - length(S) - 1)); abs(s1 - s) < 1e-12 && break; s = s1
    end
    S
end
effet(S) = (m = mco(y, [x W[:, S]]); (m.b[1], m.hc3[1]))
Sy, Sx, B = choisir(y), choisir(x), pas(y, W, x); D = union(Sy, Sx)
court, double, bic, tout = effet(Int[]), effet(D), effet(B), mco(y, [x W])
P = sort([(m = mco(y, [x W[:, j]]); pval(m.b[2] / m.et[2], m.nu)) for j in 1:p])
holm = findfirst([[P[i] > 0.05 / (p - i + 1) for i in 1:p]; true]) - 1; bh = maximum([0; [i for i in 1:p if P[i] <= 0.05 * i / p]])

# Du bruit pur à la place de la croissance : 500 pays imaginaires sans aucun lien avec les 60 variables
etat = Ref(20261223); u() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
sig(e, z) = (r = cor(e, z); pval(r * sqrt((length(e) - 2) / (1 - r^2)), length(e) - 2) < 0.05)
function bruit()
    A, C = 1:2:n, 2:2:n; f = zeros(4)
    for _ in 1:500
        e = [(a = u(); sqrt(-2 * log(a)) * cos(2 * pi * u())) for _ in 1:n]
        j = argmax(abs.(vec(cor(e, W)))); S = pas(e, W); j2 = argmax([(c = cor(e[A], W[A, k]); isnan(c) ? 0.0 : abs(c)) for k in 1:p])
        s2 = !isempty(S) && (m = mco(e, W[:, S]); any(pval.(m.b ./ m.et, m.nu) .< 0.05))
        f += [sig(e, W[:, j]), s2, length(S), sig(e[C], W[C, j2])]
    end
    f / 500
end
f = bruit()
res = ["court" => court[1], "court_hc3" => court[2], "tout" => tout.b[1], "tout_et" => tout.et[1], "lasso_y" => length(Sy), "lasso_x" => length(Sx),
       "double" => double[1], "double_hc3" => double[2], "double_t" => double[1] / double[2], "bic_taille" => length(B), "bic" => bic[1], "bic_hc3" => bic[2],
       "p_min" => P[1], "p_brut" => sum(P .< 0.05), "bonferroni" => sum(P .<= 0.05 / p), "holm" => holm, "bh" => bh,
       "bruit_meilleure" => f[1], "bruit_bic" => f[2], "bruit_taille" => f[3], "bruit_moitie" => f[4]]
for (nom, val) in res
    @printf("%-16s %.10g\n", nom, val)
end
