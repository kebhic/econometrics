# Observations influentes et estimation robuste, équations (7.1) à (7.9), bibliothèque standard
using LinearAlgebra, Statistics, DelimitedFiles, Printf

function diagnostic(x, y)
    X = [ones(length(x)) x]; n, k = size(X); A = inv(X'X); b = A * X'y; e = y - X * b
    h = vec(sum((X * A) .* X, dims = 2)); s2 = e'e / (n - k)                               # (7.1)
    dep = (X * A)[:, 2] .* e ./ (1 .- h)                                                   # (7.2)
    si2 = (e'e .- e .^ 2 ./ (1 .- h)) / (n - k - 1)
    (b = b, et = sqrt(s2 * A[2, 2]), hc3 = norm(dep), h = h, sans = b[2] .- dep,
     t = e ./ sqrt.(si2 .* (1 .- h)), cook = e .^ 2 .* h ./ (k * s2 * (1 .- h) .^ 2))       # (7.3), (7.4)
end
echelle(e) = median(abs.(e .- median(e))) / 0.6744897501960817                             # (7.8)
function theil(x, y)                                                                       # (7.9)
    n = length(x); b = median([(y[j] - y[i]) / (x[j] - x[i]) for i in 1:n for j in i+1:n if x[i] != x[j]])
    [median(y - b * x), b]
end
function mestim(x, y, b, poids, s = nothing)                                               # (7.5), pondérations répétées
    X = [ones(length(x)) x]; w = ones(length(x))
    for _ in 1:2000
        e = y - X * b; w = poids.(e / (s === nothing ? echelle(e) : s))
        a = (X' * (w .* X)) \ (X' * (w .* y)); fini = maximum(abs.(a - b)) < 1e-13; b = a
        fini && break
    end
    b, w
end
huber(u) = min(1, 1.345 / max(abs(u), 1e-300))                                             # (7.6)
tukey(u) = abs(u) < 4.685 ? (1 - (u / 4.685)^2)^2 : 0.0                                    # (7.7)
function robustes(x, y)
    t0 = theil(x, y); s = echelle(y .- t0[1] - t0[2] * x); b, w = mestim(x, y, t0, tukey, s)
    (theil = t0[2], huber = mestim(x, y, diagnostic(x, y).b, huber)[1][2], tukey = b[2], w = w)
end
function lire(f)
    d, t = readdlm(f, ',', header = true); nom -> d[:, findfirst(==(nom), vec(t))]
end
d = lire("../donnees/pays_2019.csv"); x, y, iso = Float64.(d("pib_hab")), Float64.(d("conso_hab")), d("iso")
m, r = diagnostic(x, y), robustes(x, y); q, i = findfirst(==("QAT"), iso), findfirst(==("IRL"), iso)
reste = [!(c in ("QAT", "IRL", "MAC")) for c in iso]
l, rl = diagnostic(log.(x), log.(y)), robustes(log.(x), log.(y))
w = lire("../donnees/wilayas_2008.csv"); u, a = Float64.(w("urbanisation")), Float64.(w("analphabetisme"))
mw, rw = diagnostic(u, a), robustes(u, a)
res = ["pente" => m.b[2], "pente_et" => m.et, "pente_hc3" => m.hc3, "qatar_levier" => m.h[q], "qatar_t" => m.t[q],
       "qatar_cook" => m.cook[q], "sans_qatar" => m.sans[q], "irlande_cook" => m.cook[i], "sans_irlande" => m.sans[i],
       "sans_trois" => diagnostic(x[reste], y[reste]).b[2], "theil" => r.theil, "huber" => r.huber, "tukey" => r.tukey,
       "poids_faibles" => sum(r.w .< 0.05), "log_mco" => l.b[2], "log_sans_trois" => diagnostic(log.(x[reste]), log.(y[reste])).b[2],
       "log_tukey" => rl.tukey, "wil_mco" => mw.b[2], "wil_cook" => maximum(mw.cook), "wil_huber" => rw.huber, "wil_tukey" => rw.tukey]
for (nom, val) in res
    @printf("%-16s %.10g\n", nom, val)
end
