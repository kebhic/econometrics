# Hétéroscédasticité, équations (2.4) à (2.8), bibliothèque standard
using LinearAlgebra, Statistics, DelimitedFiles, Printf

d, _ = readdlm("../donnees/engel.csv", ',', Float64, header = true)
rev, ali = d[:, 1], d[:, 2]

function analyse(x, y)
    n, k = length(y), 2
    X = [ones(n) x]; A = inv(X'X); b = A * X'y
    e = y - X * b; h = vec(sum((X * A) .* X, dims = 2))
    sandwich(w) = A * (X' * (w .* X)) * A                      # (2.4)
    V = [e'e / (n - k) * A, sandwich(e.^2), n / (n - k) * sandwich(e.^2),
         sandwich(e.^2 ./ (1 .- h)), sandwich(e.^2 ./ (1 .- h).^2)]   # (2.6)
    function r2(Z)                                             # R2 de e^2 sur Z
        v = e.^2 .- mean(e.^2)
        Q = Matrix(qr([ones(n) (Z .- mean(Z, dims = 1)) ./ std(Z, dims = 1)]).Q)
        1 - sum(abs2, v - Q * (Q'v)) / sum(abs2, v)
    end
    (b = b[2], et = [sqrt(v[2, 2]) for v in V],
     bp = n * r2(reshape(x, :, 1)), blanc = n * r2([x x.^2]), e = e)   # (2.7) et (2.8)
end
m, g = analyse(rev, ali), analyse(log.(rev), log.(ali))

i = sortperm(rev); q = length(i) ÷ 4                           # quart pauvre, quart riche
res = ["pente" => m.b, "et_cl" => m.et[1], "et_hc0" => m.et[2], "et_hc1" => m.et[3],
       "et_hc2" => m.et[4], "et_hc3" => m.et[5],
       "breusch_pagan" => m.bp, "white" => m.blanc, "p_white" => exp(-m.blanc / 2),
       "disp_pauvres" => std(m.e[i[1:q]]), "disp_riches" => std(m.e[i[end-q+1:end]]),
       "elasticite" => g.b, "log_cl" => g.et[1], "log_hc3" => g.et[5],
       "log_bp" => g.bp, "log_white" => g.blanc,
       "log_pauvres" => std(g.e[i[1:q]]), "log_riches" => std(g.e[i[end-q+1:end]])]
for (nom, val) in res
    @printf("%-16s %.10g\n", nom, val)
end
