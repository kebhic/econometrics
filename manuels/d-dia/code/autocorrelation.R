# Autocorrélation, équations (3.4) à (3.8), R de base
d <- read.csv("../donnees/algerie_mensuel.csv")
annuel <- function(v) 100 * diff(log(v), lag = 12)             # variation sur douze mois, en %
infl <- annuel(d$ipc); monnaie <- annuel(d$m2); n <- length(infl)

hac <- function(X, e, L) {                                     # (3.6), Newey et West
  A <- chol2inv(qr.R(qr(X))); z <- X * e; S <- crossprod(z)
  for (l in seq_len(L)) {
    G <- crossprod(z[-seq_len(l), , drop = FALSE], z[seq_len(n - l), , drop = FALSE])
    S <- S + (1 - l / (L + 1)) * (G + t(G))
  }
  A %*% S %*% A
}
retard <- function(e, l) c(rep(0, l), e[seq_len(n - l)])

X <- cbind(1, monnaie)
b <- qr.coef(qr(X), infl); e <- drop(infl - X %*% b); SCR <- sum(e^2)
et_cl <- sqrt(SCR / (n - 2) * chol2inv(qr.R(qr(X)))[2, 2])
et <- sapply(c(0, 4, 12, 24), function(L) sqrt(hac(X, e, L)[2, 2]))
rho <- sapply(c(1, 6, 12), function(l) sum(e * retard(e, l)) / SCR)   # (3.7)
r2 <- 1 - sum(qr.resid(qr(cbind(X, retard(e, 1), retard(e, 2))), e)^2) / SCR

un <- matrix(1, n, 1); m <- mean(infl)                         # inflation moyenne
res <- c(obs = n, pente = b[[2]], et_classique = et_cl, et_hc0 = et[1], et_nw4 = et[2],
         et_nw12 = et[3], et_nw24 = et[4], t_classique = b[[2]] / et_cl, t_nw12 = b[[2]] / et[3],
         rho1 = rho[1], rho6 = rho[2], rho12 = rho[3],
         durbin_watson = sum(diff(e)^2) / SCR, breusch_godfrey = n * r2,   # (3.8)
         moyenne = m, et_moy_cl = sd(infl) / sqrt(n), et_moy_nw12 = sqrt(hac(un, infl - m, 12)[1, 1]))
cat(sprintf("%-16s %.10g\n", names(res), res), sep = "")
