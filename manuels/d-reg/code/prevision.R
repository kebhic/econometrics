# Forme fonctionnelle et prévision, équations (8.3) à (8.10), R de base
p <- read.csv("../donnees/pays_2019.csv", na.strings = "")
x <- p$pib_hab; y <- p$conso_hab; n <- length(y)

mco <- function(X, y) {                           # décomposition QR
  q <- qr(X); Q <- qr.Q(q); b <- qr.coef(q, y); e <- drop(y - X %*% b)
  list(b = b, e = e, h = rowSums(Q^2), SCR = sum(e^2), A = chol2inv(qr.R(q)),
       nu = nrow(X) - ncol(X), a = y - e)
}
reset <- function(X, y) {                         # (8.4)
  m <- mco(X, y); a <- m$a / sd(m$a); g <- mco(cbind(X, a^2, a^3), y)
  ((m$SCR - g$SCR) / 2) / (g$SCR / g$nu)
}
bande <- function(m, x0) {                        # (8.6)
  sum(x0 * m$b) + c(-1, 1) * qt(0.975, m$nu) *
    sqrt(m$SCR / m$nu * (1 + drop(t(x0) %*% m$A %*% x0)))
}
Xl <- cbind(1, x); Xq <- cbind(1, x, x^2); Xg <- cbind(1, log(x))
lin <- mco(Xl, y); qua <- mco(Xq, y); lg <- mco(Xg, log(y))
r   <- x <= 60                                    # sans les 12 pays les plus riches

# Prévision de chaque pays par les 174 autres : (8.7) et (8.8)
P <- cbind(lin = y - lin$e / (1 - lin$h), qua = y - qua$e / (1 - qua$h),
           log = exp(log(y) - lg$e / (1 - lg$h)))
eqm <- sqrt(colMeans((y - P)^2))                  # en milliers de dollars
rel <- 100 * apply(abs(y - P) / y, 2, median)     # en % de la vraie valeur

dz <- x[p$iso == "DZA"]
res <- c(pente = lin$b[[2]], pente_163 = mco(Xl[r, ], y[r])$b[[2]],
         elasticite = lg$b[[2]], elasticite_163 = mco(Xg[r, ], log(y[r]))$b[[2]],
         sommet = -qua$b[[2]] / (2 * qua$b[[3]]), # (8.3)
         reset_lin = reset(Xl, y), reset_log = reset(Xg, log(y)),
         eqm_lin = eqm[[1]], eqm_qua = eqm[[2]], eqm_log = eqm[[3]],
         rel_lin = rel[[1]], rel_qua = rel[[2]], rel_log = rel[[3]],
         correction = mean(exp(lg$e)),            # (8.10)
         dz_lin = bande(lin, c(1, dz)), dz_log = exp(bande(lg, c(1, log(dz)))),
         pauvre_lin = bande(lin, c(1, 1)), pauvre_log = exp(bande(lg, c(1, 0))))
cat(sprintf("%-16s %.10g\n", names(res), res), sep = "")
