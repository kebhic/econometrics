# Moindres carrés généralisés, équations (4.5) à (4.10), R de base
mcp <- function(X, y, v) {                                     # (4.5) : variances proportionnelles à v
  w <- 1 / v; A <- solve(crossprod(X * w, X)); b <- drop(A %*% crossprod(X * w, y))
  e <- drop(y - X %*% b); h <- w * rowSums((X %*% A) * X)
  z <- X * (w * e / (1 - h))
  list(b = b, e = e, et = sqrt(sum(w * e^2) / (length(y) - ncol(X)) * A[2, 2]),
       hc3 = sqrt((A %*% crossprod(z) %*% A)[2, 2]))           # (4.9)
}
# Ménages d'Engel : dispersion liée au revenu
d <- read.csv("../donnees/engel.csv"); x <- d$revenu; y <- d$alimentation
X <- cbind(1, x); un <- rep(1, length(y)); k <- x < max(x)     # k : sans le revenu le plus élevé
m0 <- mcp(X, y, un); m1 <- mcp(X, y, x^2)
g <- qr.coef(qr(cbind(1, log(x))), log(m0$e^2))                # (4.7)
m2 <- mcp(X, y, x^g[[2]])
haus <- (m0$b[[2]] - m1$b[[2]]) / sqrt(m0$hc3^2 - m1$hc3^2)    # (4.10)

# 48 wilayas : faut-il pondérer par la population ?
w <- read.csv("../donnees/wilayas_2008.csv"); U <- cbind(1, w$urbanisation)
w0 <- mcp(U, w$analphabetisme, rep(1, 48)); w1 <- mcp(U, w$analphabetisme, 1 / w$population)

# Algérie, prix et monnaie : erreur autorégressive
a <- read.csv("../donnees/algerie_mensuel.csv"); an <- function(v) 100 * diff(log(v), lag = 12)
p <- an(a$ipc); M <- cbind(1, an(a$m2)); n <- length(p); f <- 0
quasi <- function(z, f) c(sqrt(1 - f^2) * z[1], z[-1] - f * z[-n])     # (4.6)
for (i in 1:100) {
  s <- mcp(apply(M, 2, quasi, f), quasi(p, f), rep(1, n))
  u <- drop(p - M %*% s$b); f <- sum(u[-1] * u[-n]) / sum(u[-n]^2)     # (4.8)
}
res <- c(mco = m0$b[[2]], mco_hc3 = m0$hc3, mcp = m1$b[[2]], mcp_et = m1$et, mcp_hc3 = m1$hc3,
         puissance = g[[2]], mcgf = m2$b[[2]], mcgf_hc3 = m2$hc3, hausman = haus,
         mco_sans = mcp(X[k, ], y[k], un[k])$b[[2]], mcp_sans = mcp(X[k, ], y[k], x[k]^2)$b[[2]],
         wil_mco = w0$b[2], wil_mco_hc3 = w0$hc3, wil_mcp = w1$b[2], wil_mcp_hc3 = w1$hc3,
         phi = f, dz_pente = s$b[2], dz_et = s$et, dz_t = s$b[2] / s$et,
         rho_residus = sum(s$e[-1] * s$e[-n]) / sum(s$e^2))
cat(sprintf("%-16s %.10g\n", names(res), res), sep = "")
