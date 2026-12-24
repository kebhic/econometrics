# Tests d'exogénéité et de suridentification, équations (5.3) à (5.9), R de base
d <- read.csv("../donnees/etudes.csv"); m <- read.csv("../donnees/poisson.csv"); ex <- d$experience / 10
W <- cbind(ex, ex^2, d$noir, d$sud, d$ville, d$ville66, sapply(2:9, function(r) as.numeric(d$region66 == r)))
q <- log(m$quantite); p <- log(m$prix); J <- as.matrix(m[, c("lundi", "mardi", "mercredi", "jeudi")]); M <- as.matrix(m[, c("vagues", "vent", "vagues_avant", "vent_avant")])
reste <- function(v, W) { W <- cbind(rep(1, NROW(v)), W); v - W %*% solve(crossprod(W), crossprod(W, v)) }
tests <- function(y, x, Z, W = NULL) {
  Z <- as.matrix(Z); n <- length(y); k <- 2 + if (is.null(W)) 0 else ncol(W); y <- drop(reste(y, W)); x <- drop(reste(x, W)); Z <- reste(Z, W)
  xh <- drop(Z %*% solve(crossprod(Z), crossprod(Z, x))); v <- x - xh; b <- sum(xh * y) / sum(xh^2); a <- sum(x * y) / sum(x^2)
  s2 <- sum((y - a * x)^2) / (n - k); H <- (b - a)^2 / (s2 * (1 / sum(xh^2) - 1 / sum(x^2)))          # Hausman (5.4)
  X <- cbind(x, v); A <- solve(crossprod(X)); g <- A %*% crossprod(X, y); e <- drop(y - X %*% g)      # régression augmentée (5.5)
  t <- g[2] / sqrt((A %*% crossprod(X * e) %*% A)[2, 2] * n / (n - k - 1))
  s <- c(mco = a, iv = b, H = H, t = t, ecart = g[2] * sum(v^2) / sum(x^2), F = sum(xh^2) / ncol(Z) / (sum(v^2) / (n - k + 1 - ncol(Z))))                           # ecart = mco - iv (5.6)
  if (ncol(Z) > 1) {
    u <- y - b * x; S <- sum((Z %*% solve(crossprod(Z), crossprod(Z, u)))^2) / (sum(u^2) / n)         # Sargan (5.7)
    R <- Z[, -1, drop = FALSE]; R <- R - xh %*% crossprod(xh, R) / sum(xh^2); w <- crossprod(R, u)
    s <- c(s, S = S, SR = drop(crossprod(w, solve(crossprod(R * u), w))))                             # version robuste (5.9)
  }
  s
}
y <- log(d$salaire); x <- d$etudes
L <- list(etude1 = tests(y, x, d$universite, W), etude2 = tests(y, x, cbind(d$universite, d$cycle_court), W), vagues = tests(q, p, M[, 1]), mer4 = tests(q, p, M),
          mer4j = tests(q, p, M, J), mixte = tests(q, p, cbind(M[, 1], J)), jours = tests(q, p, J))
for (n in names(L)) cat(sprintf("%-13s %.10g\n", paste0(n, "_", names(L[[n]])), L[[n]]), sep = "")
