# Modèles ARMA, équations (3.1) à (3.12) : prix du poisson à Fulton et hausse des prix à Alger, R de base
residus <- function(y, b, p, q, m) {                                 # chocs reconstruits date par date, nuls avant m
  e <- numeric(length(y))
  for (t in (m + 1):length(y)) e[t] <- y[t] - b[1] - sum(b[1 + seq_len(p)] * y[t - seq_len(p)]) - sum(b[1 + p + seq_len(q)] * e[t - seq_len(q)])
  e
}
arma <- function(y, p, q, m) {                                       # moindres carrés conditionnels par Gauss-Newton (3.9), (3.10)
  n <- length(y); i <- (m + 1):n; X <- cbind(1, sapply(seq_len(p), function(j) y[i - j])); if (p == 0) X <- matrix(1, n - m, 1)
  b <- c(solve(crossprod(X), crossprod(X, y[i])), numeric(q)); e <- residus(y, b, p, q, m)
  for (tour in 1:500) {
    Z <- matrix(0, n, 1 + p + q)                                     # dérivées des résidus, filtrées par la partie MA
    for (t in i) { Z[t, ] <- c(1, y[t - seq_len(p)], e[t - seq_len(q)]); for (j in seq_len(q)) Z[t, ] <- Z[t, ] - b[1 + p + j] * Z[t - j, ] }
    s <- drop(solve(crossprod(Z), crossprod(Z, e))); pas <- 1; f <- residus(y, b + s, p, q, m)
    while (sum(f^2) > sum(e^2) * (1 + 1e-12) && pas > 1e-6) { pas <- pas / 2; f <- residus(y, b + pas * s, p, q, m) }
    b <- b + pas * s; e <- f; if (max(abs(s)) < 1e-12) break
  }
  N <- n - m; k <- 1 + p + q; ssr <- sum(e^2)
  list(b = b, e = e[i], s2 = ssr / (N - k), se = sqrt(ssr / (N - k) * diag(solve(crossprod(Z)))), aic = N * log(ssr / N) + 2 * k, bic = N * log(ssr / N) + log(N) * k)
}
psi <- function(ar, ma, h) {                                         # poids des chocs passés (3.5)
  w <- 1; ma <- c(ma, numeric(h))
  for (j in 1:(h - 1)) { i <- seq_len(min(j, length(ar))); w[j + 1] <- ma[j] + sum(ar[i] * w[j + 1 - i]) }
  w
}
acf1 <- function(v, m) { y <- v - mean(v); n <- length(v); sapply(1:m, function(l) sum(y[(l + 1):n] * y[1:(n - l)])) / sum(y^2) }
R <- list(); x <- c(4, 2, 2, 0); f <- sum(x[1:3] * x[2:4]) / sum(x[1:3]^2); w <- psi(0.5, 0.4, 4)     # calcul à la main
R$main <- c(phi = f, s2 = sum((x[2:4] - f * x[1:3])^2) / 2, var3 = 1 + 0.5^2 + 0.5^4, limite = 1 / (1 - 0.5^2), psi1 = w[2], psi2 = w[3], psi3 = w[4])
y <- log(read.csv("../donnees/poisson.csv")$prix); d <- read.csv("../donnees/algerie_mensuel.csv"); mois <- d$mois[-1]; a <- 100 * diff(log(d$ipc))
a <- a - sapply(1:12, function(k) mean(a[mois == k]))[mois]          # sans la moyenne de chaque mois
for (nom in c("poisson", "alger")) {
  t <- c()
  for (o in list(c(0, 0), c(1, 0), c(2, 0), c(0, 1), c(0, 2), c(1, 1))) { g <- arma(if (nom == "alger") a else y, o[1], o[2], 2); t[paste0("aic", o[1], o[2])] <- g$aic; t[paste0("bic", o[1], o[2])] <- g$bic }
  R[[nom]] <- t
}
prevoir <- function(b, p, z, h) { for (i in 1:h) z <- c(z, b[1] + sum(b[1 + (1:p)] * z[length(z) + 1 - (1:p)])); tail(z, h) }          # prévision d'un AR(p) à 1, ..., h dates (3.7)
ljung <- function(e, m, k) { n <- length(e); q <- n * (n + 2) * sum(acf1(e, m)^2 / (n - 1:m)); i <- 0:((m - k) / 2 - 1); c(q, exp(-q / 2) * sum((q / 2)^i / factorial(i))) }     # test global des résidus, m - k degrés
M <- list(ar1 = arma(y, 1, 0, 2), ar2 = arma(y, 2, 0, 2), mixte = arma(y, 1, 1, 2))
for (nom in names(M)) {
  g <- M[[nom]]; q <- ljung(g$e, 10, 2); R[[nom]] <- c(b1 = g$b[2], se1 = g$se[2], sigma = sqrt(g$s2), r1 = acf1(g$e, 2)[1])
  if (nom != "ar1") R[[nom]] <- c(R[[nom]], b2 = g$b[3], se2 = g$se[3], q10 = q[1], p10 = q[2])
}
b <- M$ar2$b; mu <- b[1] / (1 - b[2] - b[3]); w <- psi(b[2:3], numeric(0), 10); s <- sqrt(M$ar2$s2 * cumsum(w^2)); g <- prevoir(b, 2, c(mu, log(1.5)), 10)
R$prevision <- c(habituel = exp(mu), psi1 = w[2], psi2 = w[3], psi5 = w[6], limite = s[10])
for (k in c(1, 2, 5, 10)) R$prevision[paste0(c("prix", "bas", "haut"), k)] <- exp(g[k] + c(0, -1.96, 1.96) * s[k])
E1 <- E5 <- NULL                                                     # hors échantillon : on réestime chaque jour, à partir du 61e
for (t in 60:(length(y) - 1)) {
  z <- y[1:t]; P <- cbind(prevoir(arma(z, 1, 0, 2)$b, 1, z, 5), prevoir(arma(z, 2, 0, 2)$b, 2, z, 5), z[t], mean(z)); E1 <- rbind(E1, y[t + 1] - P[1, ])
  if (t + 5 <= length(y)) E5 <- rbind(E5, y[t + 5] - P[5, ])
}
for (k in c(1, 5)) { E <- if (k == 1) E1 else E5; R[[paste0("dehors", k)]] <- c(setNames(sqrt(colMeans(E^2)), c("ar1", "ar2", "hier", "moyenne")), n = nrow(E)) }
h <- 20261230; u <- function() { h <<- (h * 1664525 + 1013904223) %% 4294967296; (h + 0.5) / 4294967296 }; normale <- function() { a <- u(); sqrt(-2 * log(a)) * cos(2 * pi * u()) }
for (f in c(0, 0.7)) {                                               # 2 000 séries de 97 dates : quel ordre p de 0 à 4 choisit-on ?
  A <- B <- numeric(5)
  for (tour in 1:2000) {
    v <- normale() / sqrt(1 - f^2); for (t in 2:97) v[t] <- f * v[t - 1] + normale()
    r <- acf1(v, 4); b <- c1 <- r[1]; s2 <- c(1, 1 - b^2)
    for (k in 2:4) { b <- (r[k] - sum(c1 * r[(k - 1):1])) / (1 - sum(c1 * r[1:(k - 1)])); c1 <- c(c1 - b * rev(c1), b); s2[k + 1] <- s2[k] * (1 - b^2) }
    L <- 97 * log(s2); i <- which.min(L + 2 * 0:4); j <- which.min(L + log(97) * 0:4); A[i] <- A[i] + 1; B[j] <- B[j] + 1
  }
  o <- if (f == 0) 1 else 2; R[[if (f == 0) "simbruit" else "simar1"]] <- c(aic_juste = A[o], bic_juste = B[o], aic_trop = sum(A[-(1:o)]), bic_trop = sum(B[-(1:o)])) / 2000
}
for (k in names(R)) cat(sprintf("%-20s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
