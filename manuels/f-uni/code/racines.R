# Racines unitaires, équations (5.1) à (5.12) : tests ADF, PP et KPSS, lois simulées, R de base
base1 <- function(n, k) { t <- 0:(n - 1) - (n - 1) / 2; cbind(rep(1 / sqrt(n), n), t / sqrt(sum(t^2)))[, seq_len(k), drop = FALSE] }                                         # termes déterministes orthonormés : rien, constante, constante et tendance
df1 <- function(y, k, X = matrix(0, length(y) - 1, 0)) {             # régression de la variation sur le niveau passé (5.2), (5.5)
  n <- nrow(X); d <- tail(diff(y), n); A <- cbind(y[(length(y) - n):(length(y) - 1)], base1(n, k), X)
  V <- solve(crossprod(A)); b <- drop(V %*% crossprod(A, d)); e <- d - drop(A %*% b); m <- ncol(A); s2 <- sum(e^2) / (n - m); se <- sqrt(s2 * V[1, 1])
  list(rho = b[1], se = se, t = b[1] / se, e = e, s2 = s2, bic = n * log(sum(e^2) / n) + m * log(n))
}
adf <- function(y, k, p, m, S = NULL) {                              # p variations passées, à partir de la date m, saisons S éventuelles
  d <- diff(y); i <- (m + 1):length(d); X <- matrix(0, length(i), 0); for (j in seq_len(p)) X <- cbind(X, d[i - j]); if (!is.null(S)) X <- cbind(X, S[i + 1, ]); df1(y, k, X)
}
longue <- function(e, L) { n <- length(e); s <- sum(e^2); for (l in seq_len(L)) s <- s + 2 * (1 - l / (L + 1)) * sum(e[(l + 1):n] * e[1:(n - l)]); s / n }                    # variance de long terme, poids de Bartlett (5.7)
pp <- function(y, k, L) { r <- df1(y, k); n <- length(r$e); g <- sum(r$e^2) / n; l <- longue(r$e, L); sqrt(g / l) * r$t - (l - g) * n * r$se / (2 * sqrt(l * r$s2)) }        # Phillips et Perron (5.8)
kpss <- function(y, k, L) { Q <- base1(length(y), k); e <- y - drop(Q %*% crossprod(Q, y)); sum(cumsum(e)^2) / length(y)^2 / longue(e, L) }                                   # KPSS (5.10)
dfvite <- function(y, Q) {                                           # même t que df1, par projection, pour les simulations
  n <- length(y) - 1; a <- y[-(n + 1)]; d <- diff(y); if (ncol(Q) > 0) { a <- a - drop(Q %*% crossprod(Q, a)); d <- d - drop(Q %*% crossprod(Q, d)) }
  r <- sum(a * d) / sum(a^2); r / sqrt((sum(d^2) - r * sum(a * d)) / (n - 1 - ncol(Q)) / sum(a^2))
}
h <- 20261231; u <- function() { h <<- (h * 1664525 + 1013904223) %% 4294967296; (h + 0.5) / 4294967296 }
normales <- function(n) { e <- numeric(n); for (i in 1:n) { a <- u(); e[i] <- sqrt(-2 * log(a)) * cos(2 * pi * u()) }; e }
R <- list(); y <- c(4, 2, 2, 0); r <- df1(y, 0); R$main <- c(rho = r$rho, se = r$se, t = r$t, kpss = kpss(y, 1, 0))                                                            # calcul à la main
d <- read.csv("../donnees/algerie_mensuel.csv"); S <- sapply(2:12, function(j) (d$mois == j) - 1 / 12); p <- 100 * log(d$ipc); m2 <- 100 * log(d$m2); f <- log(read.csv("../donnees/poisson.csv")$prix)
loi <- list()                                                        # lois sous l'hypothèse nulle : 5 000 séries de 276 et de 97 dates
for (n in c(276, 97)) {
  L <- floor(4 * (n / 100)^0.25); Q <- lapply(0:2, function(k) base1(n - 1, k)); T <- matrix(0, 5000, 5)
  for (i in 1:5000) { e <- normales(n); w <- cumsum(e); T[i, ] <- c(dfvite(w, Q[[1]]), dfvite(w, Q[[2]]), dfvite(w, Q[[3]]), kpss(e, 1, L), kpss(e, 2, L)) }
  loi[[as.character(n)]] <- T; q <- c(); for (k in 0:2) for (a in c(1, 5, 10)) q[sprintf("df%d_%d", k, a)] <- sort(T[, k + 1])[50 * a]
  for (k in 1:2) for (a in c(10, 5, 1)) q[sprintf("kpss%d_%d", k, a)] <- sort(T[, k + 3])[5000 - 50 * a]
  R[[paste0("loi", n)]] <- q
}
R$loi276["student5"] <- mean(loi[["276"]][, 2] < -1.645)
sans <- function(y, S) { A <- cbind(S, base1(length(y), 2)); y - drop(S %*% solve(crossprod(A), crossprod(A, y))[1:11]) }                                                    # série sans ses saisons, tendance conservée
series <- list(prix = list(p, 2, S, 12), hausse = list(diff(p), 1, S[-1, ], 12), monnaie = list(m2, 2, S, 12), croissance = list(diff(m2), 1, S[-1, ], 12), poisson = list(f, 1, NULL, 5))
for (nom in names(series)) {
  y <- series[[nom]][[1]]; k <- series[[nom]][[2]]; s <- series[[nom]][[3]]; m <- series[[nom]][[4]]; C <- lapply(0:m, function(j) adf(y, k, j, m, s)); j <- which.min(sapply(C, `[[`, "bic")) - 1; a <- adf(y, k, j, j, s)
  z <- if (is.null(s)) y else sans(y, s); n <- if (nom == "poisson") 97 else 276; L <- floor(4 * (n / 100)^0.25); T <- loi[[as.character(n)]]; v <- pp(z, k, L); w <- kpss(z, k, L)
  R[[nom]] <- c(retards = j, rho = a$rho, adf = a$t, p_adf = mean(T[, k + 1] <= a$t), adfmax = C[[m + 1]]$t, pp = v, p_pp = mean(T[, k + 1] <= v), kpss = w, p_kpss = mean(T[, k + 3] >= w), kpss12 = kpss(z, k, 12))
}
Q <- base1(96, 1); seuil <- R$loi97[["df1_5"]]; P <- c()             # puissance et faux rejets : 2 000 séries de 97 dates
for (c1 in c(1, 0.95, 0.9, 0.8, 0.6)) {
  r <- 0
  for (i in 1:2000) { e <- normales(97); w <- if (c1 < 1) e[1] / sqrt(1 - c1^2) else e[1]; for (t in 2:97) w[t] <- c1 * w[t - 1] + e[t]; r <- r + (dfvite(w, Q) < seuil) }
  P[sprintf("phi%d", round(100 * c1))] <- r / 2000
}
h0 <- h6 <- 0; for (i in 1:2000) { e <- normales(98); w <- cumsum(e[-1] - 0.8 * e[-98]); h0 <- h0 + (dfvite(w, Q) < seuil); h6 <- h6 + (adf(w, 1, 6, 6)$t < seuil) }
R$puissance <- c(P, ma0 = h0 / 2000, ma6 = h6 / 2000)
for (n in c(50, 200, 800)) {                                         # régression fallacieuse (5.12) : 1 000 paires de marches sans lien
  T <- numeric(1000)
  for (i in 1:1000) { x <- cumsum(normales(n)); y <- cumsum(normales(n)); x <- x - mean(x); y <- y - mean(y); b <- sum(x * y) / sum(x^2); T[i] <- abs(b) / sqrt((sum(y^2) - b * sum(x * y)) / (n - 2) / sum(x^2)) }
  R[[paste0("fallacieuse", n)]] <- c(rejet = mean(T > 1.96), t_moyen = mean(T))
}
for (k in names(R)) cat(sprintf("%-20s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
