# Mémoire longue, équations (8.1) à (8.12) : débit du Nil, réservoir de Hurst, monnaie et prix à Alger, R de base
ec <- function(y) sqrt(mean((y - mean(y))^2))
etendue <- function(y) { s <- cumsum(y - mean(y)); r <- max(s, 0) - min(s, 0); c(r, r / ec(y)) }     # étendue des sommes cumulées (8.1), et la même en écarts-types (8.2)
autocov <- function(d, n) gamma(1 - 2 * d) / gamma(1 - d)^2 * cumprod(c(1, (1:(n - 1) - 1 + d) / (1:(n - 1) - d)))                                                         # autocovariances de (1 - L)^d y = e, variance de e égale à 1 (8.5)
ondes <- function(n, m) { w <- 2 * pi * (1:m) / n; A <- outer(w, 0:(n - 1)); list(l = log(w), C = cos(A), S = sin(A)) }                                                    # logarithme des m premières fréquences, cosinus et sinus
whittle <- function(y, O) {                                          # d de Whittle local (8.9) : zéro de la dérivée, par dichotomie
  e <- y - mean(y); I <- drop(O$C %*% e)^2 + drop(O$S %*% e)^2; a <- -0.499; b <- 1; q <- mean(O$l)
  for (i in 1:45) { c <- (a + b) / 2; w <- I * exp(2 * c * O$l); if (sum(w * O$l) / sum(w) < q) a <- c else b <- c }
  (a + b) / 2
}
gph <- function(y, O, n) { e <- y - mean(y); I <- (drop(O$C %*% e)^2 + drop(O$S %*% e)^2) / n; x <- -2 * log(2 * sin(exp(O$l) / 2)); x <- x - mean(x); sum(x * log(I)) / sum(x^2) }  # d de Geweke et Porter-Hudak (8.8) : une régression
vraisemblance <- function(y, d) {                                    # vraisemblance exacte de (8.3), récurrence de Durbin et Levinson, moyenne par moindres carrés généralisés
  n <- length(y); f <- numeric(0); v <- autocov(d, 2)[1]; e <- u <- s <- numeric(n); e[1] <- y[1]; u[1] <- 1; s[1] <- v
  for (t in 1:(n - 1)) { k <- d / (t - d); f <- c(f - k * rev(f), k); v <- v * (1 - k^2); e[t + 1] <- y[t + 1] - sum(f * y[t:1]); u[t + 1] <- 1 - sum(f); s[t + 1] <- v }
  mu <- sum(e * u / s) / sum(u^2 / s); r <- e - mu * u; s2 <- mean(r^2 / s); c(-n / 2 * (log(2 * pi * s2) + 1) - sum(log(s)) / 2, mu, s2)
}
balayage <- function(y, h) {                                         # plus grand F, chapitre 6
  n <- length(y); k <- h:(n - h); c <- cumsum(y); T <- c[n]; g <- k * (n - k) / n * (c[k] / k - (T - c[k]) / (n - k))^2; F <- g / ((sum(y^2) - T^2 / n - g) / (n - 2)); c(max(F), k[which.max(F)])
}
coupe <- function(y, k) c(y[1:k] - mean(y[1:k]), y[-(1:k)] - mean(y[-(1:k)]))
h0 <- 20270104; uni <- function() { h0 <<- (h0 * 1664525 + 1013904223) %% 4294967296; (h0 + 0.5) / 4294967296 }
normales <- function(n) { e <- numeric(n); for (i in 1:n) { a <- uni(); e[i] <- sqrt(-2 * log(a)) * cos(2 * pi * uni()) }; e }
R <- list(); r <- etendue(c(5, 7, 6, 2)); p <- cumprod((1:4 - 1 + 0.4) / 1:4)                        # calcul à la main : réservoir, puis poids de d = 0,4
R$main <- c(R = r[1], RS = r[2], psi1 = p[1], psi2 = p[2], psi3 = p[3], psi4 = p[4], rho1 = 0.4 / 0.6, rho2 = 0.4 / 0.6 * 1.4 / 1.6)
nil <- read.csv("../donnees/nil.csv")$debit; d <- read.csv("../donnees/algerie_mensuel.csv"); hors <- function(c) { x <- 100 * diff(log(d[[c]])); x - ave(x, d$mois[-1]) }
series <- list(nil = nil, monnaie = hors("m2"), prix = hors("ipc")); b <- balayage(nil, 15); k <- b[2]; r <- etendue(nil); rs <- numeric(5000); for (i in 1:5000) rs[i] <- etendue(normales(100))[2]
R$barrage <- c(moyenne = mean(nil), sd = ec(nil), R = r[1], RS = r[2], H = log(r[2]) / log(50), feller = sqrt(50 * pi), hasard = mean(rs), p = mean(rs >= r[2]), F = b[1], annee = 1871 + k, avant = mean(nil[1:k]), apres = mean(nil[-(1:k)]), R_avant = etendue(nil[1:k])[1], R_apres = etendue(nil[-(1:k)])[1], RS_apres = etendue(nil[-(1:k)])[2])
for (nom in names(series)) {                                         # d estimé, puis après une rupture ; deux nombres de fréquences
  x <- series[[nom]]; n <- length(x); z <- coupe(x, balayage(x, floor(0.15 * n))[2]); T <- c()
  for (c in c("a", "b")) { m <- floor(n^c(a = 0.6, b = 0.7)[[c]]); O <- ondes(n, m); T[paste0(c("m_", "d_", "se_", "gph_", "rupt_"), c)] <- c(m, whittle(x, O), 0.5 / sqrt(m), gph(x, O, n), whittle(z, O)) }
  G <- seq(-450, 495, 5) / 1000; L <- sapply(G, function(a) vraisemblance(x, a)); i <- which.max(L[1, ]); bic <- function(l, p) -2 * l + p * log(n); l <- function(v) -n / 2 * (log(2 * pi * v) + 1)
  R[[nom]] <- c(T, d_mv = G[i], mu = L[2, i], bic0 = bic(l(ec(x)^2), 2), bic_d = bic(L[1, i], 3), bic_r = bic(l(mean(z^2)), 4))                                            # bruit, mémoire longue, rupture (8.12)
}
n <- 100; g <- autocov(0.4, n); v <- (g[1] + 2 * sum((1 - 1:(n - 1) / n) * g[-1])) / n               # moyenne (8.7)
R$acf <- c(l1 = g[2] / g[1], l10 = g[11] / g[1], l50 = g[51] / g[1], l99 = g[100] / g[1], ar10 = (g[2] / g[1])^10, var = g[1], rapport = sqrt(v / (g[1] / n)), sd_iid = sqrt(g[1] / n), sd_long = sqrt(v))
C <- t(chol(toeplitz(g / g[1]))); O <- ondes(n, 15); saut <- 2 * (1:n <= 28)
for (nom in c("bruit", "longue", "rupture", "ar")) {                 # qui trompe qui ? 1 000 séries de 100 dates
  D <- f <- numeric(1000)
  for (i in 1:1000) {
    y <- normales(n); if (nom == "longue") y <- drop(C %*% y); if (nom == "rupture") y <- y + saut; if (nom == "ar") { y[1] <- y[1] / sqrt(0.75); for (t in 2:n) y[t] <- y[t] + 0.5 * y[t - 1] }
    D[i] <- whittle(y, O); f[i] <- balayage(y, 15)[1]
  }
  R[[paste0("sim_", nom)]] <- c(d = mean(D), sd = sd(D), rejet = mean(D / (0.5 / sqrt(15)) > 1.645), rupture = mean(f > 8.36))
}
for (k in names(R)) cat(sprintf("%-20s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
