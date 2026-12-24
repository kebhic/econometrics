# Autocorrélations, équations (2.1) à (2.10) : hausse mensuelle des prix à Alger et bruits blancs simulés, R de base
d <- read.csv("../donnees/algerie_mensuel.csv"); p <- log(d$ipc); x <- 100 * diff(p); mois <- d$mois[-1]
acf1 <- function(v, m) { y <- v - mean(v); n <- length(v); sapply(1:m, function(l) sum(y[(l + 1):n] * y[1:(n - l)])) / sum(y^2) }        # autocorrélations estimées (2.1)
pacf1 <- function(r) {                                               # récurrence de Durbin et Levinson (2.6)
  f <- a <- r[1]
  for (k in seq_along(r)[-1]) { w <- r[1:(k - 1)]; b <- (r[k] - sum(f * rev(w))) / (1 - sum(f * w)); f <- c(f - b * rev(f), b); a[k] <- b }
  a
}
portemanteau <- function(r, n) c(n * sum(r^2), n * (n + 2) * sum(r^2 / (n - seq_along(r))))           # Box-Pierce et Ljung-Box (2.10)
queue <- function(q, m) exp(-q / 2) * sum((q / 2)^(0:(m / 2 - 1)) / factorial(0:(m / 2 - 1)))         # P(khi-deux à m degrés > q), m pair
sans_saison <- function(v, mois) v - sapply(1:12, function(k) mean(v[mois == k]))[mois]               # écart à la moyenne de chaque mois
R <- list(); r <- acf1(c(3, 6, 4, 7, 5, 5), 3); q <- portemanteau(r[1:2], 6)                          # calcul à la main
R$main <- c(r1 = r[1], r2 = r[2], r3 = r[3], phi22 = pacf1(r)[2], bp = q[1], lb = q[2], p = queue(q[2], 2))
s <- sans_saison(x, mois); n <- length(x); R$saison <- c(part = 1 - sum(s^2) / sum((x - mean(x))^2), bande = 1.96 / sqrt(n))
S <- list(brute = x, corrigee = s, annuelle = 100 * diff(p, lag = 12))
for (nom in names(S)) {
  v <- S[[nom]]; r <- acf1(v, 24); a <- pacf1(r); i <- c(1, 2, 6, 11, 12, 13); j <- c(1, 2, 12, 13)
  t <- c(setNames(r[i], paste0("r", i)), setNames(a[j], paste0("phi", j)), hors = sum(abs(r) > 1.96 / sqrt(length(v))), prevu12 = 1 - prod(1 - a[1:12]^2))                    # part prévisible (2.7)
  for (m in c(6, 12, 24)) { q <- portemanteau(r[1:m], length(v))[2]; t[paste0("lb", m)] <- q; if (nom != "annuelle") t[paste0("p", m)] <- queue(q, m) }
  R[[nom]] <- t
}
h <- 20261227; u <- function() { h <<- (h * 1664525 + 1013904223) %% 4294967296; (h + 0.5) / 4294967296 }
z <- function(n) { e <- numeric(n); for (i in 1:n) { a <- u(); e[i] <- sqrt(-2 * log(a)) * cos(2 * pi * u()) }; e }
une <- hors <- l24 <- sais <- bp <- lb <- 0                          # 2 000 bruits blancs : 275 dates, puis 50 dates
for (i in 1:2000) {
  e <- z(n); r <- acf1(e, 24); k <- sum(abs(r) > 1.96 / sqrt(n)); une <- une + (k > 0); hors <- hors + k
  l24 <- l24 + (queue(portemanteau(r, n)[2], 24) < 0.05); sais <- sais + (portemanteau(acf1(sans_saison(e, mois), 12), n)[2] > R$corrigee[["lb12"]])
  q <- portemanteau(acf1(z(50), 12), 50); bp <- bp + (queue(q[1], 12) < 0.05); lb <- lb + (queue(q[2], 12) < 0.05)
}
R$hasard <- c(une_barre = une, nombre = hors, rejet24 = l24, p_saison = sais, bp50 = bp, lb50 = lb) / 2000
for (k in names(R)) cat(sprintf("%-20s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
