# Ruptures, équations (6.1) à (6.12) : dater un changement, puis refaire les tests ; M2 et prix à Alger, R de base
base1 <- function(n, k) { t <- 0:(n - 1) - (n - 1) / 2; cbind(rep(1 / sqrt(n), n), t / sqrt(sum(t^2)))[, seq_len(k), drop = FALSE] }                                         # termes déterministes orthonormés : constante, tendance
balayage <- function(y, h) {                                         # F de Chow à chaque date possible (6.2) à (6.4), h observations au moins de chaque côté
  n <- length(y); k <- h:(n - h); c <- cumsum(y); T <- c[n]; g <- k * (n - k) / n * (c[k] / k - (T - c[k]) / (n - k))^2; list(k = k, F = g / ((sum(y^2) - T^2 / n - g) / (n - 2)))
}
longue <- function(e, L) { n <- length(e); s <- sum(e^2); for (l in 1:L) s <- s + 2 * (1 - l / (L + 1)) * sum(e[(l + 1):n] * e[1:(n - l)]); s / n }                          # variance de long terme, poids de Bartlett
kpss <- function(e, L) sum(cumsum(e)^2) / length(e)^2 / longue(e, L) # e : résidus, moyenne ou deux moyennes retirées (6.11)
coupe <- function(y, k) c(y[1:k] - mean(y[1:k]), y[-(1:k)] - mean(y[-(1:k)]))                        # écarts aux deux moyennes
preparer <- function(n, h) {                                         # saut et changement de pente à chaque date, orthogonalisés
  Q <- base1(n, 2); K <- h:(n - h - 1); U <- V <- matrix(0, length(K), n); t <- 0:(n - 1)
  for (i in seq_along(K)) {
    k <- K[i]; a <- (t >= k) * 1; a <- a - drop(Q %*% crossprod(Q, a)); a <- a / sqrt(sum(a^2)); b <- pmax(0, t - k + 1); b <- b - drop(Q %*% crossprod(Q, b)); b <- b - a * sum(a * b); U[i, ] <- a; V[i, ] <- b / sqrt(sum(b^2))
  }
  list(Q = Q, K = K, U = U, V = V)
}
zivot <- function(y, P) {                                            # plus petit t de Dickey et Fuller parmi toutes les dates (6.9), (6.10)
  a <- y[-length(y)]; a <- a - drop(P$Q %*% crossprod(P$Q, a)); b <- diff(y); b <- b - drop(P$Q %*% crossprod(P$Q, b)); u <- drop(P$U %*% a); v <- drop(P$V %*% a); p <- drop(P$U %*% b); q <- drop(P$V %*% b)
  aa <- sum(a^2) - u^2 - v^2; ab <- sum(a * b) - u * p - v * q; bb <- sum(b^2) - p^2 - q^2; r <- ab / aa; t <- r / sqrt((bb - r * ab) / (length(b) - 5) / aa); i <- which.min(t); c(t[i], P$K[i])
}
h0 <- 20270102; u <- function() { h0 <<- (h0 * 1664525 + 1013904223) %% 4294967296; (h0 + 0.5) / 4294967296 }
normales <- function(n) { e <- numeric(n); for (i in 1:n) { a <- u(); e[i] <- sqrt(-2 * log(a)) * cos(2 * pi * u()) }; e }
R <- list(); z <- balayage(c(1, 3, 2, 6, 8, 7), 1); R$main <- setNames(z$F, paste0("F", z$k))        # calcul à la main
d <- read.csv("../donnees/algerie_mensuel.csv"); S <- sapply(2:12, function(j) (d$mois == j) - 1 / 12)
sans <- function(y, S) { A <- cbind(S, base1(length(y), 2)); y - drop(S %*% solve(crossprod(A), crossprod(A, y))[1:11]) }                                                    # série sans ses saisons, tendance conservée
date <- function(i) 100 * d$annee[i + 1] + d$mois[i + 1]             # 201204 : avril 2012
n <- 275; h <- 41; sup <- numeric(5000); for (i in 1:5000) sup[i] <- max(balayage(normales(n), h)$F)  # loi du plus grand F sous l'hypothèse nulle (6.5)
q <- sort(sup); R$loi <- c(s10 = q[4500], s5 = q[4750], s1 = q[4950], naif = mean(sup > 3.84)); col <- c(monnaie = "m2", prix = "ipc")
for (nom in names(col)) {
  x <- sans(100 * diff(log(d[[col[nom]]])), S[-1, ]); z <- balayage(x, h); k <- z$k; i <- which.max(z$F); m <- k[i]; a <- x[1:m]; b <- x[-(1:m)]; s1 <- sd(a); s2 <- sd(b)
  W <- sapply(k, function(j) (mean(x[-(1:j)]) - mean(x[1:j]))^2 / (var(x[1:j]) / j + var(x[-(1:j)]) / (n - j))); D <- numeric(2000)                                          # version robuste (6.7)
  for (r in 1:2000) { e <- normales(n); D[r] <- k[which.max(balayage(c(mean(a) + s1 * e[1:m], mean(b) + s2 * e[-(1:m)]), h)$F)] }                                             # précision de la date (6.6)
  D <- sort(D)
  R[[nom]] <- c(F = z$F[i], p = mean(sup >= z$F[i]), date = date(m + 1), avant = mean(a), apres = mean(b), sd1 = s1, sd2 = s2, W = max(W), dateW = date(k[which.max(W)] + 1), bas = date(D[100] + 1), haut = date(D[1900] + 1), kpss0 = kpss(x - mean(x), 5), kpss1 = kpss(coupe(x, m), 5))
  if (nom == "monnaie") { M <- x; kM <- m }
}
v <- numeric(2000); for (i in 1:2000) v[i] <- kpss(coupe(normales(n), kM), 5); R$monnaie <- c(R$monnaie, seuil_kpss = sort(v)[1900], p_kpss = mean(v >= R$monnaie[["kpss1"]]))
c1 <- c(0, cumsum(M)); c2 <- sum(M^2); best <- c(Inf, 0, 0)          # deux ruptures, toutes les paires de dates (6.12)
for (a in h:(n - 2 * h)) { b <- (a + h):(n - h); s <- c2 - c1[a + 1]^2 / a - (c1[b + 1] - c1[a + 1])^2 / (b - a) - (c1[n + 1] - c1[b + 1])^2 / (n - b); j <- which.min(s); if (s[j] < best[1]) best <- c(s[j], a, b[j]) }
s0 <- c2 - c1[n + 1]^2 / n; s1 <- sum(coupe(M, kM)^2); s2 <- best[1]; a <- best[2]; b <- best[3]; bic <- function(s, m) n * log(s / n) + (1 + 2 * m) * log(n)
R$deux <- c(date1 = date(a + 1), date2 = date(b + 1), m1 = mean(M[1:a]), m2 = mean(M[(a + 1):b]), m3 = mean(M[-(1:b)]), F = (s1 - s2) / (s2 / (n - 3)), bic0 = bic(s0, 0), bic1 = bic(s1, 1), bic2 = bic(s2, 2))
P <- preparer(275, h); Z <- numeric(2000); for (i in 1:2000) Z[i] <- zivot(cumsum(normales(276)), P)[1]                                                                      # Zivot et Andrews : niveau, tendance, saut et pente
q <- sort(Z); R$zivot <- c(s1 = q[20], s5 = q[100], s10 = q[200])
for (nom in names(col)) { t <- zivot(sans(100 * log(d[[col[nom]]]), S), P); R$zivot[paste0(c("t_", "date_", "p_"), nom)] <- c(t[1], date(t[2] + 1), mean(Z <= t[1])) }
Q <- base1(199, 1); f <- 0.5; X <- c()                               # un saut trompe le test de Dickey et Fuller (6.8) : phi = 0,5, 200 dates
for (s in c(0, 3, 5, 6, 8)) {
  r <- acc <- 0
  for (i in 1:1000) {
    e <- normales(200); w <- e[1] / sqrt(1 - f^2); for (t in 2:200) w[t] <- f * w[t - 1] + e[t]
    w <- w + s * (1:200 > 100); c <- w - mean(w); acc <- acc + sum(c[-1] * c[-200]) / sum(c^2); a <- w[-200] - drop(Q %*% crossprod(Q, w[-200])); b <- diff(w); b <- b - drop(Q %*% crossprod(Q, b)); p <- sum(a * b) / sum(a^2)
    r <- r + (p / sqrt((sum(b^2) - p * sum(a * b)) / 197 / sum(a^2)) < -2.88)
  }
  g <- 1 / (1 - f^2); X[paste0(c("adf", "rho", "theorie"), s)] <- c(r / 1000, acc / 1000, (f * g + s^2 / 4) / (g + s^2 / 4))
}
R$saut <- X
for (k in names(R)) cat(sprintf("%-20s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
