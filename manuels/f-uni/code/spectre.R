# Analyse spectrale, équations (7.1) à (7.12) : cycles cachés, année solaire et année lunaire dans les prix à Alger, R de base
base1 <- function(P, n) { w <- 2 * pi * outer(0:(n - 1), 1 / P); list(C = cos(w), S = sin(w)) }      # cosinus et sinus de périodes P, dates 0 à n - 1 (7.1)
periodogramme <- function(y) { n <- length(y); B <- base1(n / 1:(n %/% 2), n); e <- y - mean(y); drop(crossprod(B$C, e)^2 + crossprod(B$S, e)^2) / n }                       # (7.2) et (7.3), aux fréquences j / n
fisher <- function(I, n) {                                           # (7.7) : la plus haute barre, et sa probabilité sous le bruit blanc
  m <- (n - 1) %/% 2; I <- I[1:m]; g <- max(I) / sum(I); k <- 0:(m - 1); k <- k[(k + 1) * g < 1]; c(g, sum((-1)^k * choose(m, k + 1) * (1 - (k + 1) * g)^(m - 1)))
}
h0 <- 20270103; u <- function() { h0 <<- (h0 * 1664525 + 1013904223) %% 4294967296; (h0 + 0.5) / 4294967296 }
normales <- function(n) { e <- numeric(n); for (i in 1:n) { a <- u(); e[i] <- sqrt(-2 * log(a)) * cos(2 * pi * u()) }; e }
R <- list(); y <- c(7, 2, 3, 4); I <- periodogramme(y); B <- base1(4, 4); R$main <- c(I1 = I[1], I2 = I[2], a = sum(B$C * y) / 2, b = sum(B$S * y) / 2)                       # calcul à la main
d <- read.csv("../donnees/algerie_mensuel.csv"); n <- 275; an <- 354.367 / (365.2425 / 12)
Z <- cbind(1, sapply(2:12, function(j) (d$mois[-1] == j) * 1)); hors <- function(X) X - Z %*% solve(crossprod(Z), crossprod(Z, X))                                          # retirer les mois du calendrier
harmoniques <- function(q, J) { B <- base1(q / J, n); cbind(B$C, B$S) }                              # cycles de l'année de q mois : périodes q / j (7.8)
test <- function(e, X) {                                             # F des colonnes X, une fois les mois du calendrier retirés (7.9)
  A <- hors(X); v <- crossprod(A, e); g <- sum(v * solve(crossprod(A), v)); k <- ncol(X); r <- sum(e^2) - g; c(g / k / (r / (n - 12 - k)), r)
}
Q <- c(seq(1060, 1180, 2), seq(1220, 1340, 2)) / 100; O <- do.call(rbind, lapply(Q, function(q) { A <- hors(harmoniques(q, 2:5)); solve(t(chol(crossprod(A))), t(A)) }))
balai <- function(e) { g <- colSums(matrix((O %*% e)^2, 8)); g / 8 / ((sum(e^2) - g) / (n - 20)) }   # le même F, pour 122 longueurs d'année
sup <- numeric(2000); for (i in 1:2000) sup[i] <- max(balai(hors(normales(n)))); q <- sort(sup); R$loi <- c(annee = an, s5 = q[1900], s1 = q[1980])
lune <- function(a, m) 1 + (59 * (m - 1) + 1) %/% 2 + 354 * (a - 1) + (3 + 11 * a) %/% 30 + 1948439  # calendrier musulman arithmétique (4.10)
debut <- as.numeric(as.Date(sprintf("%d-%02d-01", d$annee, d$mois))) + 2440588; fin <- c(debut[-1], as.numeric(as.Date("2025-01-01")) + 2440588)
ram <- numeric(276); for (a in 1420:1449) { i <- lune(a, 9); j <- lune(a, 10); ram <- ram + pmax(0, pmin(fin, j) - pmax(debut, i)) / (j - i) }
ram <- diff(ram); col <- c(prix = "ipc", monnaie = "m2")             # effet du Ramadan sur la hausse, comme au chapitre 4
for (nom in names(col)) {
  x <- 100 * diff(log(d[[col[nom]]])); I <- periodogramme(x); T <- sum((x - mean(x))^2); P <- n / 1:137; o <- order(-I)[1:3]; g <- fisher(I, n)
  r <- c(parseval = 2 * sum(I) / T, g = g[1], p = g[2], P1 = P[o[1]], P2 = P[o[2]], P3 = P[o[3]], part1 = 200 * I[o[1]] / T, long = 200 * sum(I[P > 18]) / T, annuel = 200 * sum(I[P <= 18 & P > 7]) / T, semestre = 200 * sum(I[P <= 7 & P > 5]) / T, court = 200 * sum(I[P <= 5]) / T)
  e <- drop(hors(x)); X <- harmoniques(an, 1:5); f <- test(e, X); A <- cbind(1, X); w <- x - A %*% solve(crossprod(A), crossprod(A, x))                                      # solaire, lunaire, les deux
  r <- c(r, F = f[1], R2_mois = 1 - sum(e^2) / T, R2_lune = 1 - sum(w^2) / T, R2_deux = 1 - f[2] / T, reste1 = sum(e[-1] * e[-n]) / sum(e^2), setNames(sapply(1:5, function(j) test(e, harmoniques(an, j))[1]), paste0("F", 1:5)))
  z <- drop(hors(ram)); b <- sum(z * e) / sum(z^2); h <- e - b * z; X1 <- hors(X); X1 <- X1 - outer(z, drop(crossprod(X1, z))) / sum(z^2); v <- crossprod(X1, h); g <- sum(v * solve(crossprod(X1), v))  # ce qui reste après le Ramadan
  B <- balai(e); R[[nom]] <- c(r, ramadan = b, R2_ram = 1 - sum(h^2) / T, F_apres = g / 10 / ((sum(h^2) - g) / (n - 23)), annee = Q[which.max(B)], Fmax = max(B), pmax = mean(sup >= max(B)))
}
for (m in c(101, 401, 1601)) {                                       # une barre ne devient jamais précise, une moyenne de barres si : AR(1), phi = 0,7 (7.4) à (7.6)
  K <- round(sqrt(m) / 2); J <- (m - 1) %/% 10 + (-K):K; B <- base1(m / J, m); f <- 1 / (1 + 0.49 - 1.4 * cos(2 * pi * J / m)); a <- matrix(0, 1000, 2)
  for (i in 1:1000) {
    e <- normales(m); y <- numeric(m); y[1] <- e[1] / sqrt(0.51); for (t in 2:m) y[t] <- 0.7 * y[t - 1] + e[t]
    I <- drop(crossprod(B$C, y)^2 + crossprod(B$S, y)^2) / m; a[i, ] <- c(I[K + 1], mean(I)) / f[K + 1]
  }
  R[[paste0("n", m)]] <- c(moyenne = mean(a[, 1]), sd = sd(a[, 1]), lisse = mean(a[, 2]), sd_lisse = sd(a[, 2]), barres = 2 * K + 1)
}
N <- 276; lam <- 129600; D <- diff(diag(N), differences = 2); H <- diag(N) - solve(diag(N) + lam * crossprod(D)); s <- (3 / (16 * lam))^0.25                              # filtre HP, données mensuelles (7.10) à (7.12)
l <- 100 * log(d$ipc); cp <- drop(H %*% l); I <- periodogramme(cp); P <- N / 1:138; M <- numeric(138); E <- 0; et <- sd(diff(l)); ec <- function(v) sqrt(mean((v - mean(v))^2))
for (i in 1:500) { w <- drop(H %*% cumsum(et * normales(N))); M <- M + periodogramme(w) / 500; E <- E + ec(w) / 500 }
R$hp <- c(theorie = pi / asin(s), trimestre = pi / asin((3 / (16 * 1600))^0.25), prix = P[which.max(I)], sd_prix = ec(cp), hasard = P[which.max(M)], sd_hasard = E, part_prix = sum(I[P >= 36]) / sum(I), part_hasard = sum(M[P >= 36]) / sum(M))
for (k in names(R)) cat(sprintf("%-20s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
