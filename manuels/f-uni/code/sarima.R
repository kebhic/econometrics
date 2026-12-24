# ARIMA et SARIMA, équations (4.1) à (4.12) : indice des prix à Alger, saison et mois de Ramadan, R de base
d <- read.csv("../donnees/algerie_mensuel.csv"); mois <- d$mois; y <- 100 * log(d$ipc); n <- length(y)
lune <- function(a, m) 1 + (59 * (m - 1) + 1) %/% 2 + 354 * (a - 1) + (3 + 11 * a) %/% 30 + 1948439   # jour julien du 1er du mois lunaire m, calendrier musulman arithmétique (4.10)
debut <- as.numeric(as.Date(sprintf("%d-%02d-01", d$annee, mois))) + 2440588; fin <- as.numeric(as.Date(sprintf("%d-%02d-01", d$annee + mois %/% 12, mois %% 12 + 1))) + 2440588
part <- function(m) {                                                # part du mois lunaire m tombée dans chaque mois civil
  r <- numeric(n)
  for (h in 1420:1449) { i <- lune(h, m); j <- lune(h + m %/% 12, m %% 12 + 1); r <- r + pmax(0, pmin(fin, j) - pmax(debut, i)) / (j - i) }
  r
}
poids <- function(b, forme) {                                        # poids des chocs (1 + theta L)(1 + Theta L^12), et leurs dérivées
  r <- grepl("r", forme); s <- grepl("s", forme); t <- if (r) b[1] else 0; T <- if (s) b[length(b)] else 0; v <- function(i, a) { g <- numeric(14); g[i] <- a; g }
  list(c = v(c(1, 2, 13, 14), c(1, t, T, t * T)), D = c(if (r) list(v(c(2, 14), c(1, T))), if (s) list(v(c(13, 14), c(1, t)))))
}
bande <- function(g, m) { k <- abs(outer(1:m, 1:m, "-")); G <- matrix(0, m, m); G[k < 14] <- g[k[k < 14] + 1]; G }                   # matrice des autocovariances d'un MA(13)
croise <- function(a, b) sapply(0:13, function(k) sum(a[1:(14 - k)] * b[(k + 1):14]))
diff2 <- function(v) diff(diff(v), lag = 12)                         # différence simple et saisonnière (4.4)
niveau <- function(b, forme, w, X) {                                 # vraisemblance exacte (4.8), avec coefficient des régresseurs concentré
  m <- length(w); p <- poids(b, forme); C <- chol(bande(croise(p$c, p$c), m)); I <- chol2inv(C); q <- sq <- numeric(0); e <- w
  if (ncol(X) > 0) { A <- crossprod(X, I %*% X); q <- drop(solve(A, crossprod(X, I %*% w))); e <- w - drop(X %*% q) }
  u <- drop(I %*% e); s2 <- sum(e * u) / m; if (ncol(X) > 0) sq <- sqrt(s2 * diag(solve(A)))
  list(l = -m / 2 * (log(2 * pi * s2) + 1) - sum(log(diag(C))), s2 = s2, u = u, I = I, C = C, e = e, q = q, sq = sq, c = p$c, D = p$D)
}
sarima <- function(w, forme, X = matrix(0, length(w), 0)) {          # score de Fisher (4.9)
  m <- length(w); p <- nchar(forme); b <- rep(-0.3, p); f <- niveau(b, forme, w, X); H <- matrix(0, p, p)
  if (p > 0) for (tour in 1:200) {
    M <- lapply(f$D, function(g) f$I %*% bande(croise(g, f$c) + croise(f$c, g), m)); tr <- sapply(M, function(a) sum(diag(a)))
    g <- sapply(M, function(a) sum(f$e * (a %*% f$u)) / (2 * f$s2)) - tr / 2
    H <- matrix(sapply(M, function(c) sapply(M, function(a) sum(a * t(c)) / 2)), p, p) - outer(tr, tr) / (2 * m); s <- solve(H, g); pas <- 1
    while (max(abs(b + pas * s)) >= 1 || (v <- niveau(b + pas * s, forme, w, X))$l < f$l - 1e-10) pas <- pas / 2
    b <- b + pas * s; f <- v; if (max(abs(s)) < 1e-12) break
  }
  k <- 1 + p + ncol(X); c(f, list(b = b, se = if (p > 0) sqrt(diag(solve(H))) else numeric(0), aic = -2 * f$l + 2 * k, bic = -2 * f$l + k * log(m)))
}
prevoir <- function(f, z, H, xf = NULL) {                            # prévision de y à 1, ..., H mois (4.5)
  m <- length(f$u); g <- croise(f$c, f$c)
  for (h in 1:H) { i <- (m + h - 13):m; N <- length(z); z <- c(z, z[N] + z[N - 11] - z[N - 12] + sum(g[m + h - i + 1] * f$u[i]) + if (is.null(xf)) 0 else xf[h] * f$q) }
  tail(z, H)
}
acf1 <- function(v, m) { y <- v - mean(v); n <- length(v); sapply(1:m, function(l) sum(y[(l + 1):n] * y[1:(n - l)])) / sum(y^2) }
ljung <- function(e, m, k) { n <- length(e); q <- n * (n + 2) * sum(acf1(e, m)^2 / (n - 1:m)); i <- 0:((m - k) / 2 - 1); c(q, exp(-q / 2) * sum((q / 2)^i / factorial(i))) }     # test global des résidus, m - k degrés
R <- list(); x <- diff(y); w <- diff2(y); r <- acf1(w, 13); X <- cbind(diff2(part(9)))
R$main <- c(copie = 1.6, moyenne = (1.6 + 1.0 + 0.4) / 3, lisse = 0.4 * 1.6 + 0.6 * (0.4 * 1.0 + 0.6 * 0.4), psi12 = 1.4, var12 = 12, var13 = 12 + 1.4^2)                      # calcul à la main
R$differences <- c(sd_y = sd(y), sd_x = sd(x), sd_w = sd(w), n = length(w), r1 = r[1], r12 = r[12], r13 = r[13], x12 = acf1(x, 13)[12])
M <- list(aucun = sarima(w, ""), regulier = sarima(w, "r"), saison = sarima(w, "s"), deux = sarima(w, "rs"), ramadan = sarima(w, "s", X))
for (nom in names(M)) {
  f <- M[[nom]]; e <- backsolve(f$C, f$e, transpose = TRUE); u <- ljung(e, 13, 1); v <- ljung(e, 25, 1); k <- seq_along(f$b)
  R[[nom]] <- c(aic = f$aic, bic = f$bic, sigma = sqrt(f$s2), q13 = u[1], p13 = u[2], q25 = v[1], p25 = v[2], r13 = acf1(e, 13)[13], setNames(f$b, sprintf("b%d", k)), setNames(f$se, sprintf("se%d", k)))
}
R$ramadan <- c(R$ramadan, effet = M$ramadan$q, se_effet = M$ramadan$sq)
R$placebo <- sapply(1:12, function(k) { f <- sarima(w, "s", cbind(diff2(part(k)))); f$q / f$sq }); names(R$placebo) <- paste0("t", 1:12)                                        # placebo : les douze mois lunaires
f <- sarima(w[1:251], "s", X[1:251, , drop = FALSE]); g <- prevoir(f, y[1:264], 12, X[252:263]); s <- sqrt(f$s2 * 1:12)                                                          # 2024 prévue fin 2023
R$an2024 <- c(prevu = exp(g[12] / 100), vrai = d$ipc[276], bas = exp((g[12] - 1.96 * s[12]) / 100), haut = exp((g[12] + 1.96 * s[12]) / 100), infl_prevue = 100 * (exp((g[12] - y[264]) / 100) - 1), infl_vraie = 100 * (d$ipc[276] / d$ipc[264] - 1), dedans = sum(abs(y[265:276] - g) < 1.96 * s))
E <- list(NULL, NULL, NULL); horizons <- c(1, 3, 12); A <- c(0, 0, 0)     # hors échantillon : 2019 à 2024, coefficients réestimés chaque année
for (t in 204:(n - 1)) {
  j <- 1:(t - 13); if ((t - 204) %% 12 == 0) { fs <- sarima(w[j], "s")$b; fr <- sarima(w[j], "s", X[j, , drop = FALSE])$b }
  H <- min(12, n - t); a <- niveau(fs, "s", w[j], matrix(0, t - 13, 0)); b <- niveau(fr, "s", w[j], X[j, , drop = FALSE]); m <- sapply(1:12, function(k) mean(x[1:(t - 1)][mois[2:t] == k]))
  P <- cbind(prevoir(a, y[1:t], H), prevoir(b, y[1:t], H, X[t - 13 + 1:H]), y[t] + cumsum(m[(mois[t] + 1:H - 1) %% 12 + 1]), y[t] + mean(x[1:(t - 1)]) * 1:H, y[t - 12 + 1:H] + y[t] - y[t - 12])
  for (i in 1:3) { h <- horizons[i]; if (h <= H) { E[[i]] <- rbind(E[[i]], y[t + h] - P[h, ]); A[i] <- A[i] + (abs(y[t + h] - P[h, 2]) < 1.96 * sqrt(b$s2 * h)) } }
}
for (i in 1:3) R[[paste0("dehors", horizons[i])]] <- c(setNames(sqrt(colMeans(E[[i]]^2)), c("sarima", "ramadan", "mois", "derive", "copie")), n = nrow(E[[i]]), if (i != 2) c(dedans = A[i] / nrow(E[[i]])))
for (k in names(R)) cat(sprintf("%-20s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
