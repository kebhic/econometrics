# Projections locales, équations (4.1) à (4.10) : une série à la main, puis pétrole, monnaie et prix en Algérie, et deux simulations, R de base

g0 <- 20270504; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }
normales <- function(n) { v <- matrix(replicate(2 * ceiling(n / 2), u01()), 2); a <- sqrt(-2 * log(v[1, ])); c(a * cos(2 * pi * v[2, ]), a * sin(2 * pi * v[2, ]))[1:n] }
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))
var_ <- function(Y, D, p) {                                          # le VAR du chapitre 1
  n <- nrow(Y); k <- ncol(Y); d <- ncol(D); Z <- D[(p + 1):n, , drop = FALSE]; for (i in 1:p) Z <- cbind(Z, Y[(p + 1 - i):(n - i), ]); Z <- unname(Z); y <- unname(Y[(p + 1):n, ])
  B <- solve(crossprod(Z), crossprod(Z, y)); U <- y - Z %*% B; list(B = B, U = U, V = crossprod(U) / (nrow(y) - ncol(Z)), A = lapply(1:p, function(i) t(B[d + k * (i - 1) + 1:k, ])))
}
effet_var <- function(m, H, cumul = TRUE) {                          # le VAR structurel du chapitre 3 : une hausse de 1 de la série 1, qui passe d'abord ; la ligne 1 est la date du choc
  A <- m$A; b <- m$V[, 1] / m$V[1, 1]; R <- list(diag(length(b))); for (h in 1:H) { M <- 0 * R[[1]]; for (i in 1:min(h, length(A))) M <- M + A[[i]] %*% R[[h + 1 - i]]; R[[h + 1]] <- M }
  T <- t(sapply(R, function(M) M %*% b)); if (cumul) apply(T, 2, cumsum) else T
}
locale <- function(Y, D, i, h, p, cumul = TRUE, garde = TRUE, signe = FALSE) {      # (4.2) : la série i, h dates plus tard, sur la série 1 d'aujourd'hui et p retards de toutes les séries
  n <- nrow(Y); t <- (p + 1):(n - h); t <- t[rep_len(garde, n)[t]]; C <- c(0, cumsum(Y[, i])); y <- if (cumul) C[t + h + 1] - C[t] else unname(Y[t + h, i])      # (4.4)
  X <- cbind(Y[t, 1], if (signe) pmin(Y[t, 1], 0), D[t, , drop = FALSE]); for (r in 1:p) X <- cbind(X, Y[t - r, ]); X <- unname(X); I <- solve(crossprod(X)); b <- drop(I %*% crossprod(X, y)); u <- y - drop(X %*% b); N <- nrow(X); m <- ncol(X)
  w <- X %*% I[, 1:2] * u; r <- w / (1 - rowSums(X %*% I * X)); s <- w[, 1]; L <- h + 1; nw <- sum(s^2) + 2 * sum(sapply(1:L, function(q) (1 - q / (L + 1)) * sum(s[(q + 1):N] * s[1:(N - q)])))      # (4.7), (4.8)
  c(b = b[1], ecart = sqrt(sum(r[, 1]^2)), simple = sqrt(sum(u^2) / (N - m) * I[1, 1]), nw = sqrt(nw * N / (N - m)), n = N, d = b[2], ecart_d = sqrt(sum(r[, 2]^2)))
}

x <- c(1, -1, 1, 1, 1, -1, -1, -1); y <- c(2, -1, 1, 3, 3, 0, -3, -3, -2, -1)      # à la main : huit chocs, puis dix dates
for (h in 0:2) { z <- y[h + 1:8]; sortir(paste0("main_", h), c(somme = sum(x * z), effet = sum(x * (z - mean(z))) / sum(x^2))) }
for (h in c(1, 4, 8)) { a <- h * 0.5^(h - 1) * sqrt(0.75); b <- sqrt((1 - 0.25^h) / 0.75); sortir(paste0("prudence_", h), c(var = a, locale = b, rapport = b / a)) }      # (4.9)

d <- read.csv("../donnees/algerie_petrole.csv"); q3 <- function(v) matrix(v, 3); Y <- diff(100 * log(cbind(colMeans(q3(d$brent)), q3(d$m2)[3, ], colMeans(q3(d$ipc))))); n <- nrow(Y)
saisons <- function(n) cbind(1, t(sapply(1:n, function(t) (t %% 4 == 1:3) - 0.25)))
D <- saisons(n); m <- var_(Y, D, 2); V <- 10 * effet_var(m, 8)       # un choc de 10 % sur le pétrole
for (i in 2:3) for (h in 0:8) { r <- 10 * locale(Y, D, i, h, 2); sortir(paste0(c("", "monnaie", "prix")[i], "_", h), c(var = V[h + 1, i], locale = r[["b"]], ecart = r[["ecart"]], bas = r[["b"]] - 1.96 * r[["ecart"]], haut = r[["b"]] + 1.96 * r[["ecart"]], dates = r[["n"]] / 10)) }
for (h in c(1, 4, 8)) { r <- 10 * locale(Y, D, 2, h, 2); sortir(paste0("trois_ecarts_", h), c(simple = r[["simple"]], robuste = r[["ecart"]], newey_west = r[["nw"]])) }
for (p in 1:4) { v <- 10 * effet_var(var_(Y, D, p), 8); for (h in c(4, 8)) sortir(paste0("retards_", p), setNames(c(v[h + 1, 2], 10 * locale(Y, D, 2, h, p)[["b"]]), paste0(c("var_", "locale_"), h))) }
t <- 1:n; garde <- list(sans_crise = t < 27 | t > 30, avant_2014 = t < 50, depuis_2014 = t >= 50)
for (a in names(garde)) for (h in c(1, 4)) { r <- locale(Y, D, 2, h, 2, garde = garde[[a]]); sortir(paste("periode", a, h, sep = "_"), c(effet = 10 * r[["b"]], ecart = 10 * r[["ecart"]], dates = r[["n"]])) }
signe <- function(nom, r) { r <- 10 * r; sortir(paste0("signe_", nom), c(hausse = r[["b"]], baisse = r[["b"]] + r[["d"]], difference = r[["d"]], ecart = r[["ecart_d"]], z = r[["d"]] / r[["ecart_d"]])) }      # (4.10)
for (i in 2:3) for (h in c(1, 4, 8)) signe(paste0(c("", "monnaie_", "prix_")[i], h), locale(Y, D, i, h, 2, signe = TRUE))
for (a in names(garde)) signe(paste0("prix_4_", a), locale(Y, D, 3, 4, 2, garde = garde[[a]], signe = TRUE))
for (p in c(1, 3, 4)) signe(paste0("prix_4_retards_", p), locale(Y, D, 3, 4, p, signe = TRUE))

resume <- function(S, v, noms) for (j in seq_along(noms)) {          # moyenne, dispersion, erreur typique et couverture, à partir de 1 000 histoires
  for (k in 1:2) { e <- S[3 * (j - 1) + k, ]; sortir(paste0(noms[j], c("_var", "_locale")[k]), c(moyenne = mean(e), dispersion = sqrt(mean((e - mean(e))^2)), erreur = sqrt(mean((e - v[j])^2)))) }
  sortir(noms[j], c(vrai = v[j], couverture = 100 * mean(abs(S[3 * j - 1, ] - v[j]) < 1.96 * S[3 * j, ])))
}
L <- t(chol(m$V)); X <- saisons(141)                                 # premier monde : le VAR(2) estimé est vrai
S <- replicate(1000, {
  e <- matrix(normales(3 * 141), ncol = 3, byrow = TRUE) %*% t(L); W <- matrix(0, 141, 3); for (s in 3:141) W[s, ] <- drop(c(X[s, ], W[s - 1, ], W[s - 2, ]) %*% m$B) + e[s, ]
  W <- W[51:141, ]; E <- X[51:141, ]; v <- effet_var(var_(W, E, 2), 8); 10 * unlist(lapply(c(1, 4, 8), function(h) c(v[h + 1, 2], locale(W, E, 2, h, 2)[1:2])))
}); resume(S, V[c(2, 5, 9), 2], paste0("juste_", c(1, 4, 8)))
h <- 0:8; vrai <- 0.2 * 0.5^(h - 1) * (h > 0) + 0.4 * 0.5^(h - 4) * (h > 3)      # second monde : un effet arrive quatre dates plus tard, et le VAR n'a que deux retards
for (n_ in c(91, 400)) { S <- replicate(1000, {
  v <- matrix(normales(2 * (n_ + 50)), ncol = 2, byrow = TRUE); W <- v; for (s in 5:(n_ + 50)) W[s, 2] <- 0.5 * W[s - 1, 2] + 0.2 * v[s - 1, 1] + 0.4 * v[s - 4, 1] + v[s, 2]
  W <- W[-(1:50), ]; E <- matrix(1, n_, 1); v <- effet_var(var_(W, E, 2), 8, FALSE); unlist(lapply(c(1, 4), function(h) c(v[h + 1, 2], locale(W, E, 2, h, 2, FALSE)[1:2])))
}); resume(S, vrai[c(2, 5)], paste("oubli", n_, c(1, 4), sep = "_")) }
