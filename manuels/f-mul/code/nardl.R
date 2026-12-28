# Modèles NARDL, équations (8.1) à (8.10) : six dates à la main, chômage et production aux États-Unis, prix, monnaie et pétrole en Algérie, puis des mondes où l'on connaît la vérité, R de base

g0 <- 20270508; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }
normales <- function(n) { v <- matrix(vapply(seq_len(2 * ceiling(n / 2)), function(i) u01(), 0), 2); a <- sqrt(-2 * log(v[1, ])); c(a * cos(2 * pi * v[2, ]), a * sin(2 * pi * v[2, ]))[1:n] }
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))
couper <- function(x) { d <- diff(x); cbind(c(0, cumsum(pmax(d, 0))), c(0, cumsum(pmin(d, 0)))) }      # (8.1) : hausses cumulées, baisses cumulées
serie <- function(y, x) unname(cbind(y, couper(x)))
recul <- function(p, q) max(p - 1, q - 1, 0)                         # nombre de dates perdues au début
colonnes <- function(Y, p, q, s, m, temps = 0) {                     # (8.3) : niveaux d'hier, variations passées de y, variations de chaque x, constante, saison, temps
  d <- diff(Y); t <- (m + 1):nrow(d); n <- length(t); X <- Y[t, ]; for (i in seq_len(p - 1)) X <- cbind(X, d[t - i, 1]); for (j in seq_along(q)) for (i in seq_len(q[j])) X <- cbind(X, d[t - i + 1, j + 1])
  X <- cbind(X, 1); for (j in seq_len(s - 1)) X <- cbind(X, ((1:n - 1) %% s == j - 1) - 1 / s); if (temps) X <- cbind(X, (1:n - 1 - n / 2) / 10); list(X = unname(X), y = unname(d[t, 1]))
}
carres <- function(X, y) { I <- solve(crossprod(X)); b <- drop(I %*% crossprod(X, y)); list(b = b, e = drop(y - X %*% b), I = I) }
estimer <- function(Y, p, q, s, temps = 0) {                         # (8.4) à (8.7) : F, t, effets de long terme, et les deux tests d'égalité
  x <- colonnes(Y, p, q, s, recul(p, q), temps); r <- carres(x$X, x$y); b <- r$b; K <- length(b); V <- r$I * sum(r$e^2) / (nrow(x$X) - K); h <- ncol(Y); i <- 1:h; o <- c(T = nrow(x$X), F = sum(b[i] * solve(V[i, i], b[i])) / h, t = b[1] / sqrt(V[1, 1]), rho = b[1])
  rapport <- function(w) { g <- -sum(w * b) / b[1]; w[1] <- w[1] + g; c(g, sqrt(sum(w * (V %*% w))) / abs(b[1])) }      # un rapport et son écart-type, méthode delta
  un <- diag(K); for (j in 2:h) o[paste0(c("b", "e"), j - 1)] <- rapport(un[, j])
  if (h == 3) { g <- rapport(un[, 2] - un[, 3]); o["long"] <- g[1] / g[2]; w <- rep(0, K); w[2 + p + seq_len(q[1])] <- 1; w[2 + p + q[1] + seq_len(q[2])] <- -1; if (sum(q)) o["court"] <- sum(w * b) / sqrt(sum(w * (V %*% w))) }
  o
}
memoire <- function(X, y, h = 4) { e <- carres(X, y)$e; n <- length(e); u <- carres(cbind(X, sapply(1:h, function(i) c(rep(0, i), e[1:(n - i)]))), e)$e; n * (1 - sum(u^2) / sum(e^2)) }      # les erreurs ont-elles de la mémoire ? seuil à 5 % : 9,49
choisir <- function(Y, s, critere = "bic", M = 4) {                  # p de 1 à M, chaque q de 0 à M, sur les mêmes dates
  k <- ncol(Y) - 1; G <- as.matrix(expand.grid(c(rep(list(0:M), k), list(1:M))))[, (k + 1):1]
  note <- apply(G, 1, function(c) { x <- colonnes(Y, c[1], c[-1], s, M - 1); n <- length(x$y); n * log(sum(carres(x$X, x$y)$e^2) / n) + (if (critere == "aic") 2 else log(n)) * ncol(x$X) }); unname(G[which.min(note), ])
}
rejouer <- function(y, x, p, q, s, r, N, temps = 0) {                # histoires sans aucun lien durable, mais avec les mêmes surprises ; x est retiré, puis coupé en hausses et baisses
  Y <- serie(y, x); d <- diff(Y); dx <- diff(x); n <- length(dx); m <- max(recul(p, q), 1); z <- colonnes(Y, p, q, s, m); Z <- z$X[, -(1:3), drop = FALSE]; k <- ncol(Z); y0 <- carres(Z, z$y); g <- y0$b; f <- Z[, k - s + 1:s, drop = FALSE]; t <- (m + 1):n
  x0 <- carres(cbind(sapply(1:m, function(i) dx[t - i]), f), dx[t]); G <- x0$b; T <- n - m; fy <- drop(f %*% g[k - s + 1:s]); fx <- drop(f %*% G[m + 1:s])
  L <- replicate(N, {
    a <- d[, 1]; b <- dx; u <- vapply(1:T, function(i) floor(u01() * T) + 1, 0)
    for (t in (m + 1):n) { b[t] <- fx[t - m] + x0$e[u[t - m]] + sum(G[1:m] * b[t - 1:m]); w <- c(a[t - seq_len(p - 1)], pmax(b[t + 1 - seq_len(q[1])], 0), pmin(b[t + 1 - seq_len(q[2])], 0)); a[t] <- fy[t - m] + y0$e[u[t - m]] + sum(g[seq_along(w)] * w) }
    v <- estimer(serie(c(0, cumsum(a)), c(0, cumsum(b))), p, q, s, temps); c(v["F"], v["t"], abs(v["long"]))
  }); c(rejeu_F = (1 + sum(L[1, ] >= r["F"])) / (N + 1), rejeu_t = (1 + sum(L[2, ] <= r["t"])) / (N + 1), rejeu_long = (1 + sum(L[3, ] >= abs(r["long"]))) / (N + 1), fausse = 100 * mean(L[3, ] > 1.96))
}
ecrire <- function(nom, y, x, o, s, N = 0, temps = 0) {
  p <- o[1]; q <- o[-1]; Y <- serie(y, x); z <- colonnes(Y, p, q, s, recul(p, q), temps); r <- c(estimer(Y, p, q, s, temps), p = p, q1 = q[1], q2 = q[2], memoire = memoire(z$X, z$y)); if (N) r <- c(r, rejouer(y, x, p, q, s, r, N, temps)); sortir(nom, r)
}
resume <- function(nom, y, x, j, s, temps = 0) { Y <- serie(y, x); q <- c(j, j); z <- colonnes(Y, j, q, s, recul(j, q), temps); sortir(nom, c(estimer(Y, j, q, s, temps)[c("F", "t", "long", "court")], memoire = memoire(z$X, z$y))) }      # le même modèle avec j retards partout
chemin <- function(b, p, q, j, H) {                                  # (8.8) : x monte (j = 1) ou baisse (j = 2) de 1 pour toujours ; où est y, h dates plus tard ?
  g <- if (j == 1) 1 else -1; w <- g * b[2 + p + (if (j == 2) q[1] else 0) + seq_len(q[j])]; y <- 0; d <- numeric(0)
  for (t in 0:H) { v <- b[1] * y[t + 1] + (if (t) g * b[j + 1] else 0) + (if (t < length(w)) w[t + 1] else 0); for (i in seq_len(min(p - 1, t))) v <- v + b[3 + i] * d[t + 1 - i]; d <- c(d, v); y <- c(y, y[t + 1] + v) }
  y[-1]
}
quantile_ <- function(v, a) sort(v)[floor(a * (length(v) + 1) + 1e-9)]

dx <- c(1, -1, 2, -2, 1, -1); dy <- c(1, -2, 1, -3, 0, -1); up <- pmax(dx, 0); dn <- pmin(dx, 0)                         # six dates, à la main
a <- sum(up * dy) / sum(up^2); b <- sum(dn * dy) / sum(dn^2); s2 <- sum((dy - a * up - b * dn)^2) / 4; sortir("main", c(hausse = a, baisse = b, variance = s2, t = (a - b) / sqrt(s2 / sum(up^2) + s2 / sum(dn^2))))
b <- c(-0.5, 0.2, 0.6, 0.1, 0.5); h <- c(0, 1, 2, 30); for (j in 1:2) sortir("main", setNames(chemin(b, 1, c(1, 1), j, 30)[h + 1], paste0(c("h", "b")[j], h)))

d <- read.csv("../donnees/etats_unis.csv"); x <- 100 * log(d$pib); y <- d$chomage; H <- c(0, 1, 2, 4, 8, 20, 40)      # États-Unis, 1959 à 2009
L <- unname(cbind(y, x)); o <- choisir(L, 1); z <- colonnes(L, o[1], o[2], 1, recul(o[1], o[2])); sortir("us_droit", c(estimer(L, o[1], o[2], 1), p = o[1], q1 = o[2], memoire = memoire(z$X, z$y)))
Y <- serie(y, x); o <- choisir(Y, 1); ecrire("us_bic", y, x, o, 1, 499); ecrire("us_aic", y, x, choisir(Y, 1, "aic"), 1); ecrire("us_temps", y, x, o, 1, temps = 1)
for (j in 1:4) resume(paste0("us_", j), y, x, j, 1)
for (v in list(list("avant_1984", 1:100), list("depuis_1984", 101:203), list("avant_2008", 1:196))) ecrire(paste0("us_", v[[1]]), y[v[[2]]], x[v[[2]]], o, 1)
v <- x - mean(diff(x)) * 0:202; Z <- serie(y, v); k <- choisir(Z, 1); ecrire("us_moyenne", y, v, k, 1); z <- colonnes(Z, k[1], k[-1], 1, recul(k[1], k[-1])); b <- carres(z$X, z$y)$b; sortir("us_moyenne", c(h4 = chemin(b, k[1], k[-1], 1, 4)[5], b4 = chemin(b, k[1], k[-1], 2, 4)[5]))      # on coupe à la croissance moyenne, et non à zéro
p <- o[1]; q <- o[-1]; m <- recul(p, q); z <- colonnes(Y, p, q, 1, m); r <- carres(z$X, z$y); b <- r$b; A <- chemin(b, p, q, 1, 40); B <- chemin(b, p, q, 2, 40); n <- length(r$e); fixe <- drop(z$X[, 2:3] %*% b[2:3] + z$X[, -(1:(p + 2))] %*% b[-(1:(p + 2))])
R <- replicate(499, {                                                # (8.9) : l'incertitude des chemins ; x reste le même, les surprises de y sont retirées
  k <- vapply(1:n, function(i) floor(u01() * n) + 1, 0); w <- Y[1:(m + 1), 1]; for (t in 1:n) { i <- length(w); v <- w[i] + b[1] * w[i] + fixe[t] + r$e[k[t]]; for (j in seq_len(p - 1)) v <- v + b[3 + j] * (w[i + 1 - j] - w[i - j]); w <- c(w, v) }
  z <- colonnes(cbind(w, Y[, -1]), p, q, 1, m); c_ <- carres(z$X, z$y)$b; a <- chemin(c_, p, q, 1, 40); e <- chemin(c_, p, q, 2, 40); cbind(a, e, a + e)
})
for (j in 1:3) for (h in H) sortir(paste0("us_", c("hausse", "baisse", "somme")[j]), setNames(c(cbind(A, B, A + B)[h + 1, j], quantile_(R[h + 1, j, ], 0.025), quantile_(R[h + 1, j, ], 0.975)), paste0(c("h", "bas", "haut"), h)))

d <- read.csv("../donnees/algerie_petrole.csv"); q3 <- function(v) matrix(v, 3); x <- 100 * log(colMeans(q3(d$brent))); P <- 100 * log(colMeans(q3(d$ipc))); M2 <- 100 * log(q3(d$m2)[3, ])      # Algérie, par trimestre
k <- couper(x); t <- 0:91; sortir("alg", c(hausses = k[92, 1], baisses = k[92, 2], n_hausses = sum(diff(x) > 0), corr_h = cor(k[, 1], t), corr_b = cor(k[, 2], t), corr_chemin = cor(k[, 1] - k[, 2], t), corr_x = cor(x, t)))
for (v in list(list("prix", P), list("monnaie", M2))) {
  o <- choisir(serie(v[[2]], x), 4); ecrire(v[[1]], v[[2]], x, o, 4, 499); ecrire(paste0(v[[1]], "_temps"), v[[2]], x, o, 4, 499, 1)
  for (j in 1:4) { resume(paste0(v[[1]], "_", j), v[[2]], x, j, 4); resume(paste0(v[[1]], "_", j, "_temps"), v[[2]], x, j, 4, 1) }
}

for (v in list(list("sans", 0), list("avec", 0.5))) {                # les seuils quand x est coupé en deux, sans aucun lien
  L <- replicate(2000, { w <- matrix(normales(400), ncol = 2, byrow = TRUE); estimer(serie(cumsum(w[, 1]), cumsum(w[, 2] + v[[2]])), 1, c(0, 0), 1)[c("F", "t")] }); sortir(paste0("bornes_", v[[1]]), c(F = sort(L[1, ])[1900], t = sort(L[2, ])[100]))
}
monde <- function(nom, pente, lien, bh, bb) {                        # 92 dates : on compte les liens trouvés, et les fausses différences entre hausses et baisses
  sortir(paste0("monde_", nom), rowSums(replicate(1000, {
    w <- matrix(normales(184), ncol = 2, byrow = TRUE); x <- cumsum(w[, 2]); k <- couper(x); u <- bh * k[, 1] + bb * k[, 2]; y <- rep(0, 92); for (t in 2:92) y[t] <- y[t - 1] + pente + w[t, 1] - lien * (y[t - 1] - u[t - 1])
    r <- estimer(serie(y, x), 1, c(1, 1), 1); z <- estimer(serie(y, x), 1, c(1, 1), 1, 1); l <- estimer(cbind(y, x), 1, 1, 1)
    c(lien = unname(r["F"] > 5.73 && r["t"] < -3.53), lien_droit = unname(l["F"] > 5.73 && l["t"] < -3.22), long = unname(abs(r["long"]) > 1.96), long_temps = unname(abs(z["long"]) > 1.96), court = unname(abs(r["court"]) > 1.96))
  })) / 10)
}
monde("rien", 0, 0, 0, 0); monde("rien_monte", 0.5, 0, 0, 0); monde("rien_monte_vite", 1, 0, 0, 0); monde("egal", 0, 0.2, 1, 1); monde("inegal", 0, 0.2, 1, 0.5)
d <- read.csv("../donnees/etats_unis.csv"); x <- 100 * log(d$pib); ecrire("us_temps_rejoue", d$chomage, x, choisir(serie(d$chomage, x), 1), 1, 499, 1)      # dernière vérification : le lien américain, avec le temps
