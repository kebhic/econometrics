# VAR bayésiens, équations (9.1) à (9.10) : un coefficient à la main, neuf séries américaines et un examen de prévision, le pétrole et la monnaie en Algérie, puis des mondes où l'on connaît la vérité, R de base

g0 <- 20270509; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }
normales <- function(n) { v <- matrix(vapply(seq_len(2 * ceiling(n / 2)), function(i) u01(), 0), 2); a <- sqrt(-2 * log(v[1, ])); c(a * cos(2 * pi * v[2, ]), a * sin(2 * pi * v[2, ]))[1:n] }
tableau <- function(n, k) matrix(normales(n * k), n, k, byrow = TRUE)
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))
bloc <- function(Y, p, F = NULL) { T <- nrow(Y); X <- do.call(cbind, lapply(1:p, function(l) Y[(p - l + 1):(T - l), , drop = FALSE])); list(X = unname(cbind(X, 1, if (!is.null(F)) F[(p + 1):T, ])), Z = unname(Y[(p + 1):T, , drop = FALSE])) }      # (9.2) : retards, constante, saison
mco <- function(b) solve(crossprod(b$X), crossprod(b$X, b$Z))
tailles <- function(Y, p = 4) apply(Y, 2, function(y) { b <- bloc(matrix(y), p); sum((b$Z - b$X %*% mco(b))^2) / (nrow(b$Z) - p - 1) })      # la variance des surprises de chaque série, prise seule
GRILLE <- c(0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1, 2, 10)
bayes <- function(Y, p, lam, d, F = NULL, s2 = tailles(Y)) {         # (9.3) à (9.9) : l'idée de départ, puis les données
  b <- bloc(Y, p, F); X <- b$X; Z <- b$Z; n <- ncol(Y); T <- nrow(X); K <- ncol(X); w <- rep(1e-6, K); for (l in 1:p) w[(l - 1) * n + 1:n] <- l^2 * s2 / lam^2
  B0 <- matrix(0, K, n); B0[cbind(1:n, 1:n)] <- d; A <- crossprod(X) + diag(w); B <- solve(A, crossprod(X, Z) + w * B0); E <- Z - X %*% B; D <- B - B0; S <- diag(s2) + crossprod(E) + crossprod(D, w * D); ld <- function(M) 2 * sum(log(diag(chol(M))))
  list(B = B, A = A, S = S, nu = T + n + 2, T = T, p = p, lam = lam, note = n / 2 * sum(log(w)) - n / 2 * ld(A) + (n + 2) / 2 * sum(log(s2)) - (T + n + 2) / 2 * ld(S))
}
choix <- function(L) L[[which.max(sapply(L, `[[`, "note"))]]
meilleur <- function(Y, p, d, F = NULL) { s2 <- tailles(Y); choix(lapply(GRILLE, function(l) bayes(Y, p, l, d, F, s2))) }      # (9.9) : la force que les données préfèrent
prevoir <- function(Y, B, p, H) { L <- Y[nrow(Y) - p + 1:p, , drop = FALSE]; for (h in 1:H) { m <- nrow(L); L <- rbind(L, drop(c(t(L[m + 1 - 1:p, , drop = FALSE]), 1) %*% B)) }; L[p + 1:H, , drop = FALSE] }
tirer <- function(r) {                                               # (9.7) : un tirage de la loi a posteriori
  n <- nrow(r$S); W <- tableau(r$nu, n); C <- t(chol(r$S)); S <- C %*% solve(crossprod(W)) %*% t(C); list(B = r$B + t(chol(solve(r$A))) %*% tableau(nrow(r$B), n) %*% chol(S), S = S)
}
effets <- function(B, S, p, H, choc = 10) {                          # une surprise sur la première série ; effets cumulés
  n <- nrow(S); c_ <- chol(S)[1, ]; I <- matrix(choc * c_ / c_[1], 1); for (h in 1:H) { v <- 0; for (l in 1:min(p, h)) v <- v + I[h - l + 1, ] %*% B[(l - 1) * n + 1:n, ]; I <- rbind(I, v) }; apply(I, 2, cumsum)
}
quantile_ <- function(v, a) sort(v)[floor(a * (length(v) + 1) + 1e-9)]

x <- c(1, 1, 1, 1); y <- c(1, 0, 1, 0); xy <- sum(x * y); xx <- sum(x^2); sortir("main", c(mco = xy / xx, vers_0 = xy / (xx + 4), vers_1 = (xy + 4) / (xx + 4), fort = xy / (xx + 36), faible = xy / (xx + 0.25), ligne = sum(c(x, 2) * c(y, 0)) / sum(c(x, 2)^2)))      # un coefficient, à la main

d <- read.csv("../donnees/etats_unis_9.csv"); N <- names(d)[-(1:2)]; delta <- c(0, 0, 1, 1, 0, 0, 0, 0, 0)      # États-Unis, neuf séries, 1959 à 2009
Y <- unname(sapply(N, function(c) if (c %in% c("chomage", "taux")) d[[c]][-1] else 400 * diff(log(d[[c]])))); noms <- c("pib", "prix", "chomage")
for (n in c(3, 4, 9)) { L <- sapply(GRILLE, function(l) bayes(Y[, 1:n], 4, l, delta[1:n])$note); m <- max(L); sortir(paste0("us_", n), c(coefficients = n * (4 * n + 1), force = GRILLE[which.max(L)], setNames(L - m, paste0("note_", GRILLE)))) }
P <- list(); H <- 4                                                  # l'examen : on prévoit sans connaître la suite, puis on compare
for (t in 100:(nrow(Y) - 4)) {
  W <- Y[1:t, ]; V <- Y[t + 1:H, 1:3]; faute <- function(k, Q) P[[k]] <<- c(P[[k]], Q[, 1:3] - V)
  faute("simple", matrix(ifelse(delta == 1, W[t, ], colMeans(W)), H, 9, byrow = TRUE)); faute("seule", sapply(1:3, function(j) { w <- W[, j, drop = FALSE]; prevoir(w, mco(bloc(w, 4)), 4, H) }))
  for (n in c(3, 4, 9)) {
    w <- W[, 1:n]; s2 <- tailles(w); faute(paste0("mco_", n), prevoir(w, mco(bloc(w, 4)), 4, H)); L <- lapply(GRILLE, function(l) bayes(w, 4, l, delta[1:n], NULL, s2)); r <- choix(L); faute(paste0("bayes_", n), prevoir(w, r$B, 4, H)); k <- paste0("force_", n); P[[k]] <- c(P[[k]], r$lam)
    if (n == 9) for (z in L) faute(paste0("fixe_", z$lam), prevoir(w, z$B, 4, H))
  }
  faute("un_retard_9", prevoir(W, mco(bloc(W, 1)), 1, H))
}
P <- lapply(P, function(v) if (length(v) > 200) array(v, c(4, 3, length(v) / 12)) else v)
for (k in names(P)) if (startsWith(k, "force")) sortir(paste0("examen_", k), c(min = min(P[[k]]), max = max(P[[k]]))) else { e <- sqrt(apply(P[[k]]^2, 1:2, mean)); sortir(paste0("examen_", k), setNames(c(e[1, ], e[4, ]), paste0(noms, "_", rep(c(1, 4), each = 3)))) }
duel <- function(a, b, j, h, fin) {                                  # l'écart entre deux méthodes dépasse-t-il le hasard ? moyenne des différences, écart-type robuste
  q <- P[[a]][h, j, 1:fin]^2 - P[[b]][h, j, 1:fin]^2; u <- q - mean(q); mean(q) / sqrt((sum(u^2) + 2 * sum(sapply(1:4, function(i) (1 - i / 5) * sum(u[(i + 1):fin] * u[1:(fin - i)])))) / fin^2)
}
tout <- dim(P$simple)[3]; avant <- 92                                # examens dont le dernier trimestre à prévoir est avant 2008
for (v in list(c("mco_9", "bayes_9"), c("bayes_9", "seule"), c("bayes_9", "bayes_3"))) for (h in c(1, 4)) for (j in 1:3) { o <- c(duel(v[1], v[2], j, h, tout), duel(v[1], v[2], j, h, avant)); names(o) <- paste0(noms[j], "_", h, c("", "_avant")); sortir(paste("duel", v[1], v[2], sep = "_"), o) }

d <- read.csv("../donnees/algerie_petrole.csv"); q3 <- function(v) matrix(v, 3); Y <- 100 * diff(log(cbind(colMeans(q3(d$brent)), q3(d$m2)[3, ], colMeans(q3(d$ipc))))); F <- sapply(0:2, function(j) ((seq_len(nrow(Y)) - 1) %% 4 == j) - 0.25)      # Algérie, par trimestre
for (p in 1:8) {
  r <- meilleur(Y, p, rep(0, 3), F); z <- bloc(Y, p, F); b <- mco(z); e <- z$Z - z$X %*% b; A <- effets(r$B, r$S / (r$T + 1), p, 8); C <- effets(b, crossprod(e) / (nrow(e) - ncol(z$X)), p, 8); sortir(paste0("alg_", p), c(force = r$lam, bayes_4 = A[5, 2], bayes_8 = A[9, 2], mco_4 = C[5, 2], mco_8 = C[9, 2], prix_bayes_4 = A[5, 3], prix_mco_4 = C[5, 3]))
}
h <- c(0, 1, 2, 4, 6, 8)                                             # ce que l'on sait vraiment : 999 tirages
for (v in list(list("bayes_2", 2, NULL), list("bayes_4", 4, NULL), list("vague_4", 4, 10), list("strict_4", 4, 0.05))) {
  p <- v[[2]]; r <- if (is.null(v[[3]])) meilleur(Y, p, rep(0, 3), F) else bayes(Y, p, v[[3]], rep(0, 3), F); L <- replicate(999, { z <- tirer(r); effets(z$B, z$S, p, 8)[h + 1, 2] })
  for (i in 1:6) sortir(paste0("tirages_", v[[1]]), setNames(sapply(c(0.025, 0.5, 0.975), function(a) quantile_(L[i, ], a)), paste0(c("bas", "milieu", "haut"), h[i]))); sortir(paste0("tirages_", v[[1]]), c(positif = 100 * mean(L[4, ] > 0)))
}

monde <- function(nom, A1, A2) {                                     # six séries, 80 dates : l'erreur que l'on pouvait éviter, et la confiance à donner aux intervalles
  n <- 6; B <- rbind(t(A1), t(A2), 0); C <- rowSums(replicate(500, {
    e <- tableau(102, n); for (t in 3:102) e[t, ] <- e[t, ] + A1 %*% e[t - 1, ] + A2 %*% e[t - 2, ]
    y <- e[21:102, ]; z <- bloc(y, 2); b <- mco(z); r <- meilleur(y, 2, rep(0, n)); v <- c(y[82, ], y[81, ], 1); u <- z$Z - z$X %*% b; I <- solve(crossprod(z$X)); J <- solve(r$A); f <- function(Q) mean((v %*% (Q - B))^2)
    ok <- function(Q, M, s, k, j) abs(Q[k, j] - B[k, j]) < 1.96 * sqrt(M[k, k] * s[j, j]); s <- crossprod(u) / (nrow(u) - ncol(z$X)); w <- r$S / (r$T + 1); c(f(b), f(r$B), f(0 * B), ok(b, I, s, 1, 1), ok(r$B, J, w, 1, 1), ok(b, I, s, 8, 1), ok(r$B, J, w, 8, 1), r$lam)
  })); sortir(paste0("monde_", nom), c(erreur_mco = C[1] / 500, erreur_bayes = C[2] / 500, erreur_moyenne = C[3] / 500, propre_mco = C[4] / 5, propre_bayes = C[5] / 5, croise_mco = C[6] / 5, croise_bayes = C[7] / 5, force = C[8] / 500))
}
I6 <- diag(6); G6 <- I6[, c(6, 1:5)]; monde("calme", 0.5 * I6 + 0.1 * G6, 0 * I6); monde("croise", 0 * I6, 0.7 * G6)
