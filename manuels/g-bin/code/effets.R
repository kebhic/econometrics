# Effets marginaux et qualité de l'ajustement, équations (3.1) à (3.10) : effets moyens, méthode delta, pseudo-R2, Brier, seuils, aire sous la courbe, simulations, R de base
L <- plogis
logit <- function(y, X) {                                            # maximum de vraisemblance par la méthode de Newton (chapitre 2)
  b <- numeric(ncol(X))
  for (k in 1:100) { p <- L(drop(X %*% b)); pas <- drop(solve(crossprod(X * (p * (1 - p)), X), crossprod(X, y - p))); b <- b + pas; if (max(abs(pas)) < 1e-11) break }
  p <- L(drop(X %*% b)); list(b = b, V = solve(crossprod(X * (p * (1 - p)), X)), p = p)
}
continu <- function(m, X, C) {                                       # effet moyen d'une petite hausse (3.2) et son écart-type (3.4) ; C : dérivée de chaque ligne de X
  p <- L(drop(X %*% m$b)); f <- p * (1 - p); c0 <- drop(C %*% m$b); g <- colMeans(f * (1 - 2 * p) * c0 * X + f * C); c(mean(f * c0), sqrt(drop(g %*% m$V %*% g)))
}
discret <- function(m, X0, X1) {                                     # effet moyen du passage de X0 à X1 (3.3)
  p <- L(drop(X0 %*% m$b)); q <- L(drop(X1 %*% m$b)); g <- colMeans(q * (1 - q) * X1 - p * (1 - p) * X0); c(mean(q - p), sqrt(drop(g %*% m$V %*% g)))
}
aire <- function(y, p) { d <- outer(p[y == 1], p[y == 0], "-"); mean((d > 0) + 0.5 * (d == 0)) }                                  # part des paires bien classées (3.9) ; une égalité compte pour un demi
qualite <- function(y, p) {                                          # pseudo-R2 (3.6), Brier (3.7), aire (3.9), test de Hosmer et Lemeshow avec dix groupes
  m <- mean(y); l0 <- length(y) * (m * log(m) + (1 - m) * log(1 - m)); g <- floor(10 * (seq_along(y) - 1) / length(y)); o <- order(p)
  h <- sum(sapply(0:9, function(j) { i <- o[g == j]; (sum(y[i]) - sum(p[i]))^2 / (length(i) * mean(p[i]) * (1 - mean(p[i]))) }))
  c(pseudo_R2 = 1 - sum(log(ifelse(y == 1, p, 1 - p))) / l0, brier = mean((y - p)^2), aire = aire(y, p), HL = h)
}
seuil <- function(y, p, s) { o <- p > s; c(sensibilite = mean(o[y == 1]), specificite = mean(!o[y == 0]), exact = mean(o == (y == 1)), precision = mean(y[o])) }  # sensibilité, spécificité, part de bonnes réponses (3.8), justesse des alertes

R <- list(); p <- c(0.8, 0.6, 0.3, 0.7, 0.4, 0.2, 0.1); y <- c(1, 1, 1, 0, 0, 0, 0); q <- c(0.9, 0.5, 0.1)                         # calcul à la main : trois effets, puis sept prévisions
R$main <- c(effet = mean(q * (1 - q) * 2), brier = mean((y - p)^2), aire = aire(y, p), seuil(y, p, 0.5)[1:3])

d <- read.csv("../donnees/activite.csv"); y <- d$activite; X <- as.matrix(cbind(constante = 1, d[, -1], experience2 = d$experience^2)); a <- logit(y, X); noms <- names(d)[-1]                                     # activité de 753 femmes mariées, 1975
m <- colMeans(X); m[8] <- m[6]^2; pm <- L(sum(m * a$b)); fm <- pm * (1 - pm); E <- matrix(0, 6, 3, dimnames = list(noms, NULL))
for (j in 1:6) {
  C <- matrix(0, nrow(X), 8); C[, j + 1] <- 1; c0 <- a$b[j + 1]
  if (noms[j] == "experience") { C[, 8] <- 2 * X[, 6]; c0 <- a$b[6] + 2 * a$b[8] * m[6] }                                           # l'expérience entre deux fois dans la courbe (3.5)
  E[j, ] <- c(continu(a, X, C), fm * c0)
}
R$effet <- E[, 1]; R$ecart <- E[, 2]; R$femme_moyenne <- E[, 3]; change <- function(j, v) { Z <- X; Z[, j] <- v; Z }
u <- discret(a, change(2, 0), change(2, 1)); w <- discret(a, change(2, 1), change(2, 2)); t <- discret(a, X, change(5, X[, 5] + 4)); e <- L(drop(change(2, 1) %*% a$b)) - L(drop(change(2, 0) %*% a$b))
R$discret <- c(premier_enfant = u[1], ecart_premier = u[2], deuxieme_enfant = w[1], ecart_deuxieme = w[2], quatre_ans = t[1], ecart_quatre = t[2], plus_fort = min(e), plus_faible = max(e))
R$activite <- c(qualite(y, a$p), seuil(y, a$p, 0.5)[1:3])

d <- read.csv("../donnees/credit.csv"); y <- d$refus; pair <- seq_along(y) %% 2 == 0; v <- c("charges", "pret_valeur", "incident", "assurance_refusee")               # 2 380 demandes de crédit ; une sur deux sert à estimer, l'autre à juger
for (s in list(list("charges", 1), list("trois", 3), list("quatre", 4))) {
  X <- as.matrix(cbind(1, d[, v[1:s[[2]]]])); p <- logit(y, X)$p; q <- L(drop(X[pair, ] %*% logit(y[!pair], X[!pair, ])$b)); nom <- paste0("credit_", s[[1]]); R[[nom]] <- c(qualite(y, p), aire_nouvelle = aire(y[pair], q))
  if (s[[1]] == "quatre") for (k in list(c(50, 0.5), c(20, 0.2), c(12, 0.125))) R[[paste0("seuil_", k[1])]] <- seuil(y, p, k[2])
  if (s[[1]] == "charges") R[[nom]] <- c(R[[nom]], seuil(y, p, 0.5)[1:3])
}

h0 <- 20270303; h <- function() { h0 <<- (h0 * 1664525 + 1013904223) %% 4294967296; (h0 + 0.5) / 4294967296 }
tableau <- function(n, k) { e <- numeric(n * k); for (i in seq_along(e)) { a <- h(); e[i] <- sqrt(-2 * log(a)) * cos(2 * pi * h()) }; matrix(e, n, k, byrow = TRUE) }                                                # n lignes, k colonnes, loi normale
echantillon <- function() { X <- tableau(200, 16); t <- numeric(200); for (i in 1:200) t[i] <- h(); list(X = X, y = (t < L(X[, 1] - 1)) * 1) }                                                                      # seule la première variable compte ; les quinze autres sont du bruit
z <- (0:1599 + 0.5) / 100 - 8; f <- L(z - 1); vrai <- sum(0.01 * dnorm(z) * f * (1 - f))
D <- replicate(300, {                                                # 300 fois : 200 personnes pour estimer, 200 nouvelles pour juger
  A <- echantillon(); Z <- echantillon(); r <- numeric(0)
  for (k in c(1, 16)) { B <- cbind(1, A$X[, 1:k]); m <- logit(A$y, B); r <- c(r, aire(A$y, m$p), aire(Z$y, L(drop(cbind(1, Z$X[, 1:k]) %*% m$b)))); if (k == 1) { e <- continu(m, B, cbind(0, rep(1, 200))); ok <- abs(e[1] - vrai) < 1.96 * e[2] } }
  c(r, ok)
})
R$sim <- c(setNames(rowMeans(D), c("aire_1", "aire_1_nouvelle", "aire_16", "aire_16_nouvelle", "couverture")), effet_vrai = vrai)
for (k in names(R)) cat(sprintf("%-34s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
