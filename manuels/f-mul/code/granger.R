# Causalité au sens de Granger, équations (2.1) à (2.12) : deux séries à la main, puis pétrole, monnaie et prix en Algérie, et simulations, R de base

g0 <- 20270502; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }
normales <- function(n) { v <- matrix(replicate(2 * ceiling(n / 2), u01()), 2); a <- sqrt(-2 * log(v[1, ])); c(a * cos(2 * pi * v[2, ]), a * sin(2 * pi * v[2, ]))[1:n] }
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))
empiler <- function(Y, D, P) { n <- nrow(Y); Z <- D[(P + 1):n, , drop = FALSE]; for (i in seq_len(P)) Z <- cbind(Z, Y[(P + 1 - i):(n - i), , drop = FALSE]); unname(Z) }
carres <- function(Z, y) { I <- solve(crossprod(Z)); b <- I %*% crossprod(Z, y); list(b = b, u = y - Z %*% b, I = I) }
granger <- function(Y, D, i, J, p, sup = 0, garde = TRUE) {          # (2.4) : le passé des séries J aide-t-il la série i ? sup retards en plus, non testés (2.11)
  k <- ncol(Y); d <- ncol(D); P <- p + sup; ici <- rep_len(garde, nrow(Y))[(P + 1):nrow(Y)]; Z <- empiler(Y, D, P)[ici, , drop = FALSE]; y <- unname(Y[(P + 1):nrow(Y), i])[ici]
  c <- d + rep(k * (seq_len(p) - 1), each = length(J)) + J; m <- carres(Z, y); v <- carres(Z[, -c, drop = FALSE], y)$u; q <- length(c); nu <- length(y) - ncol(Z); s <- sum(m$u^2)
  list(F = (sum(v^2) - s) / q / (s / nu), q = q, nu = nu, contraint = sum(v^2), complet = s, b = drop(m$b), c = c, Z = Z, u = drop(m$u), I = m$I)
}
proba <- function(r) pf(r$F, r$q, r$nu, lower.tail = FALSE)
robuste <- function(r) { h <- rowSums(r$Z %*% r$I * r$Z); V <- r$I %*% crossprod(r$Z * r$u / (1 - h)) %*% r$I; c <- r$c; f <- drop(r$b[c] %*% solve(V[c, c], r$b[c])) / r$q; c(f, pf(f, r$q, r$nu, lower.tail = FALSE)) }      # variances différentes d'une date à l'autre
holm <- function(p) p.adjust(p, "holm")                              # (2.10)

x <- c(-3, -3, 1, 3, 1, 1, 1, -1, -3); z <- c(-1, 1, 1, -1, 1, 1, -1, -1, -1); H <- cbind(x, z); vide <- matrix(1, 9, 0)      # neuf dates, à la main
for (i in 1:2) { r <- granger(H, vide, i, 3 - i, 1); sortir(paste0("main_", c("z_vers_x", "x_vers_z")[i]), c(memoire = r$b[i], effet = r$b[3 - i], contraint = r$contraint, complet = r$complet, F = r$F, p = proba(r))) }
A <- matrix(c(0.5, 0, 0, 0.4, 0.5, 0, 0, 0.4, 0.5), 3); B <- A %*% A; sortir("chaine", c(direct = A[1, 3], deux = B[1, 3], trois = (B %*% A)[1, 3]))      # z agit sur w, w agit sur x (2.8)
s <- 0.5; sortir("cachee", c(sans = 1 + s, avec = s + s / (1 + s), gain = 100 * (1 - (s + s / (1 + s)) / (1 + s))))                  # (2.12)
for (m in c(1, 6, 20)) sortir(paste0("plusieurs_", m), c(risque = 100 * (1 - 0.95^m)))

d <- read.csv("../donnees/algerie_petrole.csv"); q3 <- function(v) matrix(v, 3)
N <- 100 * log(cbind(colMeans(q3(d$brent)), q3(d$m2)[3, ], colMeans(q3(d$ipc)))); Y <- diff(N); n <- nrow(Y); nom <- c("petrole", "monnaie", "prix")
saisons <- function(n) cbind(1, t(sapply(1:n, function(t) (t %% 4 == 1:3) - 0.25)))
D <- saisons(n); paires <- list(c(1, 2), c(1, 3), c(2, 1), c(2, 3), c(3, 1), c(3, 2))
R <- lapply(paires, function(a) granger(Y, D, a[1], a[2], 2)); P <- sapply(R, proba); K <- holm(P)
for (l in 1:6) sortir(paste("test", nom[paires[[l]][2]], nom[paires[[l]][1]], sep = "_"), c(F = R[[l]]$F, p = P[l], holm = K[l]))
for (i in 1:3) { r <- granger(Y, D, i, (1:3)[-i], 2); sortir(paste0("tous_", nom[i]), c(F = r$F, p = proba(r))) }
r <- R[[3]]; f <- robuste(r); sortir("monnaie", c(contraint = r$contraint, complet = r$complet, gain = 100 * (1 - r$complet / r$contraint), mesure = log(r$contraint / r$complet), nu = r$nu, F_robuste = f[1], p_robuste = f[2]))      # (2.5)
for (p in c(1, 2, 3, 4, 6)) { a <- granger(Y, D, 2, 1, p); sortir(paste0("retards_", p), c(F = a$F, p = proba(a), deux_series = proba(granger(Y[, 1:2], D, 2, 1, p)), niveaux = proba(granger(N, saisons(n + 1), 2, 1, p + 1, 1)))) }
t <- 1:n; garde <- list(sans_crise = t < 27 | t > 30, avant_2014 = t < 50, depuis_2014 = t >= 50)
for (v in names(garde)) { r <- granger(Y, D, 2, 1, 2, garde = garde[[v]]); sortir(paste0("periode_", v), c(n = r$nu + 10, F = r$F, p = proba(r), robuste = robuste(r)[2])) }
Z <- empiler(Y, D, 2); y <- Y[3:n, ]; m <- carres(Z, y); U <- m$u; B <- m$b; C <- cor(U)
for (a in list(c(1, 2), c(1, 3), c(2, 3))) sortir(paste("instant", nom[a[1]], nom[a[2]], sep = "_"), c(r = C[a[1], a[2]], Q = nrow(U) * C[a[1], a[2]]^2))      # même trimestre (2.6)

libre <- setdiff(1:ncol(Z), R[[3]]$c); m <- carres(Z[, libre], y[, 2]); B0 <- B; B0[, 2] <- 0; B0[libre, 2] <- m$b; U0 <- U; U0[, 2] <- m$u; T <- nrow(U)
F0 <- sort(replicate(999, {                                          # 999 histoires où le pétrole n'aide pas la monnaie, avec les surprises observées
  e <- U0[1 + floor(T * replicate(T, u01())), ]; W <- rbind(Y[1:2, ], matrix(0, T, 3))
  for (s in 3:(T + 2)) W[s, ] <- drop(c(D[s, ], W[s - 1, ], W[s - 2, ]) %*% B0) + e[s - 2, ]
  granger(W, D, 2, 1, 2)$F
})); sortir("rejeu", c(p = (1 + sum(F0 >= R[[3]]$F)) / 1000, seuil = F0[950], max = F0[999]))

un <- matrix(1, 500, 1); u_ <- function(n) un[1:n, , drop = FALSE]; pt <- function(...) proba(granger(...)) < 0.05
fois <- function(n, f, noms, titre) sortir(titre, setNames(100 * rowMeans(replicate(n, f())), noms))
mat <- function(n, k) matrix(normales(n * k), ncol = k, byrow = TRUE); cumul <- function(W) unname(apply(W, 2, cumsum))
fois(1000, function() { v <- mat(93, 3); w <- v[, 1]; H <- cbind(w[2:92] + sqrt(0.5) * v[3:93, 2], w[1:91] + sqrt(0.5) * v[3:93, 3], w[3:93]); c(pt(H[, 1:2], u_(91), 2, 1, 2), pt(H, u_(91), 2, 1, 2), pt(H[, 1:2], u_(91), 1, 2, 2)) }, c("sans", "avec", "retour"), "simulation_cachee")      # une cause cachée w agit sur x puis, une date plus tard, sur z
for (n_ in c(92, 400)) fois(1000, function() { W <- cumul(mat(n_, 2)); c(pt(W, u_(n_), 1, 2, 2), pt(diff(W), u_(n_ - 1), 1, 2, 2), pt(W, u_(n_), 1, 2, 2, 1)) }, c("niveaux", "hausses", "retard_en_plus"), paste0("simulation_marches_", n_))      # deux marches au hasard sans aucun lien
fois(1000, function() { W <- mat(91, 3); P <- sapply(paires, function(a) proba(granger(W, u_(91), a[1], a[2], 2))); c(min(P) < 0.05, min(holm(P)) < 0.05) }, c("sans", "holm"), "simulation_six")      # trois séries sans aucun lien : six tests
L <- t(chol(crossprod(U) / (T - 10))); X <- saisons(141)             # le lien estimé est vrai : combien de fois le voit-on ?
fois(500, function() {
  e <- mat(141, 3) %*% t(L); W <- matrix(0, 141, 3); for (s in 3:141) W[s, ] <- drop(c(X[s, ], W[s - 1, ], W[s - 2, ]) %*% B) + e[s, ]
  W <- W[51:141, ]; c(pt(W, X[51:141, ], 2, 1, 2), pt(rbind(0, cumul(W)), X[50:141, ], 2, 1, 3, 1))
}, c("hausses", "retard_en_plus"), "simulation_vrai")
