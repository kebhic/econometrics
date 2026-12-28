# VAR structurels, équations (3.1) à (3.12) : deux séries à la main, puis pétrole, monnaie et prix en Algérie, et une simulation, R de base

g0 <- 20270503; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }
normales <- function(n) { v <- matrix(replicate(2 * ceiling(n / 2), u01()), 2); a <- sqrt(-2 * log(v[1, ])); c(a * cos(2 * pi * v[2, ]), a * sin(2 * pi * v[2, ]))[1:n] }
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))
var_ <- function(Y, D, p) {                                          # le VAR du chapitre 1
  n <- nrow(Y); k <- ncol(Y); d <- ncol(D); Z <- D[(p + 1):n, , drop = FALSE]; for (i in 1:p) Z <- cbind(Z, Y[(p + 1 - i):(n - i), ]); Z <- unname(Z); y <- unname(Y[(p + 1):n, ])
  B <- solve(crossprod(Z), crossprod(Z, y)); U <- y - Z %*% B; list(B = B, U = U, V = crossprod(U) / (nrow(y) - ncol(Z)), A = lapply(1:p, function(i) t(B[d + k * (i - 1) + 1:k, ])))
}
reponses <- function(A, H) {                                         # les matrices Psi du chapitre 1 ; R[[1]] est la date du choc
  k <- nrow(A[[1]]); R <- list(diag(k)); for (h in seq_len(H)) { M <- matrix(0, k, k); for (i in 1:min(h, length(A))) M <- M + A[[i]] %*% R[[h + 1 - i]]; R[[h + 1]] <- M }; R
}
recursif <- function(V, o) { B <- 0 * V; B[o, o] <- t(chol(V[o, o])); B }      # (3.5) : la première série de la liste agit sur toutes les autres à la même date
longterme <- function(V, A) { M <- diag(nrow(V)) - Reduce(`+`, A); C <- solve(M); M %*% t(chol(C %*% V %*% t(C))) }      # (3.9) : seul le premier choc agit pour toujours sur la première série
parts <- function(T) { S <- Reduce(`+`, lapply(T, function(x) x^2)); 100 * S / rowSums(S) }      # (3.7) : ligne = série, colonne = choc
fois <- function(R, B) lapply(R, function(x) x %*% B)

V <- matrix(c(25, 15, 15, 25), 2); A <- matrix(c(0.5, 0.1, 0.2, 0.4), 2); PSI <- reponses(list(A), 1)      # à la main
for (a in c("x_dabord", "z_dabord")) { B <- recursif(V, if (a == "x_dabord") 1:2 else 2:1); T <- fois(PSI, B); sortir(paste0("main_", a), c(xx = B[1, 1], xz = B[1, 2], zx = B[2, 1], zz = B[2, 2], xx_1 = T[[2]][1, 1], xz_1 = T[[2]][1, 2], zx_1 = T[[2]][2, 1], zz_1 = T[[2]][2, 2], part_z_1 = parts(T[1])[2, 1], part_z_2 = parts(T)[2, 1])) }
g <- atan2(4, 3); t <- seq(-g, 0, length.out = 1001); sortir("signes", c(demande_prix_min = 5 * min(cos(t)), demande_prix_max = 5 * max(cos(t)), offre_prix_min = 5 * min(sin(t)), demande_quantite_min = 5 * min(cos(t + g)), demande_quantite_max = 5 * max(cos(t + g)), offre_quantite_max = 5 * max(sin(t + g))))      # (3.10) : tous les angles permis
W <- matrix(c(4, 2, -2, 6), 2); S <- W %*% t(W); B <- longterme(S, list(A)); sortir("long", c(s11 = S[1, 1], s12 = S[1, 2], s22 = S[2, 2], b11 = B[1, 1], b12 = B[1, 2], b21 = B[2, 1], b22 = B[2, 2], recursif = S[2, 1] / S[1, 1], vrai = W[2, 1] / W[1, 1]))
for (a in c(0, 0.3, 0.6)) sortir(sprintf("courbe_%.1f", a), c(effet = (0.6 - a) / (1 - 0.6 * a)))      # (3.12), corrélation 0,6

d <- read.csv("../donnees/algerie_petrole.csv"); q3 <- function(v) matrix(v, 3)
Y <- diff(100 * log(cbind(colMeans(q3(d$brent)), q3(d$m2)[3, ], colMeans(q3(d$ipc))))); n <- nrow(Y); nom <- c("petrole", "monnaie", "prix"); D <- cbind(1, t(sapply(1:n, function(t) (t %% 4 == 1:3) - 0.25)))
effet <- function(R, B, j) { M <- t(sapply(R, function(x) x %*% B[, j])); apply(M, 2, cumsum) / B[j, j] }      # effet cumulé d'un choc qui déplace la série j de 1 ; la ligne 1 est la date du choc
m <- var_(Y, D, 2); R <- reponses(m$A, 8); B <- recursif(m$V, 1:3)
for (i in 1:3) sortir(paste0("B_", nom[i]), setNames(B[i, ], nom))
for (o in list(1:3, c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), 3:1)) { C <- recursif(m$V, o); P <- 10 * effet(R, C, 1); M <- effet(R, C, 2); sortir(paste0("ordre_", paste(c("p", "m", "x")[o], collapse = "")), c(petrole_monnaie_0 = P[1, 2], petrole_monnaie_4 = P[5, 2], petrole_monnaie_8 = P[9, 2], petrole_prix_8 = P[9, 3], monnaie_prix_0 = M[1, 3], monnaie_prix_8 = M[9, 3])) }      # les six ordres possibles
P <- 10 * effet(R, longterme(m$V, m$A), 1); sortir("long_algerie", c(monnaie_0 = P[1, 2], monnaie_4 = P[5, 2], monnaie_8 = P[9, 2]))
for (p in c(1, 3, 4)) { k <- var_(Y, D, p); P <- 10 * effet(reponses(k$A, 8), recursif(k$V, 1:3), 1); sortir(paste0("retards_", p), c(monnaie_4 = P[5, 2], monnaie_8 = P[9, 2])) }
Z <- cbind(D[3:n, ], Y[2:(n - 1), ], Y[1:(n - 2), ]); b <- unname(coef(lm(Y[3:n, 1] ~ 0 + Z[, c(1:4, 5, 8)]))); G <- unname(coef(lm(Y[3:n, 2:3] ~ 0 + cbind(Y[3:n, 1], Z))))      # le pétrole n'écoute que lui-même
L <- lapply(1:2, function(r) { M <- matrix(0, 3, 3); M[1, 1] <- b[4 + r]; M[2:3, ] <- t(G[3 * r + 3:5, ]) + outer(G[1, ], M[1, ]); M })
E <- diag(3); E[2:3, 1] <- G[1, ]; P <- 10 * effet(reponses(L, 8), E, 1); sortir("exogene", c(monnaie_0 = P[1, 2], monnaie_1 = P[2, 2], monnaie_4 = P[5, 2], monnaie_8 = P[9, 2], prix_8 = P[9, 3]))

resume <- function(m) { R <- reponses(m$A, 8); B <- recursif(m$V, 1:3); P <- 10 * effet(R, B, 1); c(P[c(1, 2, 5, 9), 2], P[c(1, 2, 5, 9), 3], effet(R, B, 2)[c(1, 5, 9), 3], t(parts(fois(R[1:8], B)))) }      # les nombres du tableau : effets cumulés et parts à deux ans
r <- resume(m); T <- n - 2; cles <- c(paste0("petrole_", rep(c("monnaie", "prix"), each = 4), "_", c(0, 1, 4, 8)), paste0("monnaie_prix_", c(0, 4, 8)), paste0("part_", rep(nom, each = 3), "_", nom))
H <- replicate(999, {                                                # 999 histoires fabriquées avec les surprises observées
  e <- m$U[1 + floor(T * replicate(T, u01())), ]; W <- rbind(Y[1:2, ], matrix(0, T, 3))
  for (s in 3:n) W[s, ] <- drop(c(D[s, ], W[s - 1, ], W[s - 2, ]) %*% m$B) + e[s - 2, ]
  resume(var_(W, D, 2))
}); H <- apply(H, 1, sort)
for (j in seq_along(cles)) sortir(paste0("effet_", cles[j]), c(estime = r[j], bas = H[25, j], haut = H[975, j]))

e <- m$U %*% t(solve(B)); R <- fois(reponses(m$A, T), B); C <- array(0, c(T, 3, 3))      # l'histoire, choc par choc (3.8) : date, série, choc
for (t in 1:T) for (h in 0:(t - 1)) C[t, , ] <- C[t, , ] + R[[h + 1]] * rep(e[t - h, ], each = 3)
base <- Y[3:n, 2] - rowSums(C[, 2, ]); lieu <- list(crise_2008 = 25:29, chute_2014 = 48:54, covid_2020 = 70:73, hausse_2021 = 74:81)      # sans aucun choc
for (a in names(lieu)) { i <- lieu[[a]]; sortir(paste0("histoire_", a), c(pire = min(e[i, 1]), brent = sum(Y[i + 2, 1]), monnaie = sum(Y[i + 2, 2]), base = sum(base[i]), choc_petrole = sum(C[i, 2, 1]), choc_monnaie = sum(C[i, 2, 2]), choc_prix = sum(C[i, 2, 3]))) }

for (n_ in c(91, 400)) {                                             # l'effet vrai du choc 1 sur la série 2 vaut 0,5 : qui le retrouve ?
  S <- replicate(1000, {
    v <- matrix(normales(3 * (n_ + 50)), ncol = 3, byrow = TRUE); u <- v[, 1:2] %*% t(W); X <- matrix(0, n_ + 50, 2); for (t in 2:(n_ + 50)) X[t, ] <- drop(A %*% X[t - 1, ]) + u[t, ]
    k <- var_(X[-(1:50), ], matrix(1, n_, 1), 1); s <- (v[, 1] + v[, 3])[-(1:51)]; L <- longterme(k$V, k$A); a <- drop((s - mean(s)) %*% k$U); c(k$V[2, 1] / k$V[1, 1], L[2, 1] / L[1, 1], a[2] / a[1])      # (3.11) : s est l'instrument
  }); S <- apply(S, 1, sort)
  for (j in 1:3) sortir(paste0("simulation_", n_, "_", c("recursif", "long", "instrument")[j]), c(mediane = (S[500, j] + S[501, j]) / 2, bas = S[25, j], haut = S[975, j]))
}
