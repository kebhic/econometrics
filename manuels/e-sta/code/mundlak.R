# Test de Hausman et approche de Mundlak, équations (5.1) à (5.10) : production, capital et éducation, 143 pays, 1990 à 2019, R de base
moyenne <- function(Z) matrix(rowMeans(Z), nrow(Z), ncol(Z))         # moyenne de l'individu, répétée à chaque date
mco <- function(Z, y) { A <- solve(crossprod(Z)); b <- drop(A %*% crossprod(Z, y)); list(b = unname(b), e = y - drop(Z %*% b), A = A) }                                # moindres carrés
variances <- function(Y, X, F = list()) {                            # variances intra et inter (4.8) ; X : variables qui bougent, F : variables fixes dans le temps
  N <- nrow(Y); T <- ncol(Y); w <- mco(sapply(X, function(x) c(x - moyenne(x))), c(Y - moyenne(Y))); su <- sum(w$e^2) / (N * (T - 1) - length(X)); V <- c(X, F); m <- mco(cbind(1, sapply(V, rowMeans)), rowMeans(Y))
  list(su = su, s1 = max(T * sum(m$e^2) / (N - length(V) - 1), su), bw = w$b, bb = m$b)
}
aleatoire <- function(Y, X, F, su, s1) {                             # effets aléatoires (4.6), variances données ; matrices de variance classique et par grappes
  N <- nrow(Y); T <- ncol(Y); lam <- 1 - sqrt(su / s1); q <- function(Z) c(Z - lam * rowMeans(Z)); Z <- cbind(q(matrix(1, N, T)), sapply(c(X, F), q)); r <- mco(Z, q(Y)); n <- nrow(Z); p <- ncol(Z)
  S <- rowsum(Z * r$e, rep(1:N, T)); list(b = r$b, V = unname(su * r$A), G = unname(N / (N - 1) * (n - 1) / (n - p) * r$A %*% crossprod(S) %*% r$A))
}
mundlak <- function(Y, X, F = list()) {                              # on ajoute les moyennes de X (5.6) ; H : Hausman classique (5.4), W : version par grappes (5.9)
  q <- length(X); v <- variances(Y, X, F); r <- aleatoire(Y, c(X, lapply(X, moyenne)), F, v$su, v$s1); j <- (2 + q):(1 + 2 * q); p <- r$b[j]; g <- sqrt(diag(r$G)); z <- seq_along(F) + 1 + 2 * q
  list(b = r$b[2:(1 + q)], pi = p, g_pi = g[j], z = r$b[z], g_z = g[z], H = drop(p %*% solve(r$V[j, j], p)), W = drop(p %*% solve(r$G[j, j], p)))
}
h0 <- 20270205; u <- function() { h0 <<- (h0 * 1664525 + 1013904223) %% 4294967296; (h0 + 0.5) / 4294967296 }
normales <- function(n) { e <- numeric(n); for (i in 1:n) { a <- u(); e[i] <- sqrt(-2 * log(a)) * cos(2 * pi * u()) }; e }
R <- list(); X <- rbind(c(1, 3), c(3, 5), c(5, 7)); Y <- rbind(c(3, 7), c(5, 5), c(7, 9)); v <- variances(Y, list(X)); a <- aleatoire(Y, list(X), list(), v$su, v$s1); m <- mundlak(Y, list(X))        # calcul à la main : trois individus, deux dates
Sw <- sum((X - moyenne(X))^2); Sb <- 2 * sum((rowMeans(X) - 4)^2); R$main <- c(H = (v$bw - a$b[2])^2 / (v$su / Sw - a$V[2, 2]), H2 = (v$bw - v$bb[2])^2 / (v$su / Sw + v$s1 / Sb), H3 = m$H, b = m$b, pi = m$pi)
d <- read.csv("../donnees/panel.csv"); pays <- read.csv("../donnees/pays.csv"); codes <- unique(d$code); tab <- function(v) matrix(v, 144, 30, byrow = TRUE); g <- codes != "VEN"                    # sans le Venezuela (chapitre 2)
y <- tab(log(d$pib_vol / d$emploi))[g, ]; k <- tab(log(d$capital_vol / d$emploi))[g, ]; h <- tab(log(d$capital_humain))[g, ]; af <- matrix((pays$continent[match(codes[g], pays$code)] == "Afrique") * 1, 143, 30); p <- tab(log(d$population)); r <- tab(log(d$pib / d$population))
sans <- function(Z) sweep(Z, 2, colMeans(Z))                         # retire ce qui est commun à l'année
cas <- list(k = list(identity, 30, y, list(k), list()), k_an = list(sans, 30, y, list(k), list()), kh_an = list(sans, 30, y, list(k, h), list()), afrique = list(identity, 30, y, list(k), list(af)), afrique_an = list(sans, 30, y, list(k), list(af)), T2 = list(identity, 2, y, list(k), list()), T5_an = list(sans, 5, y, list(k), list()), population = list(identity, 30, r, list(p), list()), prix = list(identity, 30, tab(log(d$prix)), list(r), list()))
for (nom in names(cas)) {
  s <- cas[[nom]]; f <- function(Z) s[[1]](Z[, 1:s[[2]]]); m <- mundlak(f(s[[3]]), lapply(s[[4]], f), lapply(s[[5]], f)); R[[nom]] <- c(b = m$b[1], pi = m$pi[1], g_pi = m$g_pi[1], H = m$H, W = m$W)
  if (nom == "kh_an") R[[nom]] <- c(R[[nom]], b_h = m$b[2], pi_h = m$pi[2], g_pi_h = m$g_pi[2])
  if (length(s[[5]])) R[[nom]] <- c(R[[nom]], z = m$z, g_z = m$g_z)
}
persistant <- function(N, T, phi) { Z <- matrix(normales(N * T), N, T, byrow = TRUE); for (t in 2:T) Z[, t] <- phi * Z[, t - 1] + sqrt(1 - phi^2) * Z[, t]; Z }          # N séries de T dates, variance 1, chacune liée à la date précédente par phi
panel <- function(N, T, c0, phi) { z <- normales(N); a <- c0 * z + sqrt(1 - c0^2) * normales(N); X <- sqrt(0.8) * z + sqrt(0.2) * persistant(N, T, phi); list(Y = a + persistant(N, T, phi), X = X) }   # x : 80 % de variance entre individus ; c0 : lien entre l'effet et x ; vraie pente nulle
for (s in list(list("simple", 50, 10, 0, 0), list("persistant", 50, 10, 0, 0.8), list("faible", 50, 3, 0.2, 0), list("fort", 50, 3, 0.5, 0))) {                          # 1 000 panels par cas
  D <- t(replicate(1000, { P <- panel(s[[2]], s[[3]], s[[4]], s[[5]]); X <- P$X; v <- variances(P$Y, list(X)); a <- aleatoire(P$Y, list(X), list(), v$su, v$s1); m <- mundlak(P$Y, list(X)); rejet <- m$H > 3.8415
    ta <- abs(a$b[2] / sqrt(a$V[2, 2])) > 1.96; tf <- abs(v$bw) / sqrt(v$su / sum((X - moyenne(X))^2)) > 1.96; c(rejet, m$W > 4.0384, ta, tf, if (rejet) tf else ta) }))        # seuils : khi-deux à 1 degré, puis Fisher (1, 49)
  R[[paste0("sim_", s[[1]])]] <- setNames(colMeans(D), c("H", "W", "alea", "fixe", "deux_etapes"))
}
for (k in names(R)) cat(sprintf("%-24s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
