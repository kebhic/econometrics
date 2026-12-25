# Moindres carrés empilés, équations (2.1) à (2.10) : capital et production par travailleur, 143 pays, 1990 à 2019, R de base
ecarts <- function(Y) Y - rowMeans(Y)                                # écarts à la moyenne de l'individu
part_inter <- function(Y) mean((rowMeans(Y) - mean(Y))^2) / mean((Y - mean(Y))^2)                       # part de la variance entre les individus (chapitre 1)
rho <- function(E) { N <- nrow(E); T <- ncol(E); a <- rowMeans(E); B <- T * sum((a - mean(a))^2) / (N - 1); W <- sum(ecarts(E)^2) / (N * (T - 1)); (B - W) / (B + (T - 1) * W) }   # corrélation entre deux dates d'un même individu
empiler <- function(Y, X) {                                          # Y : N x T ; X : liste de tableaux N x T ; une seule régression sur les NT lignes (2.2)
  N <- nrow(Y); T <- ncol(Y); n <- N * T; Z <- cbind(1, sapply(X, c)); p <- ncol(Z); A <- solve(crossprod(Z)); b <- drop(A %*% crossprod(Z, c(Y))); e <- c(Y) - drop(Z %*% b)
  V <- A * sum(e^2) / (n - p); S <- rowsum(Z * e, rep(1:N, T)); G <- N / (N - 1) * (n - 1) / (n - p) * A %*% crossprod(S) %*% A                                                # formule classique (2.4), puis par grappes (2.8)
  list(b = unname(b), s = unname(sqrt(diag(V))), g = unname(sqrt(diag(G))), e = matrix(e, N, T))
}
h0 <- 20270202; u <- function() { h0 <<- (h0 * 1664525 + 1013904223) %% 4294967296; (h0 + 0.5) / 4294967296 }
normales <- function(n) { e <- numeric(n); for (i in 1:n) { a <- u(); e[i] <- sqrt(-2 * log(a)) * cos(2 * pi * u()) }; e }
R <- list(); X <- cbind(1:3, 1:3); Y <- cbind(c(1, 5, 3), c(1, 5, 3)); m <- empiler(Y, list(X)); R$main <- c(b = m$b[2], classique = m$s[2], une_ligne = empiler(Y[, 1, drop = FALSE], list(X[, 1, drop = FALSE]))$s[2], grappes = m$g[2])   # calcul à la main : trois pays, deux années identiques
d <- read.csv("../donnees/panel.csv"); codes <- unique(d$code); tab <- function(v) matrix(v, 144, 30, byrow = TRUE)
y <- tab(log(d$pib_vol / d$emploi)); k <- tab(log(d$capital_vol / d$emploi)); h <- tab(log(d$capital_humain))
m <- empiler(y, list(k, h)); R$avec_ven <- c(b = m$b[2], grappes = m$g[2], b_h = m$b[3], classique_h = m$s[3], grappes_h = m$g[3])                    # avec le Venezuela, dont la production est mal mesurée
g <- codes != "VEN"; codes <- codes[g]; y <- y[g, ]; k <- k[g, ]; h <- h[g, ]; N <- 143; T <- 30; annees <- lapply(2:T, function(t) (col(y) == t) * 1); M <- list(simple = list(k), humain = list(k, h), annees = c(list(k), annees))
for (nom in names(M)) {
  m <- empiler(y, M[[nom]]); R[[nom]] <- c(b = m$b[2], classique = m$s[2], grappes = m$g[2], R2 = 1 - sum(m$e^2) / sum((y - mean(y))^2), rho = rho(m$e))
  if (nom == "humain") R[[nom]] <- c(R[[nom]], b_h = m$b[3], classique_h = m$s[3], grappes_h = m$g[3])
  if (nom == "simple") {                                             # facteur prévu (2.7), test de Breusch et Pagan (2.9), effets moyens par pays
    E <- m$e; t <- part_inter(k); R$facteur <- c(theta = t, prevu = sqrt(1 + (T * t - 1) * rho(E)), observe = m$g[2] / m$s[2]); R$LM <- c(LM = N * T / (2 * (T - 1)) * (sum(rowSums(E)^2) / sum(E^2) - 1)^2)
  }
}
a <- rowMeans(E); c0 <- c("DZA", "EGY", "TTO", "FRA", "UKR", "TJK"); R$effets <- c(setNames(a[match(c0, codes)], c0), sd = sqrt(mean((a - mean(a))^2)), corr_29 = cor(E[, 1], E[, 30]))
for (t in c(1, 30)) { m <- empiler(y[, t, drop = FALSE], list(k[, t, drop = FALSE])); R[[paste0("a", 1989 + t)]] <- c(b = m$b[2], se = m$s[2]) }                                # une seule année
m <- empiler(cbind(rowMeans(y)), list(cbind(rowMeans(k)))); R$inter <- c(b = m$b[2], se = m$s[2]); R$intra <- c(b = sum(ecarts(k) * ecarts(y)) / sum(ecarts(k)^2))
th <- ro <- 0.8; P <- list(libre = c(50, 10, 0), lie = c(50, 10, 0.5), peu = c(10, 10, 0))                                                 # vraie pente nulle ; effet individuel sans lien, puis lié à x (2.3) ; 1 000 panels
for (nom in names(P)) {
  N <- P[[nom]][1]; T <- P[[nom]][2]; r <- P[[nom]][3]
  D <- t(replicate(1000, { a <- normales(N); w <- normales(N); X <- sqrt(th) * a + sqrt(1 - th) * matrix(normales(N * T), N, T, byrow = TRUE); m <- empiler(sqrt(ro) * (r * a + sqrt(1 - r^2) * w) + sqrt(1 - ro) * matrix(normales(N * T), N, T, byrow = TRUE), list(X)); c(m$b[2], m$s[2], m$g[2]) }))
  R[[paste0("sim_", nom)]] <- c(b = mean(D[, 1]), sd = sd(D[, 1]), classique = mean(D[, 2]), grappes = mean(D[, 3]), rejet = mean(abs(D[, 1] / D[, 2]) > 1.96), rejet_g = mean(abs(D[, 1] / D[, 3]) > if (N == 50) 2.0096 else 2.2622))
}
for (k in names(R)) cat(sprintf("%-24s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
