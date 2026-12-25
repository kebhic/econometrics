# Inférence en panel, équations (6.1) à (6.9) : grappes par individu, par date, à deux dimensions, Driscoll et Kraay, placebos, R de base
intra <- function(Z) Z - rowMeans(Z)                                 # retire la moyenne de l'individu
double <- function(Z) { Z <- intra(Z); sweep(Z, 2, colMeans(Z)) }    # retire aussi la moyenne de la date
ecarts_types <- function(Y, X, ddl) {                                # Y et X déjà transformés ; une variable ; ddl : degrés de liberté de la formule classique
  N <- nrow(Y); T <- ncol(Y); S <- sum(X^2); b <- sum(X * Y) / S; e <- Y - b * X; s <- X * e; q <- colSums(s); L <- floor(4 * (T / 100)^(2 / 9))
  V0 <- sum(s^2); VI <- N / (N - 1) * sum(rowSums(s)^2); VT <- T / (T - 1) * sum(q^2); V2 <- max(VI + VT - V0, VI, VT)                                                  # (6.2), (6.3), (6.4)
  VK <- sum(q^2) + 2 * sum(sapply(1:L, function(l) (1 - l / (L + 1)) * sum(q[(l + 1):T] * q[1:(T - l)])))                                                               # (6.6)
  list(m = c(b = b, classique = sqrt(sum(e^2) / ddl / S), pays = sqrt(VI) / S, annee = sqrt(VT) / S, deux = sqrt(V2) / S, DK = sqrt(max(VK, 0)) / S), e = e)
}
dependance <- function(E) { N <- nrow(E); C <- cor(t(E)); r <- mean(C[upper.tri(C)]); c(rho = r, CD = sqrt(ncol(E) * N * (N - 1) / 2) * r) }                             # corrélation moyenne des résidus entre deux individus, et test CD (6.7)
h0 <- 20270206; u <- function() { h0 <<- (h0 * 1664525 + 1013904223) %% 4294967296; (h0 + 0.5) / 4294967296 }
normales <- function(n) { e <- numeric(n); for (i in 1:n) { a <- u(); e[i] <- sqrt(-2 * log(a)) * cos(2 * pi * u()) }; e }
series <- function(n, T, phi) { Z <- matrix(normales(n * T), n, T, byrow = TRUE); for (t in 2:T) Z[, t] <- phi * Z[, t - 1] + sqrt(1 - phi^2) * Z[, t]; Z }              # n séries de T dates, variance 1, liées à la date précédente par phi
R <- list(); X <- matrix(1:3, 3, 3, byrow = TRUE); Y <- rbind(c(6, 13, 11), c(1, 8, 6), c(17, 24, 19)); a <- ecarts_types(intra(Y), intra(X), 5); s <- intra(X) * a$e       # calcul à la main : trois pays, trois années, même x pour tous
v <- colMeans(Y); c0 <- c(-1, 0, 1); b <- sum(c0 * v) / 2; r <- v - mean(v) - b * c0; R$main <- c(a$m[1:5], croise = sqrt(9 + 75 - sum(s^2)) / 6, b_moyennes = b, se_moyennes = sqrt(sum(r^2) / 2))
d <- read.csv("../donnees/panel.csv"); tab <- function(v) matrix(v, 144, 30, byrow = TRUE); g <- unique(d$code) != "VEN"                                                  # sans le Venezuela (chapitre 2)
y <- tab(log(d$pib_vol / d$emploi))[g, ]; k <- tab(log(d$capital_vol / d$emploi))[g, ]; N <- 143; T <- 30; dy <- y[, -1] - y[, -T]; dk <- k[, -1] - k[, -T]
for (nom in c("niveau", "croissance")) {
  A <- if (nom == "niveau") list(y, k) else list(dy, dk); n <- ncol(A[[1]]); m <- ecarts_types(double(A[[1]]), double(A[[2]]), (N - 1) * (n - 1) - 1)
  R[[nom]] <- c(m$m, r1 = cor(c(m$e[, -1]), c(m$e[, -n])), dependance(ecarts_types(intra(A[[1]]), intra(A[[2]]), 1)$e))                                                  # r1 : corrélation des résidus d'une année à la suivante
}
X <- matrix(0, N, 29); X[, 19] <- 1; m <- colMeans(dy); ecart <- (m - mean(m)) * 29 / 28; plus <- abs(ecart) >= abs(ecart[19]) - 1e-12                                     # indicatrice de 2009, puis écart de chaque année aux autres (6.9)
R$crise <- c(ecarts_types(intra(dy), intra(X), N * 28 - 1)$m, annees = sum(plus), p = mean(plus)); cles <- c("classique", "pays", "annee", "deux", "DK")
for (nom in c("niveau", "croissance")) for (suf in c("bruit", "lente")) {                                                                                                  # 1 000 variables tirées au hasard, les mêmes pour tous les pays : aucune n'a de vrai effet
  Y <- intra(if (nom == "niveau") y else dy); T <- ncol(Y); phi <- if (suf == "bruit") 0 else 0.8
  D <- replicate(1000, { m <- ecarts_types(Y, intra(matrix(series(1, T, phi), N, T, byrow = TRUE)), N * (T - 1) - 1)$m; abs(m["b"]) > c(1.96, 1.977, 2.045, 2.045, 2.045) * m[cles] })
  R[[paste0("placebo_", nom, "_", suf)]] <- setNames(rowMeans(D), cles)
}
morceau <- function(N, T, phi, c0) { P <- series(N, T, phi); sqrt(1 - c0) * P + sqrt(c0) * matrix(normales(T), N, T, byrow = TRUE) }                                       # partie propre, persistante (phi), et choc commun de variance c0
for (s in list(list("lent", 40, 20, 0.8, 0, 2.0227, 2.0930), list("commun", 40, 20, 0, 0.3, 2.0227, 2.0930), list("les_deux", 40, 20, 0.8, 0.3, 2.0227, 2.0930), list("petit", 10, 10, 0.8, 0.3, 2.2622, 2.2622))) {
  N <- s[[2]]; T <- s[[3]]; z <- c(1.96, s[[6]], s[[7]], max(s[[6]], s[[7]]), s[[7]])                                                                                       # 1 000 panels par cas, vraie pente nulle ; seuils de Student à N - 1, T - 1 et min(N, T) - 1 degrés de liberté (6.5)
  D <- replicate(1000, { X <- morceau(N, T, s[[4]], s[[5]]); U <- morceau(N, T, s[[4]], s[[5]]); m <- ecarts_types(intra(U), intra(X), N * (T - 1) - 1)$m; abs(m["b"]) > z * m[cles] })
  R[[paste0("sim_", s[[1]])]] <- setNames(rowMeans(D), cles)
}
for (k in names(R)) cat(sprintf("%-28s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
