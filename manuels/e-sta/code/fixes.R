# Effets fixes, équations (3.1) à (3.12) : capital, éducation et production par travailleur, 143 pays, 1990 à 2019, R de base
intra <- function(Y) Y - rowMeans(Y)                                 # écarts à la moyenne de l'individu (3.2)
double <- function(Y) { Z <- intra(Y); sweep(Z, 2, colMeans(Z)) }    # écarts aux moyennes de l'individu et de la date, panel équilibré (3.10)
centrer <- function(Y) Y - mean(Y)                                   # écart à la moyenne générale : régression empilée
diffe <- function(Y) Y[, -1] - Y[, -ncol(Y)]                         # premières différences (3.9)
estimer <- function(Y, X, f, ddl) {                                  # moindres carrés sur les variables transformées par f (3.4) ; ddl : degrés de liberté (3.6)
  Y <- f(Y); N <- nrow(Y); n <- length(Y); Z <- sapply(X, function(x) c(f(x))); p <- ncol(Z); A <- solve(crossprod(Z)); b <- drop(A %*% crossprod(Z, c(Y))); e <- c(Y) - drop(Z %*% b)
  S <- rowsum(Z * e, rep(1:N, ncol(Y))); G <- N / (N - 1) * (n - 1) / (n - p) * A %*% crossprod(S) %*% A                                                               # écarts-types par grappes (3.8)
  list(b = unname(b), s = unname(sqrt(diag(A) * sum(e^2) / ddl)), g = unname(sqrt(diag(G))), q = sum(e^2))
}
h0 <- 20270203; u <- function() { h0 <<- (h0 * 1664525 + 1013904223) %% 4294967296; (h0 + 0.5) / 4294967296 }
normales <- function(n) { e <- numeric(n); for (i in 1:n) { a <- u(); e[i] <- sqrt(-2 * log(a)) * cos(2 * pi * u()) }; e }
R <- list(); X <- rbind(1:3, 4:6); Y <- rbind(c(8, 10, 9), c(4, 6, 5)); m <- estimer(Y, list(X), intra, 3); m0 <- estimer(Y, list(X), centrer, 4); l <- unname(coef(lm(c(Y) ~ 0 + c(X) + factor(c(row(Y))))))      # calcul à la main : deux pays, trois années ; puis une indicatrice par pays (3.1)
R$main <- c(empile = m0$b, fixe = m$b, ecart_type = m$s, naif = estimer(Y, list(X), intra, 5)$s, F = (m0$q - m$q) / (m$q / 3), indicatrices = l[1], alpha_A = l[2], alpha_B = l[3])
d <- read.csv("../donnees/panel.csv"); codes <- unique(d$code); tab <- function(v) matrix(v, 144, 30, byrow = TRUE)
y <- tab(log(d$pib_vol / d$emploi)); k <- tab(log(d$capital_vol / d$emploi)); h <- tab(log(d$capital_humain))
R$avec_ven <- setNames(c(estimer(y, list(k, h), intra, 1)$b, estimer(y, list(k, h), double, 1)$b), c("fixe_k", "fixe_h", "double_k", "double_h"))                      # avec le Venezuela, écarté ensuite (chapitre 2)
g <- codes != "VEN"; codes <- codes[g]; y <- y[g, ]; k <- k[g, ]; h <- h[g, ]; N <- 143; T <- 30; M <- list(empile = list(centrer, N * T - 1), fixe = list(intra, N * (T - 1)), double = list(double, (N - 1) * (T - 1)), differences = list(diffe, N * (T - 1)))
for (nom in names(M)) {
  f <- M[[nom]][[1]]; ddl <- M[[nom]][[2]]; m <- estimer(y, list(k), f, ddl - 1); R[[nom]] <- c(b = m$b, classique = m$s, grappes = m$g); m2 <- estimer(y, list(k, h), f, ddl - 2); R[[paste0(nom, "_h")]] <- c(b_k = m2$b[1], g_k = m2$g[1], b_h = m2$b[2], g_h = m2$g[2])
  if (nom == "empile") q0 <- m$q
  if (nom == "fixe") R$F <- c(F = ((q0 - m$q) / (N - 1)) / (m$q / (N * (T - 1) - 1)), R2_intra = 1 - m$q / sum(intra(y)^2), part_k = sum(intra(k)^2) / sum(centrer(k)^2), part_k_double = sum(double(k)^2) / sum(centrer(k)^2))
}
a <- rowMeans(y) - R$fixe[["b"]] * rowMeans(k); R$alpha <- c(corr = cor(a, rowMeans(k)), setNames((a - mean(a))[match(c("DZA", "EGY", "TJK"), codes)], c("DZA", "EGY", "TJK")))        # effets estimés (3.5)
K <- rowSums(intra(k)^2); p <- K / sum(K); bi <- rowSums(intra(k) * intra(y)) / K; R$poids <- c(setNames(p[match(c("MMR", "CHN", "DZA"), codes)], c("MMR", "CHN", "DZA")), premiers14 = sum(sort(p, decreasing = TRUE)[1:14]), somme = sum(p * bi), mediane = median(bi))   # moyenne pondérée des pentes (3.12)
g <- codes != "MMR"; R$sans_MMR <- c(fixe = estimer(y[g, ], list(k[g, ]), intra, 1)$b, double = estimer(y[g, ], list(k[g, ]), double, 1)$b)
N <- 50; T <- 5; ecran <- function() matrix(normales(N * T), N, T, byrow = TRUE)                                                                                      # 1 000 panels : 50 individus, 5 dates
D <- t(replicate(1000, { a <- normales(N); X <- a + ecran(); Y <- a + ecran(); m <- estimer(Y, list(X), intra, N * (T - 1) - 1); c(estimer(Y, list(X), centrer, 1)$b, m$b, m$s, m$g) }))   # effet individuel lié à x, vraie pente nulle
t <- abs(D[, 2]); R$sim_lie <- c(empile = mean(D[, 1]), fixe = mean(D[, 2]), rejet_naif = mean(t / (D[, 3] * sqrt((N * (T - 1) - 1) / (N * T - 1))) > 1.96), rejet = mean(t / D[, 3] > 1.972), rejet_g = mean(t / D[, 4] > 2.0096))
R$sim_retour <- c(fixe = mean(replicate(1000, { a <- normales(N); v <- matrix(normales(N * (T + 1)), N, T + 1, byrow = TRUE); X <- a + v[, 1:T] + ecran(); estimer(a + v[, -1], list(X), intra, 1)$b })))   # x réagit au passé de y : vraie pente nulle
D <- t(replicate(1000, { X <- sqrt(0.9) * normales(N) + sqrt(0.1) * ecran(); Y <- X + 0.5 * ecran(); X <- X + sqrt(0.05) * ecran(); c(estimer(Y, list(X), centrer, 1)$b, estimer(Y, list(X), intra, 1)$b) }))   # x mal mesurée (3.11) : vraie pente 1
R$sim_mesure <- c(empile = mean(D[, 1]), fixe = mean(D[, 2]))
for (k in names(R)) cat(sprintf("%-24s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
