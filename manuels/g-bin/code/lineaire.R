# Modèle de probabilité linéaire, équations (1.1) à (1.9) : pentes, écarts-types robustes, prévisions hors de [0 ; 1], simulations, R de base
mpl <- function(y, X) {                                              # coefficients, écarts-types classiques puis robustes (1.5), probabilités estimées
  n <- nrow(X); k <- ncol(X); A <- solve(crossprod(X)); b <- drop(A %*% crossprod(X, y)); p <- drop(X %*% b); e <- y - p
  list(b = b, c = sqrt(sum(e^2) / (n - k) * diag(A)), r = sqrt(n / (n - k) * diag(A %*% crossprod(X * e) %*% A)), p = p)
}
R <- list(); x <- rep(0:1, c(20, 10)); y <- rep(c(1, 0, 1, 0), c(16, 4, 5, 5)); m <- mpl(y, cbind(1, x)); q <- mpl(c(0, 0, 1, 1), cbind(1, 0:3))                 # calcul à la main : vingt femmes sans jeune enfant, dix avec, puis quatre points
R$main <- c(constante = m$b[[1]], pente = m$b[[2]], classique = m$c[[2]], robuste = m$r[[2]], constante_4 = q$b[1], pente_4 = q$b[2], premiere = q$p[1], derniere = q$p[4])

d <- read.csv("../donnees/activite.csv"); y <- d$activite            # activité de 753 femmes mariées, 1975
R$enfants <- setNames(sapply(0:3, function(j) mean(y[d$jeunes_enfants == j])), paste0("part_", 0:3))
X <- as.matrix(cbind(constante = 1, d[, -1], experience2 = d$experience^2)); m <- mpl(y, X); p <- m$p; R$pente <- setNames(m$b, colnames(X)); R$robuste <- setNames(m$r, colnames(X))
R$activite <- c(moyenne = mean(y), classique_jeunes_enfants = m$c[[2]], R2 = 1 - sum((y - p)^2) / sum((y - mean(y))^2), sous_zero = sum(p < 0), sur_un = sum(p > 1), minimum = min(p), maximum = max(p), bien_classees = mean((p > 0.5) == (y == 1)), sommet = -m$b[[6]] / (2 * m$b[[8]]))

d <- read.csv("../donnees/credit.csv"); y <- d$refus; x <- d$charges; m <- mpl(y, cbind(1, x)); p <- m$p                                                         # 2 380 demandes de crédit, Boston, 1990
R$credit <- c(moyenne = mean(y), constante = m$b[[1]], pente = m$b[[2]], classique = m$c[[2]], robuste = m$r[[2]], sous_zero = sum(p < 0), sur_un = sum(p > 1), prevue_max = max(p), pente_sans_5 = mpl(y[x <= 1], cbind(1, x[x <= 1]))$b[2], n_sup_1 = sum(x > 1))
bornes <- c(0, 0.2, 0.3, 0.4, 0.5, 9)                                # part observée et part prévue, par tranche de charges
for (j in 1:5) { g <- x >= bornes[j] & x < bornes[j + 1]; R$credit[paste0(c("observee_", "prevue_"), j)] <- c(mean(y[g]), mean(p[g])) }

h0 <- 20270301; u <- function() { h0 <<- (h0 * 1664525 + 1013904223) %% 4294967296; (h0 + 0.5) / 4294967296 }
tirage <- function(n, loi) { e <- numeric(n); for (i in 1:n) { a <- u(); e[i] <- if (loi == "normale") sqrt(-2 * log(a)) * cos(2 * pi * u()) else -log(a) - 1 }; e }   # normale centrée réduite, ou exponentielle moins un : même moyenne, même variance
for (s in list(list("normale_milieu", "normale", 0), list("normale_rare", "normale", -3.5), list("asymetrique_milieu", "asymetrique", -1), list("asymetrique_rare", "asymetrique", -3.5))) {
  P <- function(x) 1 / (1 + exp(-s[[3]] - x)); if (s[[2]] == "normale") { z <- (0:1599 + 0.5) / 100 - 8; w <- 0.01 * dnorm(z) } else { z <- (0:3999 + 0.5) / 100 - 1; w <- 0.01 * exp(-z - 1) }  # points et poids pour calculer une moyenne exacte
  D <- replicate(500, { x <- tirage(500, s[[2]]); t <- numeric(500); for (i in 1:500) t[i] <- u(); m <- mpl((t < P(x)) * 1, cbind(1, x)); c(m$b[[2]], m$c[[2]], m$r[[2]], mean(m$p < 0 | m$p > 1)) })   # vraie probabilité : courbe en S ; 500 échantillons de 500 personnes
  R[[s[[1]]]] <- c(part = sum(w * P(z)), effet_moyen = sum(w * P(z) * (1 - P(z))), pente = mean(D[1, ]), hors = mean(D[4, ]), classique = mean(D[2, ]) / sd(D[1, ]), robuste = mean(D[3, ]) / sd(D[1, ]))
}
for (k in names(R)) cat(sprintf("%-34s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
