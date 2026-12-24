# Structure d'un panel, équations (1.1) à (1.10) : variance entre pays, entre années, et le reste ; 144 pays, 1990 à 2019, R de base
parts <- function(Y) {                                               # Y : une ligne par individu, une colonne par date ; parts de la variance (1.2) et (1.3)
  m <- mean(Y); a <- rowMeans(Y); b <- colMeans(Y); v <- mean((Y - m)^2); c(v, mean((a - m)^2) / v, mean((b - m)^2) / v, mean((Y - outer(a, b, "+") + m)^2) / v)
}
ecarts <- function(Y, deux = FALSE) { W <- Y - rowMeans(Y); if (deux) sweep(W, 2, colMeans(W)) else W }                                                                    # écarts à la moyenne de l'individu, et de la date (1.4)
pente <- function(A, B) sum((A - mean(A)) * (B - mean(B))) / sum((A - mean(A))^2)
pentes <- function(X, Y) c(total = pente(X, Y), inter = pente(rowMeans(X), rowMeans(Y)), intra = pente(ecarts(X), ecarts(Y)), poids = parts(X)[2])                         # pentes totale, inter et intra ; poids de l'inter (1.5) et (1.6)
deux <- function(X, Y) pente(ecarts(X, TRUE), ecarts(Y, TRUE))       # pente sans les pays ni les années
composantes <- function(Y) {                                         # corrélation dans un même individu (1.8), statistique F (1.9), observations utiles (1.10)
  N <- nrow(Y); T <- ncol(Y); a <- rowMeans(Y); B <- T * sum((a - mean(a))^2) / (N - 1); W <- sum(ecarts(Y)^2) / (N * (T - 1)); s <- (B - W) / T; r <- s / (s + W); c(r, B / W, N * T / (1 + (T - 1) * r))
}
h0 <- 20270201; u <- function() { h0 <<- (h0 * 1664525 + 1013904223) %% 4294967296; (h0 + 0.5) / 4294967296 }
normales <- function(n) { e <- numeric(n); for (i in 1:n) { a <- u(); e[i] <- sqrt(-2 * log(a)) * cos(2 * pi * u()) }; e }
R <- list(); X <- rbind(1:3, 5:7); Y <- rbind(6:4, 10:8); q <- parts(Y); R$main <- c(variance = q[1], part = q[2], pentes(X, Y))                                           # calcul à la main : deux pays, trois dates
d <- read.csv("../donnees/panel.csv"); codes <- unique(d$code); tab <- function(v) matrix(v, 144, 30, byrow = TRUE)
revenu <- tab(log(1000 * d$pib / d$population)); population <- tab(log(d$population)); prix <- tab(log(d$prix)); S <- list(revenu = revenu, invest = tab(d$invest), prix = prix)
for (nom in names(S)) { p <- parts(S[[nom]]); k <- composantes(S[[nom]]); R[[nom]] <- c(sd = sqrt(p[1]), inter = p[2], annee = p[3], reste = p[4], rho = k[1], F = k[2], utiles = k[3]) }
w <- tab(d$population); w <- w / sum(w); m <- sum(w * revenu); a <- rowSums(w * revenu) / rowSums(w); R$habitants <- c(inter = sum(rowSums(w) * (a - m)^2) / sum(w * (revenu - m)^2))  # chaque habitant compte autant
R$pente_population <- c(pentes(population, revenu), deux = deux(population, revenu)); R$pente_prix <- c(pentes(revenu, prix), deux = deux(revenu, prix))                    # le signe dépend de la comparaison
k <- codes != "VEN"; R$sans_ven <- c(pentes(revenu[k, ], prix[k, ]), deux = deux(revenu[k, ], prix[k, ]))
r <- revenu[codes == "DZA", ]; R$algerie <- c(debut = exp(r[1]), fin = exp(r[30]), moyenne = exp(mean(r)), rang = 1 + sum(rowMeans(revenu) > mean(r) + 1e-9), sd = sqrt(mean((r - mean(r))^2)))
R$ecart <- sapply(c(a1990 = 1, a1995 = 6, a2000 = 11, a2005 = 16, a2010 = 21, a2015 = 26, a2019 = 30), function(t) sqrt(mean((revenu[, t] - mean(revenu[, t]))^2)))        # les pays se rapprochent-ils ?
for (T in c(2, 5, 30)) {                                             # sans aucun effet individuel, l'inter n'est pas nul (1.7) : 2 000 panels de 50 individus
  a <- replicate(2000, { Z <- matrix(normales(50 * T), 50, T, byrow = TRUE); c(parts(Z)[2], composantes(Z)[1]) }); R[[paste0("hasard", T)]] <- c(inter = mean(a[1, ]), theorie = 49 / (50 * T - 1), rho = mean(a[2, ]))
}
for (k in names(R)) cat(sprintf("%-24s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
