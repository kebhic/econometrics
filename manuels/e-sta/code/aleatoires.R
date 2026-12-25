# Effets aléatoires, équations (4.1) à (4.12) : production, capital et éducation, 143 pays, 1990 à 2019, R de base
intra <- function(Z) Z - rowMeans(Z)                                 # écarts à la moyenne de l'individu
mco <- function(Z, y) { A <- solve(crossprod(Z)); b <- drop(A %*% crossprod(Z, y)); list(b = unname(b), e = y - drop(Z %*% b), A = A) }                                # moindres carrés
composantes <- function(Y, X, F = list()) {                          # variances estimées (4.8) ; X : variables qui bougent, F : variables fixes dans le temps
  N <- nrow(Y); T <- ncol(Y); w <- mco(sapply(X, function(x) c(intra(x))), c(intra(Y))); su <- sum(w$e^2) / (N * (T - 1) - length(X)); V <- c(X, F); m <- mco(cbind(1, sapply(V, rowMeans)), rowMeans(Y))
  list(su = su, s1 = max(T * sum(m$e^2) / (N - length(V) - 1), su), intra = w$b, inter = m$b)
}
aleatoire <- function(Y, X, F = list()) {                            # on retire une partie lambda de la moyenne (4.4), puis moindres carrés (4.6)
  N <- nrow(Y); T <- ncol(Y); m <- composantes(Y, X, F); lam <- 1 - sqrt(m$su / m$s1); q <- function(Z) c(Z - lam * rowMeans(Z)); Z <- cbind(q(matrix(1, N, T)), sapply(c(X, F), q)); r <- mco(Z, q(Y)); n <- nrow(Z); p <- ncol(Z)
  S <- rowsum(Z * r$e, rep(1:N, T)); G <- N / (N - 1) * (n - 1) / (n - p) * r$A %*% crossprod(S) %*% r$A; c(m, list(b = r$b, s = unname(sqrt(m$su * diag(r$A))), g = unname(sqrt(diag(G))), lam = lam, sa = (m$s1 - m$su) / T))
}
poids <- function(X, m) { B <- ncol(X) * sum((rowMeans(X) - mean(X))^2) * m$su / m$s1; B / (B + sum(intra(X)^2)) }                                                       # poids de la comparaison entre individus dans la pente (4.7)
h0 <- 20270204; u <- function() { h0 <<- (h0 * 1664525 + 1013904223) %% 4294967296; (h0 + 0.5) / 4294967296 }
normales <- function(n) { e <- numeric(n); for (i in 1:n) { a <- u(); e[i] <- sqrt(-2 * log(a)) * cos(2 * pi * u()) }; e }
R <- list(); X <- rbind(c(1, 3), c(3, 5), c(5, 7)); Y <- rbind(c(3, 7), c(5, 5), c(7, 9)); m <- aleatoire(Y, list(X)); a <- 2 * m$sa / m$s1 * (rowMeans(Y) - m$b[1] - m$b[2] * rowMeans(X))   # calcul à la main : trois individus, deux dates ; effets prédits (4.10)
R$main <- c(intra = m$intra, inter = m$inter[2], su = m$su, s1 = m$s1, sa = m$sa, lam = m$lam, b = m$b[2], se = m$s[2], poids = poids(X, m), mu = m$b[1], a_A = a[1], a_B = a[2], a_C = a[3])
d <- read.csv("../donnees/panel.csv"); pays <- read.csv("../donnees/pays.csv"); codes <- unique(d$code); tab <- function(v) matrix(v, 144, 30, byrow = TRUE); g <- codes != "VEN"                    # sans le Venezuela (chapitre 2)
y <- tab(log(d$pib_vol / d$emploi))[g, ]; k <- tab(log(d$capital_vol / d$emploi))[g, ]; h <- tab(log(d$capital_humain))[g, ]; af <- matrix((pays$continent[match(codes[g], pays$code)] == "Afrique") * 1, 143, 30)
sans <- function(Z) sweep(Z, 2, colMeans(Z)); M <- list(k = list(list(k), list()), kh = list(list(k, h), list()), afrique = list(list(k), list(af)))                    # sans : retire ce qui est commun à l'année
for (nom in names(M)) for (suf in c("", "_an")) {
  f <- if (suf == "") identity else sans; m <- aleatoire(f(y), lapply(M[[nom]][[1]], f), lapply(M[[nom]][[2]], f)); r <- c(lam = m$lam, b_k = m$b[2], g_k = m$g[2])
  if (nom == "k") r <- c(r, intra = m$intra, inter = m$inter[2], poids = poids(f(k), m), su = m$su, sa = m$sa, s_k = m$s[2])
  if (nom == "kh") r <- c(r, b_h = m$b[3], g_h = m$g[3], intra_h = m$intra[2], inter_h = m$inter[3])
  if (nom == "afrique") r <- c(r, b = m$b[3], g = m$g[3], inter = m$inter[3])
  R[[paste0(nom, suf)]] <- r
}
for (t in c(2, 5, 10)) { m <- aleatoire(y[, 1:t], list(k[, 1:t])); R[[paste0("T", t)]] <- c(lam = m$lam, b = m$b[2], intra = m$intra, inter = m$inter[2], poids = poids(k[, 1:t], m)) }           # les t premières années seulement
p <- tab(log(d$population)); m <- aleatoire(tab(log(d$pib / d$population)), list(p)); R$population <- c(lam = m$lam, b = m$b[2], g = m$g[2], intra = m$intra, inter = m$inter[2], poids = poids(p, m))    # 144 pays, comme au chapitre 1
N <- 50; T <- 3; ecran <- function() matrix(normales(N * T), N, T, byrow = TRUE)                                                                                         # 1 000 panels : 50 individus, 3 dates, vraie pente nulle ; x : 80 % de variance entre individus
for (nom in c("libre", "lie")) {                                     # effet individuel sans lien avec x, puis lié à x (4.11)
  c0 <- if (nom == "lie") 0.5 else 0
  D <- t(replicate(1000, { z <- normales(N); a <- c0 * z + sqrt(1 - c0^2) * normales(N); X <- sqrt(0.8) * z + sqrt(0.2) * ecran(); Y <- a + ecran(); m <- aleatoire(Y, list(X)); c(mco(cbind(1, c(X)), c(Y))$b[2], m$intra, m$b[2], abs(m$b[2] / m$s[2]) > 1.976, abs(m$b[2] / m$g[2]) > 2.0096) }))
  R[[paste0("sim_", nom)]] <- c(empile = mean(D[, 1]), fixe = mean(D[, 2]), alea = mean(D[, 3]), sd_empile = sd(D[, 1]), sd_fixe = sd(D[, 2]), sd_alea = sd(D[, 3]), rejet = mean(D[, 4]), rejet_g = mean(D[, 5]))
}
for (k in names(R)) cat(sprintf("%-24s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
