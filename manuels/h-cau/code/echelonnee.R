# Adoption échelonnée, équations (5.1) à (5.9) : deux effets fixes, poids négatifs, décomposition, effets par groupe et par date, imputation, R de base

g0 <- 20270405; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }; normale <- function() { a <- u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()) }
melange <- function(v) { n <- length(v); for (i in 1:n) { j <- i + floor(u01() * (n - i + 1)); a <- v[i]; v[i] <- v[j]; v[j] <- a }; v }     # mélange de Fisher et Yates
moins <- function(A) A - outer(rowMeans(A), colMeans(A), "+") + mean(A)
JAMAIS <- 9999
traitement <- function(G, t) 1 * outer(G, t, "<=")
deux_effets <- function(Y, G, t) { D <- moins(traitement(G, t)); q <- sum(D^2); list(b = sum(D * Y) / q, w = D / q) }                    # (5.2) ; et les poids (5.4)
decomposer <- function(Y, G, t) {                                    # poids des comparaisons (5.5) : avec les jamais touchés, avec les pas encore touchés, interdites
  S <- sort(unique(G)); D <- traitement(G, t); V <- mean(moins(D)^2); n <- sapply(S, function(g) mean(G == g)); b <- sapply(S, function(g) mean(t >= g)); w <- e <- c(0, 0, 0); m <- function(g, q) mean(Y[G == g, q])
  ajouter <- function(j, poids, effet) { w[j] <<- w[j] + poids; e[j] <<- e[j] + poids * effet }
  for (i in seq_along(S)[-length(S)]) for (h in (i + 1):length(S)) {
    k <- S[i]; l <- S[h]; c0 <- n[i] * n[h] / V; avant <- t < k; milieu <- t >= k & t < l; apres <- t >= l
    if (l == JAMAIS) { ajouter(1, c0 * b[i] * (1 - b[i]), m(k, milieu) - m(k, avant) - m(l, milieu) + m(l, avant)); next }
    ajouter(2, c0 * (b[i] - b[h]) * (1 - b[i]), m(k, milieu) - m(k, avant) - m(l, milieu) + m(l, avant)); ajouter(3, c0 * (b[i] - b[h]) * b[h], m(l, apres) - m(l, milieu) - m(k, apres) + m(k, milieu))
  }
  list(w = w, e = e)
}
adoptants <- function(G) setdiff(sort(unique(G)), JAMAIS)
par_groupe <- function(Y, G, t) sapply(adoptants(G), function(g) { Z <- Y - Y[, max(which(t < g))]; colMeans(Z[G == g, , drop = FALSE]) - colMeans(Z[G == JAMAIS, , drop = FALSE]) })     # effet (5.6) : une ligne par date, une colonne par groupe
agreger <- function(Y, G, t, choix) {                                # moyenne (5.7) des cases choisies, et écart-type (5.8)
  C <- G == JAMAIS; S <- Filter(function(g) any(choix(g)), adoptants(G)); N <- sum(sapply(S, function(g) sum(G == g) * sum(choix(g)))); e <- v <- 0; z <- rep(0, sum(C))
  for (g in S) { s <- rowSums((Y - Y[, max(which(t < g))])[, choix(g), drop = FALSE]); T <- G == g; a <- sum(T) / N; e <- e + a * mean(s[T]); z <- z + a * s[C]; v <- v + a^2 * var(s[T]) / sum(T) }
  c(e - mean(z), sqrt(v + var(z) / sum(C)))
}
imputer <- function(Y, G, t) {                                       # (5.9) : on estime les effets fixes sur les cases non touchées, puis on devine y0 dans les autres
  D <- traitement(G, t); O <- 1 - D; n <- rowSums(O); A <- diag(colSums(O)) - crossprod(O, O / n); m <- rowSums(O * Y) / n; c0 <- colSums(O * (Y - m)); L <- c(0, solve(A[-1, -1], c0[-1])); a <- m - drop(O %*% L) / n
  sum(D * (Y - outer(a, L, "+"))) / sum(D)
}
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))

Y <- rbind(c(0, 2, 8), c(0, 0, 2)); G <- c(2, 3); t <- 1:3; w <- deux_effets(Y, G, t)$w                                                  # deux groupes, trois dates, tous les effets sont positifs
sortir("main", c(deux_effets = deux_effets(Y, G, t)$b, permise = (2 - 0) - (0 - 0), interdite = (2 - 0) - (8 - 2), effet_moyen = (2 + 8 + 2) / 3, poids_tot_2 = w[1, 2], poids_tot_3 = w[1, 3], poids_tard_3 = w[2, 3]))

d <- read.csv("../donnees/salaire_minimum.csv"); Y <- matrix(d$emploi, 500, byrow = TRUE); G <- d$hausse[d$annee == 2003]; G[G == 0] <- JAMAIS; t <- 2003:2007                                                      # 500 comtés américains, salaire minimum et emploi des jeunes
f <- deux_effets(Y, G, t); p <- decomposer(Y, G, t); D <- traitement(G, t) == 1; s <- agreger(Y, G, t, function(g) t >= g)
sortir("emploi", c(deux_effets = f$b, part_jamais = 100 * p$w[1], part_pas_encore = 100 * p$w[2], part_interdite = 100 * p$w[3], somme = sum(p$e), cases_negatives = sum(f$w[D] < 0), cases = sum(D), effet = s[1], ecart_type = s[2], imputation = imputer(Y, G, t)))
for (k in -3:3) { s <- agreger(Y, G, t, function(g) t - g == k); sortir(paste0(if (k < 0) "emploi_recul" else "emploi_avance", abs(k)), c(effet = s[1], ecart_type = s[2])) }                                    # k années après la hausse
r <- par_groupe(Y, G, t); S <- adoptants(G); for (i in seq_along(S)) sortir("emploi", setNames(r[t >= S[i], i], paste0("groupe", S[i], "_", t[t >= S[i]])))
A <- G != JAMAIS; f <- deux_effets(Y[A, ], G[A], t); p <- decomposer(Y[A, ], G[A], t); D <- traitement(G[A], t) == 1; sortir("sans_jamais", c(deux_effets = f$b, part_interdite = 100 * p$w[3], cases_negatives = sum(f$w[D] < 0), cases = sum(D)))     # les mêmes comtés, sans ceux qui n'ont jamais augmenté

d <- read.csv("../donnees/creations.csv"); M <- read.csv("../donnees/tramways.csv"); C <- unclass(xtabs(creations ~ wilaya + annee, d)); C <- C[order(rownames(C), method = "radix"), colnames(C) != "2020"]; t <- as.numeric(colnames(C))     # tramways : six wilayas, quatre dates d'ouverture
G <- M$ouverture[match(rownames(C), M$wilaya)]; G[is.na(G) | G > 2022] <- JAMAIS; Y <- unname(log(C))
moyenne <- function(G) { R <- par_groupe(Y, G, t); S <- adoptants(G); n <- sapply(S, function(g) sum(G == g)); sum(sapply(seq_along(S), function(i) n[i] * sum(R[t >= S[i], i]))) / sum(n * sapply(S, function(g) sum(t >= g))) }
b <- deux_effets(Y, G, t)$b; p <- decomposer(Y, G, t); s <- moyenne(G); c0 <- rowMeans(replicate(2000, { H <- melange(G); c(abs(deux_effets(Y, H, t)$b) >= abs(b) - 1e-9, abs(moyenne(H)) >= abs(s) - 1e-9) }))
sortir("tramway", c(deux_effets = b, part_interdite = 100 * p$w[3], effet = s, imputation = imputer(Y, G, t), p_deux_effets = c0[1], p_effet = c0[2])); R <- par_groupe(Y, G, t); S <- adoptants(G)
sortir("tramway", setNames(sapply(seq_along(S), function(i) mean(R[t >= S[i], i])), paste0("groupe", S))); sortir("tramway", setNames(R[t <= 2014, 1], paste0("alger_", t[t <= 2014])))

t <- 1:10; G <- rep(c(4, 7, JAMAIS), c(15, 15, 10)); D <- traitement(G, t)                                                               # simulation : 40 régions, 10 dates ; effet constant, puis effet qui grandit
for (nom in c("constant", "croissant")) {
  E <- if (nom == "constant") 2 * D else D * (outer(-G, t, "+") + 1)
  F <- replicate(300, { a <- replicate(40, normale()); l <- replicate(10, normale()); Y <<- outer(a, l, "+") + E + matrix(replicate(400, normale()), 40, byrow = TRUE); c(deux_effets(Y, G, t)$b, moyenne(G), imputer(Y, G, t)) })
  m <- rowMeans(F); e <- sqrt(rowMeans(F^2) - m^2); sortir(nom, c(vrai = sum(E) / sum(D), deux_effets = m[1], effet = m[2], imputation = m[3], deux_effets_dispersion = e[1], effet_dispersion = e[2], imputation_dispersion = e[3]))
}
