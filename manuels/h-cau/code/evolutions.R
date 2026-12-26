# Différences de différences, équations (4.1) à (4.9) : quatre moyennes, panel à effets fixes, étude d'événement, permutation, fausses lois, R de base

g0 <- 20270404; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }
tirer <- function(n, k) { v <- 1:n; for (i in 1:k) { j <- i + floor(u01() * (n - i + 1)); a <- v[i]; v[i] <- v[j]; v[j] <- a }; v[1:k] }     # k groupes tirés au sort parmi n, sans remise
ecart <- function(v, T) mean(v[T]) - mean(v[!T])
neyman <- function(v, T) sqrt(var(v[T]) / sum(T) + var(v[!T]) / sum(!T))                                                               # (2.2), appliquée aux variations
variation <- function(Y, P) rowMeans(Y[, P, drop = FALSE]) - rowMeans(Y[, !P, drop = FALSE])                                           # (4.6) : un nombre par groupe
permutation <- function(v, T, B) { t <- abs(ecart(v, T)); n <- length(v); k <- sum(T); s <- sum(v); mean(replicate(B, { m <- sum(v[tirer(n, k)]); abs(m / k - (s - m) / (n - k)) >= t - 1e-9 })) }     # (4.9)
panel <- function(Y, T, P) {                                         # (4.5) : effets fixes de groupe et de date ; écart-type naïf, puis par groupe
  N <- nrow(Y); K <- ncol(Y); D <- outer(T - mean(T), P - mean(P)); Z <- Y - outer(rowMeans(Y), colMeans(Y), "+") + mean(Y); q <- sum(D^2); b <- sum(D * Z) / q; r <- Z - b * D
  c(b, sqrt(sum(r^2) / (N * K - N - K) / q), sqrt(sum(rowSums(D * r)^2) * N / (N - 1)) / q)
}
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))

a <- c(6, 4, 5, 1, 3, 2); T <- c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE)
sortir("main", c(double = (52 - 40) - (57 - 50), niveaux = (30 - 20) - (50 - 40), logarithmes = log(30 / 20) - log(50 / 40), groupes = ecart(a, T), groupes_ecart_type = neyman(a, T)))

d <- read.csv("../donnees/accidents.csv")                            # accidents du travail : hauts et bas salaires, avant et après la hausse du plafond
for (nom in c("kentucky", "michigan")) {
  s <- d[d$kentucky == (nom == "kentucky"), ]; r <- c(dossiers = nrow(s)); V <- list(log = log(s$duree), semaines = s$duree, indemnite = s$indemnite)
  for (c1 in names(V)) {
    C <- split(V[[c1]], list(s$apres, s$haut_salaire))[c("1.1", "0.1", "1.0", "0.0")]; m <- unname(sapply(C, mean)); q <- c((m[1] - m[2]) - (m[3] - m[4]), sqrt(sum(sapply(C, function(x) var(x) / length(x)))), m)      # (4.1)
    r <- c(r, setNames(q, paste0(c1, c("", "_ecart_type", "_haut_apres", "_haut_avant", "_bas_apres", "_bas_avant"))))
  }
  sortir(nom, r)
}

d <- read.csv("../donnees/dons.csv"); Y <- unclass(xtabs(taux ~ etat + trimestre, d)); T <- rownames(Y) == "California"; Y <- unname(Y); P <- 1:6 > 3; v <- variation(Y, P); b <- panel(Y, T, P)                          # don d'organes : 27 États, six trimestres ; la Californie change au quatrième
autres <- sapply(1:27, function(i) v[i] - mean(v[-i])); loin <- abs(autres) >= abs(b[1]) - 1e-9; s <- sd(v[!T])
sortir("dons", c(avant = mean(Y[T, !P]), apres = mean(Y[T, P]), autres_avant = mean(Y[!T, !P]), autres_apres = mean(Y[!T, P]), double = b[1], naif = b[2], par_groupe = b[3], etats_plus_loin = sum(loin), p_permutation = mean(loin), dispersion_autres = s, ecart_type_un_seul = s * sqrt(1 + 1 / 26)))
sortir("dons", setNames(sapply(1:6, function(j) ecart(Y[, j] - Y[, 3], T)), paste0("trimestre", 1:6)))                                  # (4.7)

d <- read.csv("../donnees/creations.csv"); C <- unclass(xtabs(creations ~ wilaya + annee, d)); C <- C[order(rownames(C), method = "radix"), ]; T <- rownames(C) %in% d$wilaya[d$sud == 1]; A <- as.numeric(colnames(C)); C <- unname(C)[, A != 2020]; A <- A[A != 2020]     # créations d'entreprises : dix wilayas du Sud et 38 autres ; 2020 est retirée
Y <- log(C); P <- A >= 2013; v <- variation(Y, P); w <- variation(C, P); b <- panel(Y, T, P)
sortir("sud", c(double = ecart(v, T), panel = b[1], naif = b[2], par_groupe = b[3], ecart_type = neyman(v, T), p_permutation = permutation(v, T, 4000), niveaux = ecart(w, T), niveaux_ecart_type = neyman(w, T), sud_avant = mean(C[T, !P]), sud_apres = mean(C[T, P]), autres_avant = mean(C[!T, !P]), autres_apres = mean(C[!T, P])))
for (j in seq_along(A)) { z <- Y[, j] - Y[, A == 2012]; sortir(paste0("annee", A[j]), c(ecart = ecart(z, T), ecart_type = neyman(z, T))) }

Y <- Y[, A <= 2014]; A <- A[A <= 2014]                               # fausses lois : dix wilayas et une date au hasard, 2003 à 2014
R <- replicate(2000, { T <- 1:48 %in% tirer(48, 10); P <- A >= 2006 + floor(u01() * 6); b <- panel(Y, T, P); v <- variation(Y, P); c(abs(b[1] / b[2]) > 1.96, abs(b[1] / b[3]) > 2.01, abs(ecart(v, T) / neyman(v, T)) > 2.01) })
sortir("fausses_lois", setNames(100 * rowMeans(R), c("naif", "par_groupe", "variations")))

d <- read.csv("../donnees/formation.csv"); s <- d[d$formation == 1 | d$tirage == 0, ]; f <- s$formation; T <- f == 1                    # la formation du chapitre 3 : comparer des variations
X <- cbind(1, s$age / 10, s$age^2 / 100, s$sans_diplome, s$marie, s$revenu74 / 1000, s$revenu74 == 0); beta <- rep(0, 7)
for (i in 1:50) { p <- 1 / (1 + exp(-drop(X %*% beta))); h <- solve(crossprod(X * (p * (1 - p)), X), drop(crossprod(X, f - p)), tol = 1e-20); beta <- beta + h; if (max(abs(h)) < 1e-11) break }
p <- 1 / (1 + exp(-drop(X %*% beta))); w <- p[!T] / (1 - p[!T]); w <- w / sum(w)
conditionnel <- function(y) {                                        # (4.8) : la formule double du chapitre 3, appliquée à une variation
  r <- y - drop(X %*% solve(crossprod(X[!T, ]), drop(crossprod(X[!T, ], y[!T])), tol = 1e-20)); e <- mean(r[T]) - sum(w * r[!T]); h <- ifelse(T, r - e, -p / (1 - p) * r); c(e, sd(h) * sqrt(length(y)) / sum(T))
}
y <- s$revenu78 - s$revenu75; q <- conditionnel(y); sortir("formation", c(passe = ecart(s$revenu75 - s$revenu74, T), double = ecart(y, T), conditionnel = q[1], conditionnel_ecart_type = q[2]))
