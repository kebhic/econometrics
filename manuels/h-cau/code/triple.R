# Triple différence et études d'événement, équations (6.1) à (6.9) : écart interne, essai à blanc, année de référence, sensibilité, test préalable, R de base

g0 <- 20270406; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }; normale <- function() { a <- u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()) }
tirer <- function(n, k) { v <- 1:n; for (i in 1:k) { j <- i + floor(u01() * (n - i + 1)); a <- v[i]; v[i] <- v[j]; v[j] <- a }; v[1:k] }     # k régions tirées au sort parmi n, sans remise
ecart <- function(v, T) mean(v[T]) - mean(v[!T])
neyman <- function(v, T) sqrt(var(v[T]) / sum(T) + var(v[!T]) / sum(!T))
rupture <- function(d, s, pas) { V <- max(abs(diff(d))); c(V, abs(s) / (pas * V)) }                                                      # (6.8) : plus grande secousse d'avant, puis M à partir duquel l'effet peut être nul
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))

r <- rupture(c(-0.5, -0.3, 0), 1.2, 1)                               # deux wilayas, jeunes et adultes ; puis un calcul de sensibilité
sortir("main", c(double_jeunes = (42 - 30) - (31 - 28), double_adultes = (67 - 60) - (60 - 58), triple = (42 - 30) - (31 - 28) - ((67 - 60) - (60 - 58)), interne = (42 - 67) - (30 - 60) - ((31 - 60) - (28 - 58)), secousse = r[1], rupture_0 = r[2], rupture_1 = rupture(c(-0.5, -0.3, 0), 2, 2)[2]))

d <- read.csv("../donnees/alcool.csv"); f <- function(c) matrix(d[[c]], 48, byrow = TRUE); an <- 1982:1988; L <- f("age_legal")         # 48 États américains, âge légal pour acheter de l'alcool
A <- apply(L == 21, 1, all); T <- apply(L[, 1:3] < 21, 1, all) & L[, 7] == 21; garde <- A | T; G <- T[garde]; P0 <- an <= 1984; P1 <- an >= 1987; sortir("alcool", c(toujours = sum(A), releves = sum(T)))
periode <- function(c, a) { N <- f(paste0(c, "_", a))[garde, ]; Q <- f(paste0("pop_", a))[garde, ]; t <- function(P) log(rowSums(N[, P]) / rowSums(Q[, P])); t(P1) - t(P0) }                                              # variation du logarithme du taux, une par État
R <- list(); for (c in c("nuit", "jour")) {
  j <- periode(c, "18_20"); a <- periode(c, "21_24"); R[[c]] <- j - a
  sortir(c, c(jeunes = ecart(j, G), jeunes_ecart_type = neyman(j, G), aines = ecart(a, G), aines_ecart_type = neyman(a, G), triple = ecart(j - a, G), triple_ecart_type = neyman(j - a, G)))                              # (6.1), avec (6.4)
}
s <- R$nuit; t0 <- abs(ecart(s, G)); p <- mean(replicate(4000, abs(ecart(s, seq_along(s) %in% tirer(length(s), sum(G)))) >= t0 - 1e-9)); q <- R$nuit - R$jour
sortir("nuit", c(p_permutation = p, moins_jour = ecart(q, G), moins_jour_ecart_type = neyman(q, G)))                                       # (6.9)
taux <- function(c, a) log((f(paste0(c, "_", a))[garde, ] + 0.5) / f(paste0("pop_", a))[garde, ]); Z <- taux("nuit", "18_20") - taux("nuit", "21_24"); B <- rowMeans(Z[, P0]); E <- numeric(7)                              # écart interne, année par année
for (h in 1:7) { u <- Z[, h] - Z[, 3]; w <- Z[, h] - B; E[h] <- ecart(u, G); sortir(paste0("an", an[h]), c(ref_1984 = E[h], ref_1984_ecart_type = neyman(u, G), ref_moyenne = ecart(w, G), ref_moyenne_ecart_type = neyman(w, G))) }     # (6.5) et (6.6)
r <- rupture(E[1:3], E[6], 3); sortir("alcool", c(secousse = r[1], rupture_1987 = r[2]))

d <- read.csv("../donnees/salaire_minimum.csv"); Y <- matrix(d$emploi, 500, byrow = TRUE); H <- d$hausse[d$annee == 2003]; C <- H == 0     # chapitre 5 : salaire minimum et emploi des jeunes
D <- sapply(-4:3, function(r) { e <- w <- 0; for (g in c(2004, 2006, 2007)) if (g + r >= 2003 && g + r <= 2007) { S <- H == g; z <- Y[, g + r - 2002] - Y[, g - 2003]; e <- e + sum(S) * (mean(z[S]) - mean(z[C])); w <- w + sum(S) }; e / w })
sortir("emploi", c(secousse = rupture(D[1:4], 1, 1)[1], setNames(sapply(0:3, function(r) rupture(D[1:4], D[r + 5], r + 1)[2]), paste0("rupture_", 0:3))))
d <- read.csv("../donnees/creations.csv"); d <- d[d$annee <= 2014, ]; Y <- log(matrix(d$creations, 48, byrow = TRUE)); S <- d$sud[d$annee == 2003] == 1; e <- sapply(1:12, function(h) ecart(Y[, h] - Y[, 10], S))          # chapitre 4 : le Sud algérien, référence 2012
r <- rupture(e[1:10], e[12], 2); sortir("sud", c(secousse = r[1], rupture_2014 = r[2]))

T <- 1:40 <= 20; F <- replicate(1000, {                              # test préalable : 40 régions, dates de -3 à 2, aucun effet, mais une pente de 0,3 par date chez les touchées
  Y <- matrix(replicate(240, normale()), 40, byrow = TRUE) + 0.3 * outer(T, -3:2); z <- Y - Y[, 3]; r <- sapply(c(1, 2, 6), function(h) ecart(z[, h], T) / neyman(z[, h], T)); c(max(abs(r[1:2])) <= 1.96, ecart(z[, 6], T), abs(r[3]) > 1.96)
})
ok <- F[1, ] == 1; sortir("test", c(rassure = 100 * mean(ok), effet = mean(F[2, ]), effet_si_rassure = mean(F[2, ok]), fausse_alerte = 100 * mean(F[3, ]), fausse_alerte_si_rassure = 100 * mean(F[3, ok])))
