# Résultats potentiels et graphes causaux, équations (1.1) à (1.8) : décomposition d'un écart, formule de la porte arrière, quatre graphes simulés, R de base

sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))
y1 <- c(5, 6, 4, 7, 8, 6); y0 <- c(2, 3, 1, 6, 7, 5); T <- c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE); t <- y1 - y0                      # six personnes dont on verrait tout
sortir("main", c(moyen = mean(t), traites = mean(t[T]), autres = mean(t[!T]), ecart = mean(y1[T]) - mean(y0[!T]), depart = mean(y0[T]) - mean(y0[!T]), effets = mean(!T) * (mean(t[T]) - mean(t[!T]))))
m1 <- c(5, 9); m0 <- c(3, 8); n1 <- c(40, 10); n0 <- c(10, 40); n <- n1 + n0                                                           # cent fermes, petites puis grandes
sortir("ferme", c(ecart = sum(m1 * n1) / sum(n1) - sum(m0 * n0) / sum(n0), moyen = sum((m1 - m0) * n) / sum(n), traites = sum((m1 - m0) * n1) / sum(n1)))

g <- read.csv("../donnees/admissions.csv"); F <- g$femme == 1; n <- g$candidats; a <- g$admis; p <- a / n                             # 4 526 candidatures, six départements
pf <- sum(a[F]) / sum(n[F]); ph <- sum(a[!F]) / sum(n[!F]); w <- (n[F] + n[!F]) / sum(n); v <- p * (1 - p) / n
sortir("admission", c(femmes = 100 * pf, hommes = 100 * ph, ecart = 100 * (pf - ph), erreur = 100 * sqrt(pf * (1 - pf) / sum(n[F]) + ph * (1 - ph) / sum(n[!F])), a_departement_egal = 100 * sum(w * (p[F] - p[!F])), erreur_egal = 100 * sqrt(sum(w^2 * (v[F] + v[!F])))))
for (k in 1:6) sortir(paste0("dep_", LETTERS[k]), c(femmes = 100 * p[F][k], hommes = 100 * p[!F][k], part_femmes = 100 * n[F][k] / sum(n[F]), part_hommes = 100 * n[!F][k] / sum(n[!F])))

g <- read.csv("../donnees/formation.csv"); y <- g$revenu78; T <- g$formation == 1; groupes <- list(tirage = g$formation == 0 & g$tirage == 1, enquete = g$tirage == 0)                        # 185 hommes formés, 260 candidats non tirés, 15 992 hommes d'une enquête
age <- findInterval(g$age, c(22, 27, 35)); r74 <- findInterval(g$revenu74, c(1, 5000, 10000)); r75 <- findInterval(g$revenu75, c(1, 3000, 8000)); profil <- age + 10 * g$sans_diplome + 100 * g$marie
portes <- list(aucune = 0 * age, profil = profil, revenus = r74 + 10 * r75, toutes = profil + 1000 * r74 + 10000 * r75); v <- function(G) var(y[G]) / sum(G)
for (nom in names(groupes)) {
  C <- groupes[[nom]]
  for (porte in names(portes)) {                                     # effet pour les formés (1.6) : écart dans chaque case, pesé par le nombre de formés
    s <- portes[[porte]]; cases <- intersect(unique(s[T]), unique(s[C])); q <- sapply(cases, function(k) sum(s[T] == k)); e <- sapply(cases, function(k) mean(y[T & s == k]) - mean(y[C & s == k])); sortir(nom, setNames(c(sum(q * e) / sum(q), sum(q), length(cases)), paste0(porte, c("", "_compares", "_cases"))))
  }
  s <- portes$revenus; k <- Filter(function(j) sum(T & s == j) > 1 && sum(C & s == j) > 1, unique(s[T])); sortir(nom, c(erreur_aucune = sqrt(v(T) + v(C)), erreur_revenus = sqrt(sum(sapply(k, function(j) (sum(T & s == j) / sum(T))^2 * (v(T & s == j) + v(C & s == j)))))))
}
x <- list(formes = T, tires = groupes$tirage, enquete = groupes$enquete); for (j in names(x)) sortir(paste0("avant_", j), c(revenu74 = mean(g$revenu74[x[[j]]]), revenu75 = mean(g$revenu75[x[[j]]]), sans_revenu = 100 * mean(g$revenu74[x[[j]]] == 0)))

g0 <- 20270401; suite <- function(k) { u <- numeric(2 * k); for (i in 1:(2 * k)) { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; u[i] <- (g0 + 0.5) / 4294967296 }; i <- 2 * (1:k); sqrt(-2 * log(u[i - 1])) * cos(2 * pi * u[i]) }     # k nombres de loi normale
pente <- function(y, ...) unname(qr.solve(cbind(1, ...), y)[2])
B <- rowMeans(sapply(1:200, function(i) {                            # 200 fois 500 observations ; vrai effet total : 1 ; sans contrôle, puis avec
  e <- matrix(suite(2500), 500, 5, byrow = TRUE); x <- e[, 1]; d <- x + e[, 2]; y <- d + x + e[, 3]; r <- c(pente(y, d), pente(y, d, x))                                   # fourche : x agit sur d et sur y
  d <- e[, 1]; m <- d + e[, 2]; y <- m + e[, 3]; r <- c(r, pente(y, d), pente(y, d, m))                                                  # chaîne : d agit par m
  d <- e[, 1]; y <- d + e[, 2]; c1 <- d + y + e[, 3]; r <- c(r, pente(y, d), pente(y, d, c1))                                            # collision : d et y agissent sur c
  d <- e[, 1] + e[, 2]; y <- d + e[, 3] + e[, 4]; x <- e[, 1] + e[, 3] + e[, 5]; c(r, pente(y, d), pente(y, d, x))                       # forme en M : x vient avant d, mais c'est une collision
}))
sortir("sim", setNames(B, paste0(rep(c("fourche", "chaine", "collision", "forme_m"), each = 2), c("", "_controle"))))
