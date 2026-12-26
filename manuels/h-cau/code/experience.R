# Expériences randomisées, équations (2.1) à (2.9) : variance de Neyman, test de Fisher par permutation, contrôles, taille d'échantillon, hameaux, départs, R de base

g0 <- 20270402; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }; normale <- function() { a <- u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()) }
tirer <- function(n, k) { v <- 1:n; for (i in 1:k) { j <- i + floor(u01() * (n - i + 1)); a <- v[i]; v[i] <- v[j]; v[j] <- a }; v[1:k] }     # k personnes tirées au sort parmi n, sans remise
ecart <- function(y, T) mean(y[T]) - mean(y[!T])                     # (2.1)
neyman <- function(y, T) sqrt(var(y[T]) / sum(T) + var(y[!T]) / sum(!T))                                                               # (2.2), sans le dernier terme
permutation <- function(y, T, B) { t <- abs(ecart(y, T)); n <- length(y); k <- sum(T); s <- sum(y); mean(replicate(B, { m <- sum(y[tirer(n, k)]); abs(m / k - (s - m) / (n - k)) >= t - 1e-9 })) }     # part des tirages au moins aussi extrêmes (2.3)
mc <- function(y, X, g = NULL) {                                     # moindres carrés ; écarts-types robustes, ou groupés par g
  X <- unname(X); A <- solve(crossprod(X)); b <- drop(A %*% crossprod(X, y)); S <- X * (y - drop(X %*% b)); n <- nrow(X); k <- ncol(X)
  if (is.null(g)) f <- n / (n - k) else { S <- rowsum(S, g); G <- nrow(S); f <- G / (G - 1) * (n - 1) / (n - k) }
  list(b = b, e = sqrt(diag(f * A %*% crossprod(S) %*% A)))
}
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))

y <- c(9, 7, 8, 5, 6, 4); T <- c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE); Z <- 1.96 + 0.84; C <- combn(6, 3, function(c) mean(y[c]) - mean(y[-c]))                                                    # six personnes ; puis trois calculs de taille
sortir("main", c(ecart = ecart(y, T), ecart_type = neyman(y, T), tirages = length(C), p = mean(abs(C) >= 3 - 1e-9), taille = 4 * 0.24 * Z^2 / 0.1^2, taille_hameaux = 4 * 0.24 * Z^2 / 0.1^2 * (1 + 8 * 0.07), rognage = (0.90 - 0.75) / 0.90))

d <- read.csv("../donnees/formation.csv"); d <- d[d$tirage == 1, ]; y <- d$revenu78; T <- d$formation == 1; X <- scale(cbind(d$age, d$sans_diplome, d$marie, d$revenu74 / 1000, d$revenu75 / 1000), scale = FALSE); D <- 1 * T                # 445 candidats à une formation, tirés au sort
s <- neyman(y, T); p <- permutation(y, T, 4000); a <- mc(y, cbind(1, D, X, D * X))                                                     # (2.4)
sortir("formation", c(effet = ecart(y, T), ecart_type = s, t = ecart(y, T) / s, p_permutation = p, ajuste = a$b[2], ecart_ajuste = a$e[2], detectable = Z * s, sans_revenu_formes = 100 * mean(y[T] == 0), sans_revenu_autres = 100 * mean(y[!T] == 0)))
for (nom in c("age", "sans_diplome", "marie", "revenu74", "revenu75")) { v <- d[[nom]]; sortir(paste0("equilibre_", nom), c(formes = mean(v[T]), autres = mean(v[!T]), t = ecart(v, T) / neyman(v, T))) }

d <- read.csv("../donnees/assurance.csv"); y <- d$achat; D <- d$defaut; h <- d$hameau; n <- length(y); T <- D == 1; m <- as.numeric(table(h)); G <- length(m); S <- drop(rowsum(y, h)); mj <- S / m; Tj <- drop(rowsum(D, h)) > 0                 # 1 410 riziculteurs, 166 hameaux
a <- mc(y, cbind(1, D)); r <- mc(y, cbind(1, D), h); entre <- sum(m * (mj - mean(y))^2) / (G - 1); dans <- sum((y - mj[match(h, sort(unique(h)))])^2) / (n - G); m0 <- (n - sum(m^2) / n) / (G - 1); rho <- (entre - dans) / (entre + (m0 - 1) * dans)
t0 <- abs(ecart(y, T)); p <- mean(replicate(4000, { i <- tirer(G, sum(Tj)); a1 <- sum(S[i]); q <- sum(m[i]); abs(a1 / q - (sum(S) - a1) / (n - q)) >= t0 - 1e-9 }))                                   # on tire au sort des hameaux, pas des personnes
b2 <- mc(y, cbind(1, D, d$proches), h); b3 <- mc(d$proches, cbind(1, D), h)
sortir("assurance", c(sans = 100 * mean(y[!T]), avec = 100 * mean(y[T]), effet = 100 * a$b[2], simple = 100 * a$e[2], hameaux = 100 * r$e[2], p_permutation = p, rho = rho, taille = n / G, plan = (r$e[2] / a$e[2])^2, plan_formule = 1 + (sum(m^2) / n - 1) * rho, proches = 100 * b3$b[2], ecart_proches = 100 * b3$e[2], avec_controle = 100 * b2$b[2], ecart_controle = 100 * b2$e[2], detectable = 100 * Z * r$e[2]))
for (v in c("catastrophe", "prudence", "seance_longue")) { q <- mc(d[[v]], cbind(1, D), h); sortir(paste0("equilibre_", v), c(avec = mean(d[[v]][T]), sans = mean(d[[v]][!T]), t = q$b[2] / q$e[2])) }

d <- read.csv("../donnees/suivi.csv"); T <- d$petite == 1; V <- d$revu == 1; y <- d$note_an1; r1 <- mean(V[T]); r0 <- mean(V[!T]); q <- (r1 - r0) / r1; a <- sort(y[T & V]); L <- length(a); k <- floor(q * L); w <- mean(y[!T & V])              # 5 786 élèves, un an après
sortir("suivi", c(revus_petites = 100 * r1, revus_autres = 100 * r0, rognage = 100 * q, retires = k, effet = mean(a) - w, ecart_type = neyman(y[V], T[V]), bas = mean(a[1:(L - k)]) - w, haut = mean(a[(k + 1):L]) - w, note_revus = mean(d$note[V]), note_partis = mean(d$note[!V])))

F <- sapply(1:400, function(i) {                                     # 400 expériences de 60 personnes ; effet 1 ; une variable x connue avant explique la moitié du reste
  x <- replicate(60, normale()); y0 <- x + replicate(60, normale()); D <- replace(rep(0, 60), tirer(60, 30), 1); o <- order(x); B <- rep(0, 60)
  for (j in seq(1, 59, 2)) B[o[j + (u01() < 0.5)]] <- 1              # par paires : deux voisins de x, un seul traité
  y1 <- y0 + D; c(ecart(y1, D == 1), mc(y1, cbind(1, D, x))$b[2], ecart(y0 + B, B == 1))
})
f <- rowMeans(F); g <- sqrt(rowMeans(F^2) - f^2); sortir("sim", setNames(c(rbind(f, g)), paste0(rep(c("simple", "controle", "paires"), each = 2), c("", "_dispersion"))))
for (n in c(100, 400, 800, 1600)) { s <- 2 / sqrt(n); z <- 0.2 / s; p1 <- pnorm(1.96 - z, lower.tail = FALSE); p2 <- pnorm(-1.96 - z); sortir(paste0("taille_", n), c(puissance = 100 * (p1 + p2), exageration = ((0.2 * p1 + s * dnorm(1.96 - z)) - (0.2 * p2 - s * dnorm(-1.96 - z))) / (p1 + p2) / 0.2, mauvais_signe = 100 * p2 / (p1 + p2))) }     # effet vrai : 0,2 écart-type
