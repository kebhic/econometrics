# Instruments de type shift-share, équations (9.1) à (9.9) : deux régions, choc chinois, équation par secteur, poids de Rotemberg, microcrédit en Algérie, faux chocs, R de base

g0 <- 20270409; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }; normale <- function() { a <- u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()) }
residu <- function(v, C, w) as.vector(v - C %*% solve(crossprod(C, w * C), crossprod(C, w * v)))
iv <- function(y, x, z, C, w, g) {                                   # (9.4) : effet, écart-type groupé par g, première étape
  y <- residu(y, C, w); x <- residu(x, C, w); z <- residu(z, C, w); d <- sum(w * z * x); b <- sum(w * z * y) / d; c(effet = b, ecart_type = sqrt(sum(rowsum(w * z * (y - b * x), g)^2)) / abs(d), premiere = d / sum(w * z^2))
}
par_secteur <- function(g, s, y, x, T, c) {                          # (9.5) et (9.7) : même effet, calculé avec les secteurs ; écart-type groupé par famille de secteurs c
  m <- function(v) v - ave(s * v, T, FUN = sum) / ave(s, T, FUN = sum); h <- m(g); d <- sum(s * h * x); b <- sum(s * h * y) / d; c(effet = b, ecart_type = sqrt(sum(rowsum(s * h * m(y - b * x), c)^2)) / abs(d))
}
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))

P <- rbind(c(0.6, 0.1), c(0.2, 0.3)); G <- c(10, 2); z <- as.vector(P %*% G); y <- c(-4, -1); x <- c(5, 2); a <- y - mean(y); b <- x - mean(x); s <- colMeans(P); ya <- colSums(P * a) / 2 / s; xa <- colSums(P * b) / 2 / s                          # deux régions, deux secteurs
sortir("main", c(z_a = z[1], z_b = z[2], effet = sum(z * a) / sum(z * b), poids_textile = s[1], y_textile = ya[1], x_textile = xa[1], y_machines = ya[2], x_machines = xa[2], par_secteur = sum(s * G * ya) / sum(s * G * xa)))

d <- read.csv("../donnees/chine_regions.csv"); t <- 1 * (d$periode == 2); w <- d$poids; S <- d$part_secteurs; y <- d$emploi; x <- d$imports; z <- d$instrument; e <- d$etat                                                                              # importations chinoises et emploi industriel, 722 zones, deux périodes
un <- cbind(1, t); C <- cbind(un, as.matrix(d[c("part_industrie", "etudes", "etrangers", "femmes", "routine", "delocalisable")]), sapply(2:9, function(k) 1 * (d$division == k)))
sortir("chine_mco", iv(y, x, x, C, w, e)[1:2]); L <- list(simple = un, etude = C, parts = cbind(C, S), parts_periode = cbind(C, S, S * t))
for (n in names(L)) { r <- iv(y, x, z, L[[n]], w, e); sortir(paste0("chine_", n), c(r, fisher = (r[["premiere"]] / iv(x, z, z, L[[n]], w, e)[["ecart_type"]])^2)) }
q <- read.csv("../donnees/chine_secteurs.csv"); g <- q$choc; s <- q$poids; T <- q$periode; fam <- floor(q$secteur / 10); sortir("secteurs", c(nombre = length(g), familles = length(unique(fam)), utiles = sum(s)^2 / sum(s^2)))
for (k in c("a", "b")) { u <- q[[paste0("emploi_", k)]]; v <- q[[paste0("imports_", k)]]; sortir(paste0("secteurs_", k), c(brut = sum(s * g * u) / sum(s * g * v), par_secteur(g, s, u, v, T, fam))) }
A <- s * g * q$imports_b; A <- A / sum(A); sortir("rotemberg", c(somme = sum(A), negatifs = sum(A[A < 0])))                                                                                                                                             # (9.6)
for (k in c(3571, 3944, 3651, 3661, 3577)) { i <- q$secteur == k; sortir(paste0("rotemberg_", k), c(poids = sum(A[i]), effet = sum((s * g * q$emploi_b)[i]) / sum((s * g * q$imports_b)[i]))) }
i <- !(q$secteur %in% c(3571, 3944, 3651)); sortir("secteurs_sans_trois", par_secteur(g[i], s[i], q$emploi_b[i], q$imports_b[i], T[i], fam[i]))

d <- read.csv("../donnees/angem.csv"); V0 <- as.matrix(d[2:8]); V1 <- as.matrix(d[9:15]); P <- V0 / rowSums(V0); N <- sum(V1) / sum(V0) - 1; G <- unname(colSums(V1) / colSums(V0) - 1); y <- rowSums(V1) / rowSums(V0) - 1                                 # microcrédits de l'ANGEM, 48 wilayas, 7 secteurs, 2013 et 2014
z <- as.vector(P %*% G); L <- rowSums(P * ((rep(colSums(V1), each = 48) - V1) / (rep(colSums(V0), each = 48) - V0) - 1)); c0 <- colSums(V0) / sum(V0)
sortir("angem", c(national = 100 * N, agriculture = 100 * G[1], petite_industrie = 100 * G[2], services = 100 * G[4], commerce = 100 * G[6], min = 100 * min(y), max = 100 * max(y), prevu_min = 100 * min(z), prevu_max = 100 * max(z), utiles = 1 / sum(c0^2)))
for (n in c("bejaia", "alger", "chlef", "illizi")) { i <- c(bejaia = 6, alger = 16, chlef = 2, illizi = 33)[[n]]; sortir(paste0("angem_", n), c(croissance = 100 * y[i], structure = 100 * (z[i] - N), local = 100 * (y[i] - z[i]))) }
for (n in c("prevu", "sans_soi")) { X <- cbind(1, if (n == "prevu") z else L); M <- solve(crossprod(X)); h <- M %*% crossprod(X, y); r <- as.vector(y - X %*% h); sortir(paste0("angem_", n), c(pente = h[2], ecart_type = sqrt((M %*% crossprod(X * r) %*% M)[2, 2] * 48 / 46), r2 = 100 * (1 - sum(r^2) / sum((y - mean(y))^2)))) }

R <- 200; B <- 1000                                                  # faux chocs : aucun effet, mais les régions aux mêmes secteurs ont les mêmes erreurs
for (K in c(10, 50, 200)) {
  P <- matrix(replicate(R * K, { a <- -log(u01()); a * (u01() < 0.5) }), R, byrow = TRUE) + 1e-9; P <- P / rowSums(P); s <- colMeans(P); k <- sqrt(K)
  F <- replicate(B, {
    nu <- replicate(K, normale()); g <- replicate(K, normale()); e <- replicate(R, normale()); y <- as.vector(k * P %*% nu + 0.5 * e); z <- as.vector(k * P %*% g); y <- y - mean(y); z <- z - mean(z); h <- sum(z * y) / sum(z^2); r <- y - h * z
    c(abs(h) > 1.96 * sqrt(sum((z * r)^2) * R / (R - 2)) / sum(z^2), abs(h) > 1.96 * sqrt(sum(((g - sum(s * g) / sum(s)) * k * colSums(P * r))^2)) / sum(z^2))
  })
  sortir(paste0("faux_", K), c(habituel = 100 * mean(F[1, ]), par_secteur = 100 * mean(F[2, ])))
}
