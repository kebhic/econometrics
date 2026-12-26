# Comptages et commerce, équations (7.1) à (7.10) : Poisson, binomial négatif, haie, excès de zéros, PPML avec effets fixes de pays, simulations, R de base

poisson_ml <- function(y, X) {                                       # Newton sur (7.4) ; rend les coefficients, les écarts-types simples, puis robustes (7.5), et les moyennes
  b <- c(log(mean(y)), rep(0, ncol(X) - 1))
  for (i in 1:100) { m <- exp(drop(X %*% b)); pas <- drop(solve(crossprod(X * m, X), crossprod(X, y - m))); b <- b + pas; if (max(abs(pas)) < 1e-12) break }
  m <- exp(drop(X %*% b)); A <- solve(crossprod(X * m, X)); list(b = b, e = sqrt(diag(A)), r = sqrt(diag(A %*% crossprod(X * (y - m)) %*% A)), m = m)
}
sommet <- function(fonction, t, h = 1e-4) {                          # maximum par la méthode de Newton ; fonction rend la valeur et le score ; dérivée seconde par différences du score
  k <- length(t); courbure <- function(t) sapply(1:k, function(j) { e <- replace(rep(0, k), j, h); (fonction(t + e)$g - fonction(t - e)$g) / (2 * h) }); o <- fonction(t)
  for (i in 1:200) {
    H <- courbure(t); pas <- drop(solve(H + t(H), -2 * o$g)); a <- 1; if (sum(pas * o$g) < 0) pas <- o$g / max(abs(o$g)) / 5                             # le sommet n'est pas dans cette direction : on suit la pente
    repeat { u <- t + a * pas; m <- fonction(u); if (m$l >= o$l - 1e-9 || a < 1e-8) break; a <- a / 2 }
    t <- u; o <- m; if (max(abs(a * pas)) < 1e-9) break
  }
  H <- courbure(t); list(t = t, e = sqrt(diag(solve(-(H + t(H)) / 2))), l = o$l)
}
nb <- function(y, X, t) {                                            # logarithme de (7.7) et ses dérivées par rapport à ln mu et à ln alpha ; t : coefficients, puis ln alpha
  k <- length(t); m <- exp(drop(X %*% t[-k])); a <- exp(t[k]); r <- 1 / a; j <- seq_len(max(y)) - 1; S <- c(0, cumsum(log(j + r))); T <- c(0, cumsum(1 / (j + r))); F <- c(0, cumsum(log(j + 1))); i <- y + 1; c1 <- log1p(a * m)
  list(l = S[i] - F[i] - (r + y) * c1 + y * log(a * m), u = (y - m) / (1 + a * m), v = -r * T[i] + r * c1 - (r + y) * a * m / (1 + a * m) + y)
}
binomial_negatif <- function(y, X) function(t) { a <- nb(y, X, t); list(l = sum(a$l), g = c(crossprod(X, a$u), sum(a$v))) }
haie <- function(y, X) function(t) {                                 # partie positive de (7.8) : binomial négatif sachant y > 0
  a <- nb(y, X, t); z <- nb(0 * y, X, t); p <- exp(z$l); q <- p / (1 - p); list(l = sum(a$l - log(1 - p)), g = c(crossprod(X, a$u + q * z$u), sum(a$v + q * z$v)))
}
zeros <- function(y, X) { k <- ncol(X); o <- y == 0; function(t) {   # excès de zéros (7.9) ; t : logit du groupe « jamais », puis binomial négatif
  z <- drop(X %*% t[1:k]); a <- nb(y, X, t[-(1:k)]); h <- pmax(z, a$l); s <- h + log(exp(z - h) + exp(a$l - h)); w <- ifelse(o, exp(z - s), 0)
  list(l = sum(ifelse(o, s, a$l)) + sum(plogis(-z, log.p = TRUE)), g = c(crossprod(X, w - plogis(z)), crossprod(X, (1 - w) * a$u), sum((1 - w) * a$v)))
} }
logit <- function(y, X) function(t) { z <- drop(X %*% t); list(l = sum(y * z + plogis(-z, log.p = TRUE)), g = drop(crossprod(X, y - plogis(z)))) }
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))

pres <- c(16, 4, 1); loin <- c(6, 0, 0)                              # deux comptages de moyenne 2 ; puis six flux de commerce
sortir("main", c(p0 = exp(-2), p1 = 2 * exp(-2), nb0 = (1 + 0.5 * 2)^(-2), log_pres = mean(log(pres)), log_loin = log(6), pente_log = mean(log(pres)) - log(6), pente_ppml = log(mean(pres) / mean(loin))))
g <- read.csv("../donnees/visites.csv"); noms <- c("constante", names(g)[-1]); y <- g$visites; n <- length(y); X <- unname(cbind(1, as.matrix(g[-1])))                      # 4 406 personnes de 66 ans et plus, États-Unis
p <- poisson_ml(y, X); m <- p$m; sortir("visites", c(moyenne = mean(y), variance = mean((y - mean(y))^2), zeros = mean(y == 0), vrais_poisson = sum(dpois(y, m, log = TRUE)), zeros_poisson = mean(exp(-m)), dispersion = sum((y - m)^2 / m) / (n - 7)))
sortir("poisson", setNames(p$b, noms)); sortir("simple", setNames(p$e, noms)); sortir("robuste", setNames(p$r, noms)); s <- sommet(binomial_negatif(y, X), c(p$b, 0)); t <- s$t; sortir("nb", c(setNames(t[1:7], noms), alpha = exp(t[8]), vrais = s$l, zeros = mean(exp(nb(0 * y, X, t)$l)))); sortir("ecart_nb", setNames(s$e[1:7], noms))
X0 <- X1 <- X; X0[, 7] <- 0; X1[, 7] <- 1; mo <- function(b, Z) exp(drop(Z %*% b)); u <- sommet(logit(as.numeric(y > 0), X), rep(0, 7)); i <- y > 0; v <- sommet(haie(y[i], X[i, ]), t)
sortir("haie", c(vrais = u$l + v$l, alpha = exp(v$t[8]), setNames(u$t, paste0("passer_", noms)), setNames(v$t[1:7], paste0("nombre_", noms))))
esp <- function(Z) list(p = plogis(drop(Z %*% u$t)), c = mo(v$t[1:7], Z) / (1 - exp(nb(0 * y, Z, v$t)$l))); a <- esp(X0); b <- esp(X1)
sortir("assurance", c(poisson = mean(mo(p$b, X1) - mo(p$b, X0)), nb = mean(mo(t[1:7], X1) - mo(t[1:7], X0)), haie = mean(b$p * b$c - a$p * a$c), une_visite = mean(b$p - a$p), nombre = mean(b$c - a$c)))                                                    # effet moyen d'une assurance privée, en visites
w <- sommet(zeros(y, X), c(-1, 0, 0, -0.5, 0, 0, -0.5, t)); q <- plogis(drop(X %*% w$t[1:7])); sortir("zinb", c(vrais = w$l, jamais = mean(q), zeros = mean(q + (1 - q) * exp(nb(0 * y, X, w$t[8:15])$l)), setNames(w$t[1:7], paste0("jamais_", noms)), setNames(w$t[8:14], paste0("nombre_", noms))))
for (k in 0:5) sortir(paste0("part_", k), c(observee = mean(y == k), poisson = mean(dpois(k, m)), nb = mean(exp(nb(0 * y + k, X, t)$l))))

P <- read.csv("../donnees/pays.csv", na.strings = ""); N <- nrow(P); d <- read.csv("../donnees/commerce.csv", na.strings = ""); o <- match(d$origine, P$pays); a <- match(d$destination, P$pays); y <- as.numeric(d$flux)                                  # 22 588 flux entre 166 pays, 2006, millions de dollars
V <- c("distance", "frontiere", "langue", "accord", "monnaie"); X <- unname(cbind(log(d$distance), as.matrix(d[V[-1]]))); paire <- pmin(o, a) * 1000 + pmax(o, a)
moindres <- function(X, z, w, o, a) {                                # moindres carrés pondérés avec un effet par exportateur et un par importateur ; rend les pentes, les variables nettes des effets, la prévision
  O <- factor(o, 1:N); A <- factor(a, 1:N); som <- function(v) c(xtabs(v ~ O), xtabs(v ~ A)[-1]); W <- unclass(xtabs(w ~ O + A))[, -1]; D <- diag(som(w)); D[1:N, -(1:N)] <- W; D[-(1:N), 1:N] <- t(W)                                             # le premier pays importateur sert de référence
  C <- solve(D, apply(cbind(X, z), 2, function(v) som(w * v))); f <- C[o, ] + rbind(0, C[-(1:N), ])[a, ]; k <- ncol(X); Xn <- X - f[, 1:k]; zn <- z - f[, k + 1]; b <- drop(solve(crossprod(Xn * w, Xn), crossprod(Xn, w * zn))); list(b = b, Xn = Xn, f = z - zn + drop(Xn %*% b))
}
groupe <- function(Xn, w, r, c) { B <- solve(crossprod(Xn * w, Xn)); sqrt(diag(B %*% crossprod(rowsum(Xn * r, c)) %*% B)) }                                      # écarts-types groupés par paire de pays
ppml <- function(y, X, o, a) {                                       # (7.4) avec des effets fixes : moindres carrés pondérés répétés
  m <- (y + mean(y)) / 2; b <- rep(0, ncol(X))
  for (i in 1:200) { r <- moindres(X, log(m) + (y - m) / m, m, o, a); m <- exp(r$f); fini <- max(abs(r$b - b)) < 1e-12; b <- r$b; if (fini) break }; list(b = b, Xn = r$Xn, m = m)
}
s <- y > 0; r <- moindres(X[s, ], log(y[s]), rep(1, sum(s)), o[s], a[s]); l <- setNames(r$b, V); sortir("log", l); sortir("ecart_log", setNames(groupe(r$Xn, 1, log(y[s]) - r$f, paire[s]), V)); sortir("un", setNames(moindres(X, log(y + 1), rep(1, length(y)), o, a)$b, V))
r <- ppml(y, X, o, a); m <- r$m; q <- setNames(r$b, V); sortir("ppml", q); sortir("ecart_ppml", setNames(groupe(r$Xn, m, y - m, paire), V)); sortir("ppml_sans_zeros", setNames(ppml(y[s], X[s, ], o[s], a[s])$b, V))
sortir("ppml_pib", setNames(poisson_ml(y / mean(y), cbind(1, X, log(P$pib[o]), log(P$pib[a])))$b, c("constante", V, "pib_origine", "pib_destination")))
dz <- d$origine == "DZA"; vois <- dz & d$destination %in% c("TUN", "MAR", "LBY")
sortir("commerce", c(zeros = mean(y == 0), zeros_algerie = mean(y[dz] == 0), destinations = sum(dz), total_algerie = sum(y[dz]), prevu_algerie = sum(m[dz]), voisins = sum(y[vois]), voisins_prevu = sum(m[vois]), distance_log = 2^l[[1]] - 1, distance_ppml = 2^q[[1]] - 1, accord_log = exp(l[[4]]) - 1, accord_ppml = exp(q[[4]]) - 1))
for (c in c("ITA", "FRA", "ESP", "DEU", "USA", "CHN")) { i <- dz & d$destination == c; sortir(paste0("algerie_", c), c(observe = y[i], prevu = m[i])) }

d <- read.csv("../donnees/pme_2021.csv"); y <- as.numeric(d$creations); lp <- log(d$population); X <- unname(cbind(1, lp - mean(lp), d$urbanisation / 10, d$analphabetisme / 10)); p <- poisson_ml(y, X); m <- p$m; e <- sommet(binomial_negatif(y, X), c(p$b, -2)); noms <- c("constante", "population", "urbanisation", "analphabetisme")     # entreprises créées en 2021 dans les 48 wilayas
sortir("pme", c(moyenne = mean(y), variance = mean((y - mean(y))^2), dispersion = sum((y - m)^2 / m) / 44)); for (w in c("Alger", "Bejaia", "Tipaza", "Tizi Ouzou", "Djelfa", "Oran")) sortir(paste0("pme_", gsub(" ", "_", tolower(w))), c(observe = y[d$wilaya == w], prevu = m[d$wilaya == w]))
sortir("pme_poisson", setNames(p$b, noms)); sortir("pme_simple", setNames(p$e, noms)); sortir("pme_robuste", setNames(p$r, noms)); sortir("pme_nb", c(setNames(e$t[1:4], noms), alpha = exp(e$t[5]))); sortir("pme_ecart_nb", setNames(e$e[1:4], noms)); sortir("pme_log", setNames(drop(solve(crossprod(X), crossprod(X, log(y)))), noms))
d <- read.csv("../donnees/pme.csv"); for (a in c(2003, 2014, 2019, 2020, 2021, 2022)) sortir("pme_total", setNames(sum(d$creations[d$annee == a]), a))

g0 <- 20270307; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }; normale <- function() { a <- u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()) }
F <- sapply(1:300, function(i) {                                     # 300 fois 500 observations ; pente vraie 1 ; erreur de moyenne 1
  e <- matrix(sapply(1:1000, function(k) normale()), 2); x <- e[1, ]; z <- e[2, ]; q <- exp(x); X <- cbind(1, x)
  r <- unlist(lapply(list(rep(1, 500), 1 / q), function(v) { s2 <- log(1 + v); y <- q * exp(sqrt(s2) * z - s2 / 2); p <- poisson_ml(y, X); c(solve(crossprod(X), crossprod(X, log(y)))[2], p$b[2], abs(p$b[2] - 1) < 1.96 * p$r[2]) }))                            # variance proportionnelle au carré de la moyenne, puis à la moyenne
  y <- sapply(1:500, function(j) { h <- -log(u01()) * q[j]; w <- u01(); k <- 0; p <- c <- exp(-h); while (w > c && k < 1000) { k <- k + 1; p <- p * h / k; c <- c + p }; k })                                                                                    # comptage très dispersé : Poisson dont la moyenne est tirée au hasard, alpha = 1
  p <- poisson_ml(y, X); c(r, p$b[2], abs(p$b[2] - 1) < 1.96 * p$e[2], abs(p$b[2] - 1) < 1.96 * p$r[2])
})
sortir("sim", setNames(rowMeans(F), c("log_carre", "ppml_carre", "couverture_carre", "log_moyenne", "ppml_moyenne", "couverture_moyenne", "comptage", "couverture_simple", "couverture_robuste")))
