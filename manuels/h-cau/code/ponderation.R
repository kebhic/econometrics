# Sélection sur observables, équations (3.1) à (3.10) : score, pondération, appariement, estimateur doublement robuste, poids d'entropie, R de base

g0 <- 20270403; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }; normale <- function() { a <- u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()) }
mc <- function(X, y) solve(crossprod(X), drop(crossprod(X, y)), tol = 1e-20)
logit <- function(X, d) {                                            # score estimé (3.3), algorithme de Newton
  b <- rep(0, ncol(X))
  for (i in 1:50) { p <- 1 / (1 + exp(-drop(X %*% b))); s <- solve(crossprod(X * (p * (1 - p)), X), drop(crossprod(X, d - p)), tol = 1e-20); b <- b + s; if (max(abs(s)) < 1e-11) break }
  1 / (1 + exp(-drop(X %*% b)))
}
entropie <- function(X, d) {                                         # poids exp(x'λ) des non-traités (3.9) ; Newton avec pas réduit
  Z <- X[, -1]; Z <- t((t(Z) - colMeans(Z[d == 1, ])) / apply(Z, 2, sd)); Z <- Z[d == 0, ]; l <- rep(0, ncol(Z)); f <- function(l) log(sum(exp(Z %*% l)))
  for (i in 1:100) {
    w <- exp(drop(Z %*% l)); w <- w / sum(w); g <- drop(w %*% Z); H <- crossprod(Z * w, Z) - outer(g, g); s <- solve(H, g, tol = 1e-20); t <- 1; if (max(abs(g)) < 1e-12) break
    while (f(l - t * s) > f(l) - 1e-4 * t * sum(g * s) && t > 1e-6) t <- t / 2
    l <- l - t * s
  }
  w
}
ecart_std <- function(v, d, w) (mean(v[d == 1]) - sum(w * v[d == 0])) / sqrt((var(v[d == 1]) + var(v[d == 0])) / 2)                    # (3.7)
voisins <- function(D) D <= min(D) + 1e-9                            # plus proches voisins, tous les ex aequo
traites <- function(X, y, d) {                                       # effet pour les traités, sept façons
  T <- d == 1; n <- length(y); n1 <- sum(T); p <- logit(X, d); m0 <- drop(X %*% mc(X[!T, ], y[!T])); w <- p[!T] / (1 - p[!T]); w <- w / sum(w); v <- entropie(X, d); a <- mean(y[T]); c0 <- p[!T]; y0 <- y[!T]
  r <- c(brut = a - mean(y0), regression = mean((y - m0)[T]), poids = a - sum(w * y0), entropie = a - sum(v * y0), score = mean(mapply(function(y1, q) y1 - mean(y0[voisins(abs(c0 - q))]), y[T], p[T])))
  r["double"] <- mean((y - m0)[T]) - sum(w * (y - m0)[!T]); h <- ifelse(T, y - m0 - r["double"], -p / (1 - p) * (y - m0))              # (3.8), traités ; h : influence de chaque personne
  list(r = c(r, ecart_type = sd(h) * sqrt(n) / n1, utiles = 1 / sum(w^2), utiles_entropie = 1 / sum(v^2), score_max = max(p)), p = p, w = w, v = v)
}
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))

N <- c(40, 10, 10, 40); D <- c(1, 1, 0, 0); Y <- c(5, 9, 3, 8); e <- c(0.8, 0.2, 0.8, 0.2); moy <- function(w, k) sum((w * N * Y)[D == k]) / sum((w * N)[D == k]); o <- ifelse(D == 1, 1, e / (1 - e)); q <- ifelse(D == 1, 1 / e, 1 / (1 - e))     # cent fermes : petites et grandes, aidées ou non
sortir("main", c(brut = moy(1, 1) - moy(1, 0), tous = moy(q, 1) - moy(q, 0), aidees = moy(o, 1) - moy(o, 0), utiles = sum((o * N)[3:4])^2 / sum((o^2 * N)[3:4]), voisins = mean(c(9 - 6, 12 - 11, 10 - 9))))

d <- read.csv("../donnees/formation.csv")
variables <- function(d, avec75 = TRUE) unname(cbind(1, d$age / 10, d$age^2 / 100, d$sans_diplome, d$marie, d$revenu74 / 1000, d$revenu74 == 0, if (avec75) cbind(d$revenu75 / 1000, d$revenu75 == 0)))
s <- d[d$formation == 1 | d$tirage == 0, ]; X <- variables(s); y <- s$revenu78; f <- s$formation; R <- traites(X, y, f); r <- R$r; p <- R$p; w <- R$w; v <- R$v                                        # 185 formés, 15 992 hommes de l'enquête
T <- f == 1; Z <- as.matrix(s[c("age", "sans_diplome", "marie", "revenu74", "revenu75")]); Z <- t(Z) / apply(Z, 2, sd); Z0 <- Z[, !T]; m0 <- drop(X %*% mc(X[!T, ], y[!T])); y0 <- y[!T]
A <- sapply(which(T), function(i) { k <- voisins(colSums((Z0 - Z[, i])^2)); a <- y[i] - mean(y0[k]); c(a, a - m0[i] + mean(m0[!T][k])) })                                                    # appariement sur les variables elles-mêmes (3.6), puis correction
sortir("formation", c(r, variables = mean(A[1, ]), corrige = mean(A[2, ]), proches = sum(p[!T] > 0.1), negligeables = 100 * mean(p[!T] < 0.01), formes_sous_1 = 100 * mean(p[T] < 0.01)))
un <- rep(1 / sum(!T), sum(!T)); V <- list(age = s$age, sans_diplome = s$sans_diplome, marie = s$marie, revenu74 = s$revenu74, sans_revenu74 = X[, 7], revenu75 = s$revenu75, sans_revenu75 = X[, 9])
for (nom in names(V)) sortir(paste0("equilibre_", nom), c(avant = ecart_std(V[[nom]], f, un), poids = ecart_std(V[[nom]], f, w), entropie = abs(ecart_std(V[[nom]], f, v)) < 1e-9))
quatre <- c("brut", "poids", "double", "ecart_type"); sortir("placebo", traites(variables(s, FALSE), s$revenu75, f)$r[quatre])            # effet « sur » 1975, avant la formation
z <- d[d$formation == 0, ]; sortir("sans_formation", traites(variables(z), z$revenu78, z$tirage)$r[quatre])                               # 260 candidats non formés contre l'enquête : le vrai effet est nul

d <- read.csv("../donnees/epargne.csv"); y <- d$patrimoine; f <- d$eligible; T <- f == 1; n <- length(y)                                   # 9 275 ménages, plan d'épargne de l'employeur
X <- cbind(1, d$revenu / 10, d$revenu^2 / 1000, d$age / 10, d$age^2 / 100, d$marie, d$taille); R <- traites(X, y, f); p <- R$p; w <- R$w; sortir("epargne", c(R$r, score_min = min(p), part = 100 * mean(T)))
un <- rep(1 / sum(!T), sum(!T)); for (k in c("revenu", "age", "marie", "taille")) sortir(paste0("epargne_", k), c(avec = mean(d[[k]][T]), sans = mean(d[[k]][!T]), avant = ecart_std(d[[k]], f, un), poids = ecart_std(d[[k]], f, w)))
hajek <- function(y, f, p) sum(f * y / p) / sum(f / p) - sum((1 - f) * y / (1 - p)) / sum((1 - f) / (1 - p))                                # (3.4), poids ramenés à une somme de 1
double <- function(y, f, p, m1, m0) m1 - m0 + f * (y - m1) / p - (1 - f) * (y - m0) / (1 - p)                                              # (3.8), tous
m1 <- drop(X %*% mc(X[T, ], y[T])); m0 <- drop(X %*% mc(X[!T, ], y[!T])); h <- double(y, f, p, m1, m0); sortir("tous", c(regression = mean(m1 - m0), poids = hajek(y, f, p), double = mean(h), ecart_type = sd(h) / sqrt(n)))
B <- c(0, 20, 30, 40, 60, 999); for (i in 1:5) { k <- d$revenu >= B[i] & d$revenu < B[i + 1]; sortir(paste0("tranche", i), c(menages = sum(k), effet = mean(h[k]), ecart_type = sd(h[k]) / sqrt(sum(k)))) }

F <- replicate(400, {                                                # 400 échantillons de 500 personnes ; effet 1 ; x et x² comptent ; le modèle faux oublie x²
  x <- replicate(500, 4 * u01() - 2); q <- 1 / (1 + exp(0.5 - 0.5 * x - 0.3 * x^2)); f <- 1 * (replicate(500, u01()) < q); y <- f + x + x^2 + replicate(500, normale()); T <- f == 1; L <- list(cbind(1, x, x^2), cbind(1, x))
  M <- lapply(L, function(X) list(drop(X %*% mc(X[T, ], y[T])), drop(X %*% mc(X[!T, ], y[!T])))); E <- lapply(L, logit, f)
  c(mean(y[T]) - mean(y[!T]), sapply(M, function(m) mean(m[[1]] - m[[2]])), sapply(E, function(p) hajek(y, f, p)), sapply(M, function(m) sapply(E, function(p) mean(double(y, f, p, m[[1]], m[[2]])))))
})
a <- rowMeans(F); b <- sqrt(rowMeans(F^2) - a^2); noms <- c("brut", "regression_juste", "regression_fausse", "poids_justes", "poids_faux", "double_juste_juste", "double_juste_faux", "double_faux_juste", "double_faux_faux"); sortir("sim", setNames(c(rbind(a, b)), paste0(rep(noms, each = 2), c("", "_dispersion"))))
