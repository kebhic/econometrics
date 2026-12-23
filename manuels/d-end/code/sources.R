# Sources d'endogénéité, équations (1.2) à (1.8), R de base
d <- read.csv("../donnees/formation.csv")
mco <- function(y, X) {                                        # moindres carrés et écart-type HC3 du premier coefficient
  X <- cbind(1, X); A <- solve(crossprod(X)); b <- drop(A %*% crossprod(X, y)); e <- drop(y - X %*% b); h <- rowSums((X %*% A) * X)
  list(b = b[[2]], et = sqrt(sum((X %*% A[, 2] * e / (1 - h))^2)), e = e)
}
f <- d$formation; exp <- d$tirage == 1; enq <- f == 1 | !exp   # le tirage au sort ; les formés et l'enquête
C <- cbind(d$age / 10, (d$age / 10)^2, d$etudes, d$noir, d$hispanique, d$marie, d$sans_diplome); R <- cbind(d$revenu74, d$revenu75) / 1000
vrai <- mco(d$revenu78[exp], f[exp]); naif <- mco(d$revenu78[enq], f[enq])
m1 <- mco(d$revenu78[enq], cbind(f, C)[enq, ]); m2 <- mco(d$revenu78[enq], cbind(f, C, R)[enq, ])
temoins <- mean(d$revenu78[exp & f == 0]); biais <- temoins - mean(d$revenu78[!exp])          # (1.7)
p0 <- mco(d$revenu75[exp], f[exp]); p1 <- mco(d$revenu75[enq], cbind(f, C)[enq, ])            # effet sur un revenu déjà passé
# Un marché simulé, 20 000 jours : demande q = 10 - p + ud, offre q = p + us
h <- 20261223; u <- function() { h <<- (h * 1664525 + 1013904223) %% 4294967296; (h + 0.5) / 4294967296 }
z <- function() { a <- u(); sqrt(-2 * log(a)) * cos(2 * pi * u()) }
n <- 20000; ud <- us <- numeric(n); for (i in 1:n) { ud[i] <- 2 * z(); us[i] <- z() }
p <- (10 + ud - us) / 2; q <- (10 + ud + us) / 2; m <- mco(q, p)
# Un passé qui persiste : y(t) = 0,5 y(t-1) + u(t), u(t) = 0,4 u(t-1) + e(t)
y <- numeric(n); v <- 0; for (t in 2:n) { v <- 0.4 * v + z(); y[t] <- 0.5 * y[t - 1] + v }
r <- mco(y[-1], y[-n])
res <- c(tires = sum(exp), enquete = sum(!exp), vrai = vrai$b, vrai_et = vrai$et, naif = naif$b, naif_et = naif$et, profil = m1$b, profil_et = m1$et,
         passe = m2$b, passe_et = m2$et, temoins = temoins, biais = biais, placebo_tirage = p0$b, placebo_tirage_et = p0$et, placebo_enq = p1$b,
         placebo_enq_et = p1$et, marche = m$b, marche_formule = (1 * 4 - 1 * 1) / (4 + 1), cor_residu = round(cor(p, m$e), 8) + 0, cor_erreur = cor(p, ud),
         memoire = r$b, memoire_formule = (0.5 + 0.4) / (1 + 0.5 * 0.4))
cat(sprintf("%-18s %.10g\n", names(res), res), sep = "")
