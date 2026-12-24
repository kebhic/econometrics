# Instruments faibles, équations (4.2) à (4.10), R de base
d <- read.csv("../donnees/etudes.csv"); y <- log(d$salaire); x <- d$etudes; ex <- d$experience / 10
W <- cbind(ex, ex^2, d$noir, d$sud, d$ville, d$ville66, sapply(2:9, function(r) as.numeric(d$region66 == r)))
m <- read.csv("../donnees/poisson.csv"); c95 <- 1.959963984540054^2
reste <- function(v, W) { W <- cbind(rep(1, NROW(v)), W); v - W %*% solve(crossprod(W), crossprod(W, v)) }
un <- function(y, x, z, W = NULL) {                            # un instrument : F robuste (4.2), intervalles (4.8) et (4.10)
  n <- length(y); k <- 2 + NCOL(W) * !is.null(W); z <- drop(reste(z, W)); x <- drop(reste(x, W)); y <- drop(reste(y, W)); zz <- sum(z^2)
  pi <- sum(z * x) / zz; r <- sum(z * y) / zz; g <- n / (n - k) / zz^2
  e <- x - pi * z; f <- y - r * z; Vp <- g * sum(z^2 * e^2); Vr <- g * sum(z^2 * f^2); C <- g * sum(z^2 * e * f); b <- r / pi
  et <- sqrt(Vr - 2 * b * C + b^2 * Vp) / abs(pi)
  a2 <- pi^2 - c95 * Vp; a1 <- r * pi - c95 * C; a0 <- r^2 - c95 * Vr; D <- a1^2 - a2 * a0              # (4.9)
  c(b = b, et = et, F = pi^2 / Vp, a = a2, bas = (a1 - sqrt(D)) / a2, haut = (a1 + sqrt(D)) / a2)
}
long <- un(y, x, d$universite, W); court <- un(y, x, d$cycle_court, W); vagues <- un(log(m$quantite), log(m$prix), m$vagues); vent <- un(log(m$quantite), log(m$prix), m$vent)
h <- 20261224; u <- function() { h <<- (h * 1664525 + 1013904223) %% 4294967296; (h + 0.5) / 4294967296 }
# Des instruments inventés : 200 colonnes de hasard ajoutées à la proximité d'une université
n <- length(y); H <- matrix(0, n, 200); for (j in 1:200) for (i in 1:n) H[i, j] <- u() - 0.5
Zr <- reste(cbind(d$universite, H), W); xr <- drop(reste(x, W)); yr <- drop(reste(y, W))
beaucoup <- function(l) { Z <- Zr[, 1:(1 + l), drop = FALSE]; xh <- drop(Z %*% solve(crossprod(Z), crossprod(Z, xr))); q <- ncol(Z)
  c(sum(xh * yr) / sum(xh * xr), (sum(xh^2) / q) / (sum((xr - xh)^2) / (n - 15 - q))) }
b0 <- beaucoup(0); b10 <- beaucoup(10); b50 <- beaucoup(50); b200 <- beaucoup(200)
# Couverture des intervalles à 95 %, 20 000 tirages de la loi limite (4.5), corrélation 0,9
z <- function() { a <- u(); sqrt(-2 * log(a)) * cos(2 * pi * u()) }
N <- 20000; T <- matrix(0, N, 2); for (i in 1:N) { T[i, 1] <- z(); T[i, 2] <- z() }
couv <- function(mu, rho = 0.9) { v <- T[, 1]; w <- rho * v + sqrt(1 - rho^2) * T[, 2]; dl <- w / (mu + v)
  c(median(dl), mean(abs(dl * (mu + v)) <= sqrt(c95 * (1 - 2 * rho * dl + dl^2))), mean(w^2 <= c95)) }
s1 <- couv(1); s2 <- couv(2); s3 <- couv(3); s5 <- couv(5); s10 <- couv(10)
nom <- function(v, p) setNames(v, paste0(p, "_", names(v)))
res <- c(nom(long, "long"), nom(court, "court"), nom(vagues, "vagues"), nom(vent, "vent"),
         mco = sum(xr * yr) / sum(xr^2), hasard0 = b0[1], hasard0_F = b0[2], hasard10 = b10[1], hasard10_F = b10[2], hasard50 = b50[1], hasard50_F = b50[2], hasard200 = b200[1], hasard200_F = b200[2],
         mu1 = s1[1], mu1_couv = s1[2], mu2 = s2[1], mu2_couv = s2[2], mu3 = s3[1], mu3_couv = s3[2], mu5 = s5[1], mu5_couv = s5[2], mu10 = s10[1], mu10_couv = s10[2], ar_couv = s1[3])
cat(sprintf("%-13s %.10g\n", names(res), res), sep = "")
