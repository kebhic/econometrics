# Processus et stationnarité, équations (1.3) à (1.12) : prix à Alger et marches au hasard simulées, R de base
d <- read.csv("../donnees/algerie_mensuel.csv"); p <- log(d$ipc); mois <- d$mois[-1]
rho <- function(v, l = 1) { c <- v - mean(v); n <- length(v); sum(c[(l + 1):n] * c[1:(n - l)]) / sum(c^2) }                      # autocorrélation au retard l
droite <- function(y, x) {                                           # pente, t classique et résidus
  cx <- x - mean(x); cy <- y - mean(y); b <- sum(cx * cy) / sum(cx^2); e <- cy - b * cx; list(b = b, t = b / sqrt(sum(e^2) / (length(y) - 2) / sum(cx^2)), e = e)
}
R <- list(); g0 <- 3 / (1 - 0.5^2); ne <- 100 * (1 - 0.5) / (1 + 0.5); l <- 1:99                      # calcul à la main : AR(1), phi = 0,5, variance des chocs 3, n = 100
R$main <- c(g0 = g0, n_utile = ne, se_naif = sqrt(g0 / 100), se_juste = sqrt(g0 / ne), se_exact = sqrt(g0 / 100 * (1 + 2 * sum((1 - l / 100) * 0.5^l))))
S <- list(indice = d$ipc, mensuelle = 100 * diff(p), annuelle = 100 * diff(p, lag = 12))
for (nom in names(S)) {                                              # les deux moitiés racontent-elles la même histoire ?
  v <- S[[nom]]; h <- length(v) %/% 2; a <- v[1:h]; b <- v[-(1:h)]; R[[nom]] <- c(moy1 = mean(a), moy2 = mean(b), sd1 = sd(a), sd2 = sd(b), rho1 = rho(v), rho12 = rho(v, 12))
}
v <- S$annuelle; n <- length(v); f <- rho(v); ne <- n * (1 - f) / (1 + f)                             # observations utiles (1.9), puis somme de douze mois (1.11)
R$utile <- c(n = n, n_utile = ne, moyenne = mean(v), se_naif = sd(v) / sqrt(n), se_juste = sd(v) / sqrt(ne), n_somme = n / 12, se_somme = sd(v) / sqrt(n / 12))
v <- S$mensuelle; m <- sapply(1:12, function(k) mean(v[mois == k])); R$saison <- c(mars = m[3], juillet = m[7], aout = m[8], decembre = m[12])
r <- droite(100 * p, (seq_along(p) - 1) / 12)                        # tendance fixe ou marche avec dérive
R$tendance <- c(pente = r$b, rho1 = rho(r$e), derive = 12 * mean(v), sd_choc = sd(v), sd_ecart = sd(r$e))
h <- 20261224; u <- function() { h <<- (h * 1664525 + 1013904223) %% 4294967296; (h + 0.5) / 4294967296 }
z <- function() { a <- u(); sqrt(-2 * log(a)) * cos(2 * pi * u()) }
niv <- 0; var <- 0; co <- y10 <- y100 <- numeric(2000)               # 2 000 paires de marches au hasard sans aucun lien, 100 dates
for (i in 1:2000) {
  a <- numeric(100); for (j in 1:100) a[j] <- z(); b <- numeric(100); for (j in 1:100) b[j] <- z(); x <- cumsum(a); y <- cumsum(b)
  niv <- niv + (abs(droite(y, x)$t) > 1.96); var <- var + (abs(droite(b, a)$t) > 1.96); co[i] <- abs(cor(x, y)); y10[i] <- x[10]; y100[i] <- x[100]
}
R$hasard <- c(var10 = mean(y10^2), var100 = mean(y100^2), rejet_niveaux = niv / 2000, rejet_chocs = var / 2000, corr_moy = mean(co))
for (k in names(R)) cat(sprintf("%-20s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
