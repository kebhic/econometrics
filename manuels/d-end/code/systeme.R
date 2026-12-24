# Équations simultanées : marché de Fulton et modèle de consommation, équations (6.3) à (6.12), R de base
m <- read.csv("../donnees/poisson.csv"); k <- read.csv("../donnees/klein.csv"); q <- log(m$quantite); p <- log(m$prix)
J <- as.matrix(m[, c("lundi", "mardi", "mercredi", "jeudi")]); M <- as.matrix(m[, c("vagues", "vent", "vagues_avant", "vent_avant")])
reste <- function(v, W) { W <- cbind(rep(1, NROW(v)), W); v - W %*% solve(crossprod(W), crossprod(W, v)) }
proj <- function(Z, v) drop(Z %*% solve(crossprod(Z), crossprod(Z, v)))
reduite <- function(y, z, W) {                                       # effet de z sur y dans la forme réduite (6.3), t robuste
  n <- length(y); y <- drop(reste(y, W)); z <- drop(reste(z, W)); b <- sum(z * y) / sum(z^2); e <- y - b * z
  c(b, b / sqrt(sum((z * e)^2) * n / (n - ncol(W) - 2)) * sum(z^2))
}
groupe <- function(y, Z, W) {                                        # F classique de plusieurs variables
  n <- length(y); y <- drop(reste(y, W)); Z <- reste(Z, W); h <- proj(Z, y); sum(h^2) / ncol(Z) / (sum((y - h)^2) / (n - ncol(W) - ncol(Z) - 1))
}
dmc <- function(y, x, W, Z) {                                        # doubles moindres carrés d'une équation du système
  n <- length(y); y <- drop(reste(y, W)); x <- drop(reste(x, W)); Z <- reste(Z, W); h <- proj(Z, x); b <- sum(h * y) / sum(h^2); u <- y - b * x
  r <- c(pente = b, se = sqrt(sum((h * u)^2) * n / (n - ncol(W) - 2)) / sum(h^2)); if (ncol(Z) > 1) c(r, S = sum(proj(Z, u)^2) / (sum(u^2) / n)) else r
}
robuste <- function(y, x, W, Z, lim) {                               # Anderson et Rubin : racines de A b^2 + B b + C
  n <- length(y); l <- ncol(Z); y <- drop(reste(y, W)); x <- drop(reste(x, W)); Z <- reste(Z, W); f <- lim / (n - ncol(W) - 1 - l)
  g <- function(a, b) (1 + f) * sum(a * proj(Z, b)) - f * sum(a * b)
  A <- g(x, x); B <- -2 * g(x, y); C <- g(y, y); D <- sqrt(B^2 - 4 * A * C); c(bas = (-B - D) / (2 * A), haut = (-B + D) / (2 * A))
}
pente <- function(y, x, z) sum((z - mean(z)) * y) / sum((z - mean(z)) * x)   # pente de y sur x avec l'instrument z
R <- list(); f <- c(0, 0, 1, 1); z <- c(0, 1, 0, 1); pm <- 6 + 2 * f + z; qm <- 14 + 4 * f - z                            # calcul à la main
R$main <- c(mco = pente(qm, pm, pm), demande = pente(qm, pm, z), offre = pente(qm, pm, f))
v <- M[, 1, drop = FALSE]
R$reduite <- setNames(c(reduite(q, v, J), reduite(p, v, J), groupe(q, J, v), groupe(p, J, v)), c("vagues_q", "t_q", "vagues_p", "t_p", "F_jours_q", "F_jours_p"))
R$demande <- c(dmc(q, p, J, v), robuste(q, p, J, v, 3.841458820694124)); R$offre <- dmc(q, p, v, J); R$inverse <- dmc(p, q, v, J); a <- -R$demande[["pente"]]
W <- list(vagues = v, mer4 = M)                                      # pente inverse de l'offre, puis part de la taxe payée par l'acheteur (6.8)
for (n in names(W)) { h <- robuste(p, q, W[[n]], J, 9.487729036781154); R[[paste0("ens_", n)]] <- c(h, part = 1 / (1 + a * h[["haut"]])) }
C <- k$consommation; Y <- k$produit; D <- k$investissement + k$depense_publique
conso <- function(C, Y, D) { b <- pente(C, Y, D); r <- pente(C, Y, Y); c(mco = r, iv = b, k_mco = 1 / (1 - r), k_iv = 1 / (1 - b)) }
mD <- pente(C, D, D); s <- conso(C, Y, D); u <- C - mean(C) - s[["iv"]] * (Y - mean(Y))
R$conso <- c(s, identite = round(max(abs(Y - C - D)), 6), m = mD, mci = mD / (1 + mD), k_direct = pente(Y, D, D), DW = sum(diff(u)^2) / sum(u^2))
i <- -length(C); R$avant41 <- conso(C[i], Y[i], D[i]); R$variations <- conso(diff(C), diff(Y), diff(D))
for (n in names(R)) cat(sprintf("%-18s %.10g\n", paste0(n, "_", names(R[[n]])), R[[n]]), sep = "")
