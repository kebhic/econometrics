# Doubles moindres carrés, équations (3.2) à (3.9), R de base
d <- read.csv("../donnees/etudes.csv"); y <- log(d$salaire); x <- d$etudes; ex <- d$experience / 10
G <- cbind(d$noir, d$sud, d$ville, d$ville66, sapply(2:9, function(r) as.numeric(d$region66 == r)))
W <- cbind(ex, ex^2, G); z4 <- d$universite; z2 <- d$cycle_court; age <- d$age / 10
dmc <- function(y, X, Z) {                                     # une constante est ajoutée ; sortie : coefficient et écart-type de la première variable
  X <- cbind(1, X); Z <- cbind(1, Z); n <- length(y)
  Xh <- Z %*% solve(crossprod(Z), crossprod(Z, X))             # première étape (3.2)
  A <- solve(crossprod(Xh)); b <- drop(A %*% crossprod(Xh, y)) # seconde étape (3.3)
  e <- drop(y - X %*% b); f <- drop(y - Xh %*% b)              # bons résidus, avec X ; mauvais résidus, avec X chapeau
  V <- A %*% crossprod(Xh * e) %*% A * n / (n - ncol(X))       # (3.6)
  s <- function(r) sqrt(sum(r^2) / (n - ncol(X)) * A[2, 2])
  list(b = b[[2]], et = sqrt(V[2, 2]), juste = s(e), faux = s(f), Xh = Xh, bb = b)
}
mco <- dmc(y, cbind(x, W), cbind(x, W)); un <- dmc(y, cbind(x, W), cbind(z4, W)); deux <- dmc(y, cbind(x, W), cbind(z4, z2, W))
p <- dmc(x, cbind(z4, W), cbind(z4, W)); r <- dmc(y, cbind(z4, W), cbind(z4, W))            # première étape et forme réduite
main <- dmc(y, cbind(deux$Xh[, 2], W), cbind(deux$Xh[, 2], W))                              # deux régressions à la suite
v <- x - deux$Xh[, 2]; fc <- dmc(y, cbind(x, W, v), cbind(x, W, v))                         # fonction de contrôle (3.9)
x0 <- dmc(x, z4, z4); xo <- x0$bb[1] + x0$bb[2] * z4; oubli <- dmc(y, cbind(xo, W), cbind(xo, W))   # contrôles oubliés à la première étape
ages <- dmc(y, cbind(x, W), cbind(z4, z2, age, age^2, G))                                   # l'expérience aussi est endogène
m <- read.csv("../donnees/poisson.csv"); q <- log(m$quantite); pr <- log(m$prix)
p1 <- dmc(q, pr, m$vagues); p2 <- dmc(q, pr, m$vent); p3 <- dmc(q, pr, cbind(m$vagues, m$vent)); p4 <- dmc(q, pr, cbind(m$vagues, m$vent, m$vagues_avant, m$vent_avant))
res <- c(n = nrow(d), mco = mco$b, mco_et = mco$et, etape = p$b, etape_et = p$et, reduite = r$b, reduite_et = r$et, un = un$b, un_et = un$et,
         deux = deux$b, deux_et = deux$et, deux_juste = deux$juste, deux_faux = main$faux, a_la_main = main$b, controle = fc$b, controle_v = fc$bb[[length(fc$bb)]],
         oubli = oubli$b, ages = ages$b, ages_et = ages$et, vagues = p1$b, vagues_et = p1$et, vent = p2$b, vent_et = p2$et, mer2 = p3$b, mer2_et = p3$et, mer4 = p4$b, mer4_et = p4$et)
cat(sprintf("%-11s %.10g\n", names(res), res), sep = "")
