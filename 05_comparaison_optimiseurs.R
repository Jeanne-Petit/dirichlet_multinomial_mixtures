# =====================================================================
#  05 - Pour aller plus loin : changer l'optimiseur de l'etape M
#  L'article utilise BFGS pour trouver alpha_k. On compare avec :
#    - L-BFGS : BFGS a memoire limitee (ne stocke pas la carte S x S) ;
#    - Newton : utilise la hessienne exacte (celle du score de Laplace).
#  Utilise l'EM ecrit a la main (dmm_fonctions.R), pas le package.
#  Duree : environ 1 min 15 en tout (partie 1 : 45 s, partie 2 : 30 s).
# =====================================================================

# setwd("/Users/felixollivier/ups-mia/nsa/projet")   # a adapter si besoin
source("dmm_fonctions.R")
dir.create("resultats", showWarnings = FALSE)

donnees <- read.csv("donnees/Twins.csv", row.names = 1)
X <- t(as.matrix(donnees))                       # N x S

# ---------------- Comparaison pour K = 1 a 4 ----------------
optimiseurs <- c("BFGS", "L-BFGS", "Newton")
tableau <- data.frame()
modeles <- list()
for (K in 1:4) {
  for (optimiseur in optimiseurs) {
    temps <- system.time(
      fit <- ajuster_dmm(X, K, afficher = FALSE, optimiseur = optimiseur)
    )["elapsed"]
    modeles[[paste(optimiseur, K)]] <- fit
    tableau <- rbind(tableau, data.frame(
      K = K, optimiseur = optimiseur,
      temps_s = round(temps, 2),
      iterations_EM = fit$n_iter,
      eval_objectif = fit$compte[["objectif"]],
      eval_gradient = fit$compte[["gradient"]],   # pour Newton : gradient + hessienne
      logpost = round(fit$logpost, 3),
      laplace = round(fit$laplace, 1)))
    cat("K =", K, "|", optimiseur, "termine en", round(temps, 2), "s\n")
  }
}
rownames(tableau) <- NULL
cat("\n")
print(tableau)
write.csv(tableau, "resultats/comparaison_optimiseurs.csv", row.names = FALSE)

# ---------------- Arrivent-ils tous au meme endroit ? ----------------
cat("\nComparaison avec la solution de BFGS :\n")
for (K in 1:4) {
  b <- modeles[[paste("BFGS", K)]]
  for (optimiseur in optimiseurs) {
    f <- modeles[[paste(optimiseur, K)]]
    cat("  K =", K, "|", format(optimiseur, width = 6),
        "| theta :", format(round(f$theta, 1), nsmall = 1),
        "| echantillons classes comme BFGS :", sum(f$cluster == b$cluster), "/", nrow(X), "\n")
  }
}

# ---------------- Figure : cout de l'etape M (K = 4) ----------------
t4 <- tableau[tableau$K == 4, ]
png("resultats/comparaison_optimiseurs.png", width = 700, height = 420)
par(mfrow = c(1, 2))
couleurs <- c("steelblue", "seagreen", "firebrick")
barplot(t4$eval_objectif, names.arg = t4$optimiseur, col = couleurs,
        ylab = "Evaluations de l'objectif", main = "Twins, K = 4 : coups d'altimetre")
barplot(t4$temps_s, names.arg = t4$optimiseur, col = couleurs,
        ylab = "Temps (s)", main = "Twins, K = 4 : temps total")
invisible(dev.off())


# =====================================================================
#  Partie 2 : et si on avait beaucoup plus de genres ?
#  Twins a S = 130 genres, c'est fixe. Pour faire grandir S on simule des
#  donnees selon le modele (une seule usine) : alpha -> bocaux (Dirichlet)
#  -> poignees (multinomiale). On chronometre UNE etape M par optimiseur.
#  "Newton astucieux" = Newton qui exploite la forme diagonale + rang 1
#  de la hessienne (Sherman-Morrison), sans construire la matrice S x S.
#  Duree : environ 30 secondes.
# =====================================================================
simuler_une_usine <- function(N, S, graine = 1) {
  set.seed(graine)
  alpha <- rgamma(S, shape = 0.5, rate = 2.5)        # alpha_j vaut 0.2 en moyenne
  X <- matrix(0, nrow = N, ncol = S)
  for (i in 1:N) {
    p <- rgamma(S, shape = alpha)                    # bocal i : Dirichlet(alpha)
    X[i, ] <- rmultinom(1, size = 10 * S, prob = p / sum(p))   # poignee de 10 S bonbons
  }
  X
}

une_etape_M <- function(optimiseur, depart, X, z, eta = 0.1, nu = 0.1) {
  if (optimiseur == "BFGS" || optimiseur == "L-BFGS") {
    methode <- if (optimiseur == "BFGS") "BFGS" else "L-BFGS-B"
    optim(depart, objectif_composante, gradient_composante, X = X, z = z,
          eta = eta, nu = nu, method = methode, control = list(maxit = 10000))
  } else {
    newton_composante(depart, X, z, eta, nu,
                      structure = (optimiseur == "Newton astucieux"))
  }
}

tailles <- c(130, 250, 500, 1000, 2000)
optimiseurs2 <- c("BFGS", "L-BFGS", "Newton", "Newton astucieux")
echelle <- data.frame()
for (S in tailles) {
  Xs <- simuler_une_usine(N = 200, S = S)
  z <- rep(1, nrow(Xs))                              # une seule usine : tout le monde en vient
  depart <- log(10 * colMeans(Xs / rowSums(Xs)) + 0.01)   # meme depart que ajuster_dmm
  for (optimiseur in optimiseurs2) {
    temps <- system.time(opt <- une_etape_M(optimiseur, depart, Xs, z))[["elapsed"]]
    pente <- max(abs(gradient_composante(opt$par, Xs, z, 0.1, 0.1)))
    echelle <- rbind(echelle, data.frame(
      S = S, optimiseur = optimiseur, temps_s = round(temps, 3),
      eval_objectif = opt$counts[[1]],
      objectif_final = opt$value,
      pente_restante = signif(pente, 2)))            # 0 = vraiment au fond
    cat("S =", S, "|", optimiseur, ":", round(temps, 2), "s\n")
  }
}
cat("\n")
print(echelle)
write.csv(echelle, "resultats/comparaison_optimiseurs_dimension.csv", row.names = FALSE)

# Figure : temps d'une etape M selon le nombre de genres (echelles log)
couleurs2 <- c("steelblue", "seagreen", "firebrick", "darkorange")
png("resultats/comparaison_optimiseurs_dimension.png", width = 650, height = 480)
plot(NA, xlim = range(tailles), ylim = range(pmax(echelle$temps_s, 0.001)), log = "xy",
     xlab = "Nombre de genres S (donnees simulees)", ylab = "Temps d'une etape M (s)",
     main = "Cout d'une etape M quand la dimension grandit")
for (j in seq_along(optimiseurs2)) {
  e <- echelle[echelle$optimiseur == optimiseurs2[j], ]
  lines(e$S, pmax(e$temps_s, 0.001), type = "b", pch = 19, lwd = 2, col = couleurs2[j])
}
legend("topleft", legend = optimiseurs2, col = couleurs2, pch = 19, lwd = 2)
invisible(dev.off())
