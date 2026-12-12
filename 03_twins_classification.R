# =====================================================================
#  03 - Classifieur generatif DMM : Lean vs Obese (donnees Twins)
#  Reproduit : choix de K par classe, test "classes vs pas de classes",
#              Table 2 (matrices de confusion), Figure 5 (courbes ROC)
#  Duree : quelques minutes (validation leave-one-out, calculee en parallele).
#  A lancer APRES 02_twins_clustering.R
#
#  L'ajustement est fait par le package Bioconductor DirichletMultinomial
#  (code des auteurs de l'article) :
#    dmn(X, K), laplace(fit), mixturewt(fit), fitted(fit)   comme dans le script 02
#    cvdmngroup(...)    validation croisee du classifieur :
#                       un melange par classe, puis P(classe | echantillon) (Eq. 16)
#    roc(vrai, proba)   points de la courbe ROC
# =====================================================================

# setwd("/Users/felixollivier/ups-mia/nsa/projet")   # a adapter si besoin
suppressPackageStartupMessages(library(DirichletMultinomial))   # (sans les messages de chargement)
dir.create("resultats", showWarnings = FALSE)

# ---------------- Donnees : on garde seulement Lean (0) et Obese (1) ----------------
X_tout <- t(as.matrix(read.csv("donnees/Twins.csv", row.names = 1)))
imc <- scan("donnees/TwinStudy.t", quiet = TRUE)
garder <- imc %in% c(0, 1)
X <- X_tout[garder, ]
t_classe <- imc[garder]         # 0 = Lean, 1 = Obese
classe <- factor(c("Lean", "Obese")[t_classe + 1], levels = c("Lean", "Obese"))  # la meme chose en toutes lettres
cat("Lean :", sum(t_classe == 0), " Obese :", sum(t_classe == 1), "\n")

X0 <- X[t_classe == 0, ]
X1 <- X[t_classe == 1, ]

# ---------------- Choix de K pour chaque classe ----------------
choisir_K <- function(X, K_max) {
  modeles <- list()
  score_laplace <- c()
  for (K in 1:K_max) {
    modeles[[K]] <- dmn(X, K, seed = 1)          # seed fixe : resultat reproductible
    score_laplace[K] <- laplace(modeles[[K]])
  }
  print(round(score_laplace, 1))
  list(modeles = modeles, laplace = score_laplace, K = which.min(score_laplace))
}

cat("\nLaplace pour la classe Lean (K = 1..3) :\n")
res0 <- choisir_K(X0, 3)
cat("\nLaplace pour la classe Obese (K = 1..4) :\n")
res1 <- choisir_K(X1, 4)
cat("\nLaplace pour Lean + Obese sans tenir compte des classes (K = 1..5) :\n")
res_tout <- choisir_K(X, 5)

modele0 <- res0$modeles[[res0$K]]
modele1 <- res1$modeles[[res1$K]]
cat("\nK optimal : Lean =", res0$K, "| Obese =", res1$K, "| tout =", res_tout$K, "\n")
cat("Theta Lean  :", round(mixturewt(modele0)$theta, 1), "\n")
cat("Theta Obese :", round(mixturewt(modele1)$theta, 1),
    " (poids :", round(mixturewt(modele1)$pi, 2), ")\n")

# Les classes ameliorent-elles le modele ? (plus petit = meilleur)
cat("\nModele avec classes  : Laplace(Lean) + Laplace(Obese) =",
    round(min(res0$laplace) + min(res1$laplace), 1), "\n")
cat("Modele sans classes  : Laplace(tout)                  =",
    round(min(res_tout$laplace), 1), "\n")

# A quelles composantes du clustering (script 02) correspondent les composantes par classe ?
if (file.exists("resultats/modeles_twins.rds")) {
  sauv <- readRDS("resultats/modeles_twins.rds")
  m4 <- t(fitted(sauv$modeles[[sauv$K_opt]], scale = TRUE))   # moyennes des clusters : K x S
  cat("\nDistance de Bray-Curtis entre les moyennes des classes (lignes)\n")
  cat("et les moyennes des", sauv$K_opt, "clusters du script 02 (colonnes) :\n")
  moy_classes <- rbind(t(fitted(modele0, scale = TRUE)), t(fitted(modele1, scale = TRUE)))
  rownames(moy_classes) <- c(paste0("Lean", 1:res0$K), paste0("Obese", 1:res1$K))
  bc <- matrix(0, nrow(moy_classes), sauv$K_opt)
  for (a in 1:nrow(moy_classes)) {
    for (b in 1:sauv$K_opt) {
      bc[a, b] <- sum(abs(moy_classes[a, ] - m4[b, ])) / 2
    }
  }
  dimnames(bc) <- list(rownames(moy_classes), paste0("cluster", 1:sauv$K_opt))
  print(round(bc, 2))
}

# ---------------- Validation croisee leave-one-out ----------------
# cvdmngroup() fait tout : pour chaque echantillon, il l'enleve, re-ajuste un
# melange sur les Lean et un sur les Obese restants, puis calcule
# P(Obese | echantillon) avec l'Equation 16.
#   1er argument = nombre de groupes de validation ; N groupes = leave-one-out
#   k            = nombre de composantes de chaque classe
N <- nrow(X)
coeurs <- max(1, parallel::detectCores() - 1)     # calcul reparti sur plusieurs coeurs
cat("\nValidation leave-one-out (", N, "echantillons,", coeurs, "coeurs ) ...\n")
xval <- cvdmngroup(N, X, k = c(Lean = res0$K, Obese = res1$K), z = classe,
                   seed = 1, mc.cores = coeurs)
proba_dmm <- xval[rownames(X), "Obese"]           # on remet les echantillons dans l'ordre de X
if (any(is.na(proba_dmm))) stop("la validation croisee a echoue pour certains echantillons")

pred_dmm <- as.numeric(proba_dmm >= 0.5)
cat("\nMatrice de confusion DMM (lignes = vrai, colonnes = predit) :\n")
conf_dmm <- table(Vrai = factor(t_classe, 0:1, c("Lean", "Obese")),
                  Predit = factor(pred_dmm, 0:1, c("Lean", "Obese")))
print(conf_dmm)
cat("Taux d'erreur DMM :", round(100 * mean(pred_dmm != t_classe), 1), "%\n")

# Aire sous la courbe ROC = probabilite qu'un Obese pris au hasard ait un score
# plus eleve qu'un Lean pris au hasard (formule des rangs, gere les ex aequo).
calcul_auc <- function(proba, vrai) {
  n1 <- sum(vrai == 1)
  n0 <- sum(vrai == 0)
  (sum(rank(proba)[vrai == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
auc_dmm <- calcul_auc(proba_dmm, t_classe)
cat("AUC DMM :", round(auc_dmm, 3), "\n")

# ---------------- Comparaison avec les forets aleatoires (optionnel) ----------------
# Necessite le package randomForest : install.packages("randomForest")
avec_rf <- requireNamespace("randomForest", quietly = TRUE)
if (avec_rf) {
  library(randomForest)
  set.seed(1)
  P <- X / rowSums(X)          # abondances relatives
  proba_rf <- numeric(N)
  for (i in 1:N) {
    rf <- randomForest(x = P[-i, ], y = factor(t_classe[-i]), ntree = 500)
    proba_rf[i] <- predict(rf, P[i, , drop = FALSE], type = "prob")[, "1"]
  }
  pred_rf <- as.numeric(proba_rf >= 0.5)
  cat("\nMatrice de confusion forets aleatoires :\n")
  print(table(Vrai = factor(t_classe, 0:1, c("Lean", "Obese")),
              Predit = factor(pred_rf, 0:1, c("Lean", "Obese"))))
  cat("Taux d'erreur RF :", round(100 * mean(pred_rf != t_classe), 1), "%\n")
  auc_rf <- calcul_auc(proba_rf, t_classe)
  cat("AUC RF :", round(auc_rf, 3), "\n")
} else {
  cat("\n(package randomForest absent : comparaison ignoree)\n")
}

# ---------------- Figure 5 : courbes ROC ----------------
# roc() du package renvoie un tableau avec les colonnes TruePostive (sic, faute
# de frappe dans le package) et FalsePositive ; on ajoute le point de depart (0, 0).
roc_dmm <- roc(t_classe == 1, proba_dmm)
png("resultats/fig5_roc.png", width = 600, height = 600)
plot(100 * c(0, roc_dmm$FalsePositive), 100 * c(0, roc_dmm$TruePostive),
     type = "l", lwd = 2, col = "red",
     xlab = "Faux positifs (%) : Lean classes Obese",
     ylab = "Vrais positifs (%) : Obese classes Obese",
     main = "Courbes ROC (leave-one-out)")
abline(0, 1, lty = 2, col = "grey")
legende <- paste0("DMM (AUC = ", round(auc_dmm, 2), ")")
couleurs <- "red"
if (avec_rf) {
  roc_rf <- roc(t_classe == 1, proba_rf)
  lines(100 * c(0, roc_rf$FalsePositive), 100 * c(0, roc_rf$TruePostive), lwd = 2, col = "blue")
  legende <- c(legende, paste0("Random forest (AUC = ", round(auc_rf, 2), ")"))
  couleurs <- c(couleurs, "blue")
}
legend("bottomright", legend = legende, col = couleurs, lwd = 2)
invisible(dev.off())

# On sauvegarde les probabilites (utilisees par 04_figures_slides.R)
sauv_classif <- list(t_classe = t_classe, proba_dmm = proba_dmm,
                     laplace_lean = res0$laplace, laplace_obese = res1$laplace,
                     laplace_tout = res_tout$laplace,
                     theta_lean = mixturewt(modele0)$theta,
                     theta_obese = mixturewt(modele1)$theta,
                     pi_obese = mixturewt(modele1)$pi)
if (avec_rf) sauv_classif$proba_rf <- proba_rf
saveRDS(sauv_classif, "resultats/classification_twins.rds")

cat("\nFigure enregistree : resultats/fig5_roc.png\n")
