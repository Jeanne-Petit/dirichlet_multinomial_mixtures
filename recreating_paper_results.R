# code from the documentation of the package DirichletMultinomial
# results found in the article

library(DirichletMultinomial)
library(lattice)
library(parallel)

options(width=70, digits=2)
full <- TRUE
.qualitative <- DirichletMultinomial:::.qualitative

fl <- system.file(package="DirichletMultinomial", "extdata", "Twins.csv")
count <- t(as.matrix(read.csv(fl, row.names=1)))
count[1:5, 1:3]

# plotting the frequency distribution
cnts <- log10(colSums(count))
densityplot(
  cnts, xlim=range(cnts),
  xlab="Abondance des taxons (log 10 count)"
)

# most of the present taxons are not frequent (higher density for lower log10(count))

if (full) {
  fit <- mclapply(1:7, dmn, count=count, verbose=TRUE)
  save(fit, file=file.path(tempdir(), "fit.rda"))
} else data(fit)
fit[[4]]


lplc <- sapply(fit, laplace)
# similae to figure 1 of the paper
plot(lplc, type="b", xlab="Number of Dirichlet Components", ylab="Model Fit")

(best <- fit[[which.min(lplc)]])

# values of pi and theta : same as in the paper
mixturewt(best)

p0 <- fitted(fit[[1]], scale=TRUE) 
p4 <- fitted(best, scale=TRUE)
colnames(p4) <- paste("m", 1:4, sep="")
# posterior mean absolute differences
(meandiff <- colSums(abs(p4 - as.vector(p0))))
# sum of posterior mean absolute differences
sum(meandiff)

# table 1 of the paper
diff <- rowSums(abs(p4 - as.vector(p0)))
o <- order(diff, decreasing=TRUE)
cdiff <- cumsum(diff[o]) / sum(diff)
df <- cbind(Mean=p0[o], p4[o,], diff=diff[o], cdiff)
DT::datatable(df) |>
  DT::formatRound(colnames(df), digits = 4)

# heatmap - figure 3
heatmapdmn(count, fit[[1]], best, 30)

# classifier
fl <- system.file(package="DirichletMultinomial", "extdata", "TwinStudy.t")
pheno0 <- scan(fl)
lvls <- c("Lean", "Obese", "Overwt")
pheno <- factor(lvls[pheno0 + 1], levels=lvls)
names(pheno) <- rownames(count)

counts <- lapply(levels(pheno), csubset, count, pheno)
sapply(counts, dim)
keep <- c("Lean", "Obese")
count <- count[pheno %in% keep,]
pheno <- factor(pheno[pheno %in% keep], levels=keep)
table(pheno)

if (full) {
  bestgrp <- dmngroup(
    count, pheno, k=1:5, verbose=TRUE, mc.preschedule=FALSE
  )
  save(bestgrp, file=file.path(tempdir(), "bestgrp.rda"))
} else data(bestgrp)

bestgrp
lapply(bestgrp, mixturewt)
c(
  sapply(bestgrp, laplace),
  'Lean+Obese' = sum(sapply(bestgrp, laplace)),
  Single = laplace(best)
)

xtabs(~pheno + predict(bestgrp, count, assign=TRUE))
# not exactly the same predictions as in the paper