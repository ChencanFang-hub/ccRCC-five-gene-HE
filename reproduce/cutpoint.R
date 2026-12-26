# How the cut point between high and low scores was chosen: maximally selected log-rank statistic
# for overall survival in TCGA-KIRC, with 20% to 80% of the patients below the cut point.
# Optional. Run from the repository root with R 4.5.1, survival 3.8-3 and maxstat 0.7-26:
#   Rscript --vanilla reproduce/cutpoint.R
library(survival)
library(maxstat)
d <- read.delim("reproduce/source/survival.tsv")
d <- d[d$endpoint == "TCGA overall survival", ]
m <- maxstat.test(Surv(months, event) ~ HE_score, data = d, smethod = "LogRank",
                  pmethod = "Lau94", minprop = 0.2, maxprop = 0.8)
cat(sprintf("cut point %.7f, adjusted P %.3g\n", m$estimate, m$p.value))
