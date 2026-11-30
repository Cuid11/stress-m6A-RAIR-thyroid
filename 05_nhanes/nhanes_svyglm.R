# NHANES 2005-2018 thyroid outcomes: design-based survey-weighted logistic regression
# Primary analysis (replaces the legacy statsmodels freq_weights + HC1 approach).
library(survey)

BASE <- "D:/投稿/双热点基因/双热点基因/pilot分析"  # adjust to your local project path
df <- read.csv(file.path(BASE, "data", "NHANES", "nhanes_merged.csv"))

d <- subset(df, age >= 18 & wt7 > 0)
cat("18+ n =", nrow(d), " thyroid cancer cases =", sum(d$thy_ca, na.rm = TRUE), "\n")

des <- svydesign(ids = ~psu, strata = ~strata, weights = ~wt7,
                 data = d, nest = TRUE)
options(survey.lonely.psu = "adjust")

fit <- function(exposure, outcome = "thy_ca", data_des = des, label = "",
                covars = "age + factor(sex) + factor(race) + bmi + factor(edu) + factor(cycle)") {
  f <- as.formula(paste0(outcome, " ~ ", exposure, " + ", covars))
  m <- tryCatch(svyglm(f, design = data_des, family = quasibinomial()),
                error = function(e) { cat(label, "fit err:", conditionMessage(e), "\n"); NULL })
  if (is.null(m)) return(NULL)
  co <- summary(m)$coefficients
  if (!(exposure %in% rownames(co))) return(NULL)
  b <- co[exposure, "Estimate"]; se <- co[exposure, "Std. Error"]; p <- co[exposure, "Pr(>|t|)"]
  n_case <- sum(data_des$variables[[outcome]] == 1 & !is.na(data_des$variables[[exposure]]), na.rm = TRUE)
  res <- data.frame(exposure = exposure, label = label,
                    n = nrow(data_des$variables), cases = n_case,
                    OR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = p)
  cat(sprintf("%-28s case=%4d OR=%.2f (%.2f-%.2f) P=%.3g\n",
              label, n_case, res$OR, res$lo, res$hi, p))
  res
}

cat("\n== Main analysis: self-reported thyroid cancer ==\n")
res <- list()
res[[length(res)+1]] <- fit("depress",       label = "PHQ-9>=10")
res[[length(res)+1]] <- fit("short_sleep",   label = "sleep<7h")
res[[length(res)+1]] <- fit("trouble_sleep", label = "trouble sleeping")
res[[length(res)+1]] <- fit("sleepy_day",    label = "daytime sleepiness")

cat("\n== Sex-stratified ==\n")
des_m <- subset(des, sex == 1)
des_f <- subset(des, sex == 2)
res[[length(res)+1]] <- fit("depress", data_des = des_m, label = "PHQ-9>=10 | male",
                            covars = "age + factor(race) + bmi + factor(edu) + factor(cycle)")
res[[length(res)+1]] <- fit("depress", data_des = des_f, label = "PHQ-9>=10 | female",
                            covars = "age + factor(race) + bmi + factor(edu) + factor(cycle)")

cat("\n== Sensitivity: self-reported thyroid problems (incl. benign) ==\n")
res[[length(res)+1]] <- fit("depress",     outcome = "thy_prob", label = "PHQ-9>=10 | thyroid problems")
res[[length(res)+1]] <- fit("short_sleep", outcome = "thy_prob", label = "sleep<7h | thyroid problems")

rdf <- do.call(rbind, res[!sapply(res, is.null)])
rdf$q_fdr <- p.adjust(rdf$p, method = "BH")
cat("\n== BH-FDR adjusted ==\n")
print(rdf[, c("label", "cases", "OR", "lo", "hi", "p", "q_fdr")], digits = 3)

write.csv(rdf, file.path(BASE, "data", "NHANES", "nhanes_results_svyglm.csv"),
          row.names = FALSE)
cat("\nwritten: nhanes_results_svyglm.csv\n")
