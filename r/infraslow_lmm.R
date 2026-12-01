# Optional mixed-effects association between EMG-HR and EEG sigma power.
suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(MuMIn)
})

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grep("^--file=", args)])
root <- dirname(dirname(normalizePath(script)))
input <- file.path(root, "results", "infraslow_bouts.csv")
stopifnot(file.exists(input))

bouts <- read.csv(input)
bouts <- bouts[bouts$adequate == 1 &
               is.finite(bouts$hr_iso_power) & bouts$hr_iso_power > 0 &
               is.finite(bouts$sigma_iso_power) & bouts$sigma_iso_power > 0, ]
stopifnot(nrow(bouts) >= 3, length(unique(bouts$mouse)) >= 2)
bouts$mouse <- factor(bouts$mouse)
bouts$x <- log10(bouts$hr_iso_power)
bouts$y <- log10(bouts$sigma_iso_power)

control <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))
intercept_model <- lmer(y ~ x + (1 | mouse), data = bouts, control = control)
slope_model <- try(lmer(y ~ x + (x | mouse), data = bouts,
                        control = control), silent = TRUE)
use_slope <- FALSE
if (!inherits(slope_model, "try-error") && !isSingular(slope_model)) {
  comparison <- anova(intercept_model, slope_model)
  use_slope <- is.finite(comparison$`Pr(>Chisq)`[2]) &&
    comparison$`Pr(>Chisq)`[2] < 0.05
}
model <- if (use_slope) slope_model else intercept_model
coefficient <- summary(model)$coefficients["x", ]
r2 <- MuMIn::r.squaredGLMM(model)
out <- data.frame(
  n_bouts = nrow(bouts),
  n_mice = nlevels(bouts$mouse),
  model = if (use_slope) "random slope" else "random intercept",
  slope = coefficient["Estimate"],
  slope_se = coefficient["Std. Error"],
  df = coefficient["df"],
  t = coefficient["t value"],
  p = coefficient["Pr(>|t|)"],
  r2_marginal = r2[1],
  r2_conditional = r2[2]
)
write.csv(out, file.path(root, "results", "infraslow_lmm.csv"),
          row.names = FALSE)
print(out)
