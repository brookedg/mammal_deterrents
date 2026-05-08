################################################################################
# Liquid Deterrent Bag Damage Analysis
#
# This script reproduces the statistical analyses reported in the results
# document. It reads paired damage scores (0-3) for treatment and control
# bags across three liquid deterrents and runs:
#
#   1. Descriptive statistics (per deterrent and pooled)
#   2. Wilcoxon signed-rank tests (per deterrent)
#
# Required package: readxl (install with install.packages("readxl"))
################################################################################

install.packages("readxl")
library(readxl)

# --- READ DATA ----------------------------------------------------------------
# Update this path to wherever you saved the file.
filepath <- "MIPR40_BDGscores.xlsx"

# The sheet name is case-sensitive; it is "Copy of scores" in the workbook.
dat <- read_excel(filepath, sheet = "Copy of scores")

# Keep only the columns we need. The spreadsheet has auxiliary columns to the
# right (Unnamed: 9 through Unnamed: 17) that are scratch work and not part
# of the analysis.
dat <- dat[, c(
  "Treatment AudioMoth ID",
  "Paired Control AudioMoth ID",
  "Treatment AudioMoth Damage",
  "Paired Control AudioMoth Damage",
  "Treatment"
)]

# Rename columns for convenience.
colnames(dat) <- c("t_id", "c_id", "t_damage", "c_damage", "treatment")

# Compute the paired difference for each pair.
# Positive values mean the treatment bag had MORE damage than its control.
# Negative values mean the treatment bag had LESS damage (deterrent working).
dat$diff <- dat$t_damage - dat$c_damage

cat("Data loaded:", nrow(dat), "pairs\n")
cat("Treatments:", paste(unique(dat$treatment), collapse = ", "), "\n\n")


################################################################################
# 1. DESCRIPTIVE STATISTICS
################################################################################

cat("================================================================\n")
cat("SECTION 1: DESCRIPTIVE STATISTICS\n")
cat("================================================================\n\n")

# --- Per deterrent ---
for (trt in sort(unique(dat$treatment))) {
  sub <- dat[dat$treatment == trt, ]
  n <- nrow(sub)

  cat(sprintf("--- %s (n = %d) ---\n", trt, n))
  cat(sprintf("  Treatment damage:  mean = %.3f, SD = %.3f, median = %.1f\n",
              mean(sub$t_damage), sd(sub$t_damage), median(sub$t_damage)))
  cat(sprintf("  Control damage:    mean = %.3f, SD = %.3f, median = %.1f\n",
              mean(sub$c_damage), sd(sub$c_damage), median(sub$c_damage)))
  cat(sprintf("  Paired difference: mean = %.3f, SD = %.3f, median = %.1f\n",
              mean(sub$diff), sd(sub$diff), median(sub$diff)))

  cat("  Treatment damage distribution:\n")
  print(table(sub$t_damage))
  cat("  Control damage distribution:\n")
  print(table(sub$c_damage))

  cat(sprintf("  Pairs T < C: %d, T = C: %d, T > C: %d\n\n",
              sum(sub$diff < 0), sum(sub$diff == 0), sum(sub$diff > 0)))
}

# --- Pooled ---
cat("--- POOLED (N = 115) ---\n")
cat(sprintf("  Treatment damage:  mean = %.3f, SD = %.3f\n",
            mean(dat$t_damage), sd(dat$t_damage)))
cat(sprintf("  Control damage:    mean = %.3f, SD = %.3f\n",
            mean(dat$c_damage), sd(dat$c_damage)))
cat(sprintf("  Paired difference: mean = %.3f, SD = %.3f, median = %.1f\n",
            mean(dat$diff), sd(dat$diff), median(dat$diff)))
cat("  Treatment damage distribution:\n")
print(table(dat$t_damage))
cat("  Control damage distribution:\n")
print(table(dat$c_damage))
cat(sprintf("  Pairs T < C: %d, T = C: %d, T > C: %d\n\n",
            sum(dat$diff < 0), sum(dat$diff == 0), sum(dat$diff > 0)))

################################################################################
# 2. WILCOXON SIGNED-RANK TESTS
#
# For each deterrent this tests whether the distribution of
# paired differences is symmetric around zero.
#
# The test discards pairs with zero difference, ranks the absolute values of
# the remaining differences, then compares the sum of ranks for positive vs
# negative differences.
#
# We run both two-sided and one-sided (alternative = "less") versions.
# The one-sided test asks: is the treatment damage significantly LESS than
# control damage? (i.e., does the deterrent work?) A high one-sided p-value
# means the data are inconsistent with a protective effect.
#
# For the per-deterrent tests, Bonferroni-corrected alpha = 0.05 / 3 = 0.0167.
#
# Notes on R's wilcox.test for paired data:
#   - Passing paired = TRUE with the two vectors is equivalent to passing
#     the difference vector directly.
#   - exact = FALSE forces the normal approximation, which handles ties.
#     With ordinal data there are many ties, so the exact distribution is
#     not appropriate. The function will warn about this if exact = TRUE.
#   - R reports V as the test statistic, which is the sum of ranks assigned
#     to positive differences (not the minimum of the two rank sums, which
#     is the convention in some textbooks).
################################################################################

cat("================================================================\n")
cat("SECTION 2: WILCOXON SIGNED-RANK TESTS\n")
cat("================================================================\n\n")

# --- Per deterrent ---
cat("--- Per deterrent ---\n\n")

for (trt in treatments) {
  sub <- dat[dat$treatment == trt, ]
  nonzero <- sum(sub$diff != 0)

  # Two-sided test: does damage differ between treatment and control?
  w_two <- wilcox.test(sub$t_damage, sub$c_damage,
                       paired = TRUE,
                       alternative = "two.sided",
                       exact = FALSE)

  # One-sided test: is treatment damage LESS than control damage?
  # (i.e., does the deterrent reduce damage?)
  w_less <- wilcox.test(sub$t_damage, sub$c_damage,
                        paired = TRUE,
                        alternative = "less",
                        exact = FALSE)

  cat(sprintf("  %s (non-zero diffs = %d)\n", trt, nonzero))
  cat(sprintf("    Two-sided: V = %.1f, p = %.4f\n", w_two$statistic, w_two$p.value))
  cat(sprintf("    One-sided (T < C, deterrent works): p = %.4f\n\n", w_less$p.value))
}

cat(sprintf("  Bonferroni-corrected alpha for 3 comparisons = %.4f\n\n", 0.05 / 3))
