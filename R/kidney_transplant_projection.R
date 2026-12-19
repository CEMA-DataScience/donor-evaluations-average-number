# ==============================================================================
# BAYESIAN LIVING KIDNEY TRANSPLANT PROJECTION MODEL (KENYA)
# DONOR EVALUATION (KNH) + RECIPIENT EVALUATION (SHA), MODELLED SEPARATELY
# ==============================================================================
#
# 0. IMPORTANT DATA NOTE:
#    - The KNH cohort (Muturi et al., 2017, 2010-2014) counts DONORS: 118 living
#      donors evaluated, 101 went on to donate.
#    - The SHA cohort (44 of 70) counts RECIPIENTS: 70 recipients were evaluated
#      and 44 were approved/transplanted. It says nothing about how many donors
#      were screened or how many passed.
#    - The two cohorts therefore measure different things and are NOT pooled.
#      SHA data inform only the recipient model. The donor model rests on KNH
#      alone until SHA donor-evaluation counts become available.
#
# 1. WHY THESE PROBABILITY MODELS WERE CHOSEN:
#    - Donor level (Geometric): families screen relatives one at a time until one
#      passes medical and immunological clearance.
#    - Recipient level (Geometric): recipients are evaluated until approved for
#      transplant; the same logic gives the number of recipient evaluations
#      needed per transplant.
#    - Annual level, fixed transplant target (Negative Binomial): summing r = 100
#      independent Geometric processes gives total donors (or recipients) that
#      must be evaluated to reach 100 transplants.
#    - Annual level, fixed screening pool (Beta-Binomial): the number of donors
#      (or recipients) who clear evaluation from a fixed pool of N.
#    - Uncertainty in the conversion rate p is carried through a Beta posterior.
#
# 2. PRIORS:
#    DONOR conversion rate (KNH data only):
#        a) Full KNH Beta(101, 17): assumes the 2010-2014 rate still holds.
#        b) Discounted KNH Beta(delta*101, delta*17), delta = 0.50: same mean,
#           half the effective sample size, so the interval is wider. This
#           reflects that the data are old (financing and clinical protocols
#           have changed) without importing any information from recipients.
#    RECIPIENT approval rate (SHA data):
#        Jeffreys Beta(0.5, 0.5) updated with SHA data -> Beta(44.5, 26.5).
#
# 3. UPDATING WHEN NEW DATA ARRIVES (NO CODE EDITS NEEDED):
#    - All cohort counts live in data/kidney_transplant_evaluation_cohorts.csv.
#      Add one row per new cohort (or edit a row's cumulative totals):
#        cohort_id, role (donor|recipient), group (historical|current),
#        period, evaluated, completed, source, notes
#      * role = donor      -> people who GIVE a kidney (donor evaluation)
#      * role = recipient  -> people who RECEIVE a kidney (recipient evaluation)
#      * group = historical -> down-weighted by delta (old data)
#      * group = current    -> full weight
#      * Do not enter the same patients in two rows (rows are summed).
#    - Then re-run the whole script. It validates the file, rebuilds the
#      posteriors, saves dated tables/plots to outputs/
#      and appends a line to run_history.csv so changes over time are traceable.
#    - Conjugate rule behind this: alpha = alpha + completed, beta = beta +
#      (evaluated - completed).
# ==============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(gridExtra)

set.seed(2026)

colors_cema <- c(blue = "#27aae1", orange = "#fe7501", navy = "#084887", yellow = "#efca08", green = "#497048", teal = "#006d77")
model_cols  <- unname(colors_cema[c("blue", "orange", "navy")])# ------------------------------------------------------------------------------
# 1. OBSERVED COHORT DATA (READ FROM CSV - EDIT THE CSV, NOT THIS SCRIPT)
# ------------------------------------------------------------------------------
# Run from the repository root (RStudio: setwd() to the repo folder).
cohort_file <- "data/kidney_transplant_evaluation_cohorts.csv"
out_dir     <- "outputs"
run_date    <- format(Sys.Date(), "%Y%m%d")

if (!file.exists(cohort_file)) {
  stop("Cannot find ", cohort_file, ". Set the working directory to the repository root.")
}
cohorts <- read.csv(cohort_file, stringsAsFactors = FALSE, strip.white = TRUE)

# --- Validation: fail loudly instead of silently producing wrong numbers
need_cols <- c("cohort_id", "role", "group", "period", "evaluated", "completed", "source")
stopifnot("Missing columns in cohort file" = all(need_cols %in% names(cohorts)))
stopifnot("role must be donor or recipient"      = all(cohorts$role  %in% c("donor", "recipient")))
stopifnot("group must be historical or current"  = all(cohorts$group %in% c("historical", "current")))
stopifnot("evaluated/completed must be numeric and non-missing" =
            !anyNA(cohorts$evaluated) && !anyNA(cohorts$completed))
stopifnot("completed cannot exceed evaluated"    = all(cohorts$completed <= cohorts$evaluated))
stopifnot("duplicate cohort_id"                  = !anyDuplicated(cohorts$cohort_id))

tot <- function(role, group, col) sum(cohorts[[col]][cohorts$role == role & cohorts$group == group])

# DONORS - historical (KNH, Muturi et al. 2017)
knh_evaluated <- tot("donor", "historical", "evaluated")
knh_donated   <- tot("donor", "historical", "completed")
knh_failed    <- knh_evaluated - knh_donated

# DONORS - current SHA programme donor evaluations (0 until rows are added)
sha_donor_evaluated <- tot("donor", "current", "evaluated")
sha_donor_donated   <- tot("donor", "current", "completed")
sha_donor_failed    <- sha_donor_evaluated - sha_donor_donated

# RECIPIENTS - current SHA programme recipient evaluations
sha_recip_evaluated <- tot("recipient", "current", "evaluated")
sha_recip_approved  <- tot("recipient", "current", "completed")
sha_recip_failed    <- sha_recip_evaluated - sha_recip_approved

# RECIPIENTS - any historical recipient cohort (0 if none)
hist_recip_evaluated <- tot("recipient", "historical", "evaluated")
hist_recip_approved  <- tot("recipient", "historical", "completed")
hist_recip_failed    <- hist_recip_evaluated - hist_recip_approved

stopifnot("No donor data at all: add a donor row to the cohort file" =
            (knh_evaluated + sha_donor_evaluated) > 0)
stopifnot("No recipient data at all: add a recipient row to the cohort file" =
            (sha_recip_evaluated + hist_recip_evaluated) > 0)

cat("\n=== COHORT DATA READ FROM", cohort_file, "===\n")
print(cohorts[, c("cohort_id", "role", "group", "period", "evaluated", "completed")], row.names = FALSE)

# National planning targets & screening pool scenarios
annual_transplants <- 100
scenario_transplants <- seq(40, 150, by = 10)   # annual recipient transplant scenarios
screening_pools    <- c(70, 100, 140, 160, 200)
n_sim_years        <- 10000

# ------------------------------------------------------------------------------
# 2. BAYESIAN CONJUGATE POSTERIORS
# ------------------------------------------------------------------------------
delta <- 0.50

# Donor posterior: KNH (discounted) + any SHA donor data (zero for now)
donor_alpha <- (knh_donated * delta) + sha_donor_donated
donor_beta  <- (knh_failed  * delta) + sha_donor_failed
# Full-weight scenario: every donor cohort counted at weight 1
donor_full_alpha <- knh_donated + sha_donor_donated
donor_full_beta  <- knh_failed  + sha_donor_failed
donor_label <- if (sha_donor_evaluated > 0) "Discounted KNH + SHA donors" else "Discounted KNH (donor data only)"

# Recipient posterior: SHA only, Jeffreys prior
recip_alpha <- (hist_recip_approved * delta) + sha_recip_approved + 0.5
recip_beta  <- (hist_recip_failed   * delta) + sha_recip_failed   + 0.5

sim <- tibble(sim_year = 1:n_sim_years) %>%
  mutate(
    # Donor conversion rate (p) and recipient approval rate (p)
    p_Donor_KNH_Full      = rbeta(n(), donor_full_alpha, donor_full_beta),
    p_Donor_Discounted    = rbeta(n(), donor_alpha, donor_beta),
    p_Recipient_SHA       = rbeta(n(), recip_alpha, recip_beta),

    # Backward projection: evaluations needed for the transplant target
    Donors_KNH_Full       = rnbinom(n(), size = annual_transplants, prob = p_Donor_KNH_Full)   + annual_transplants,
    Donors_Discounted     = rnbinom(n(), size = annual_transplants, prob = p_Donor_Discounted) + annual_transplants,
    Recipients_SHA        = rnbinom(n(), size = annual_transplants, prob = p_Recipient_SHA)    + annual_transplants
  )

# ------------------------------------------------------------------------------
# 3A. TABLE 1: EVALUATIONS NEEDED TO REACH TARGET TRANSPLANTS (BACKWARD)
# ------------------------------------------------------------------------------
summary_table <- sim %>%
  summarise(
    across(-sim_year,
           list(
             Mean   = ~round(mean(.), 2),
             Low95  = ~round(quantile(., 0.025), 2),
             High95 = ~round(quantile(., 0.975), 2)
           ))
  ) %>%
  pivot_longer(everything(), names_to = "Metric", values_to = "Value") %>%
  separate(Metric, into = c("Quantity", "Stat"), sep = "_(?=[^_]+$)") %>%
  pivot_wider(names_from = Stat, values_from = Value)

cat("\n=== TABLE 1: RATES, AND DONORS / RECIPIENTS TO EVALUATE FOR", annual_transplants, "TRANSPLANTS ===\n")
print(summary_table)

# ------------------------------------------------------------------------------
# 3B. TABLE 2: FORWARD - CLEARED FROM A FIXED EVALUATION POOL
# ------------------------------------------------------------------------------
matched_table <- expand_grid(Pool = screening_pools, sim_year = 1:n_sim_years) %>%
  left_join(sim %>% select(sim_year, starts_with("p_")), by = "sim_year") %>%
  mutate(
    Donors_KNH_Full   = rbinom(n(), size = Pool, prob = p_Donor_KNH_Full),
    Donors_Discounted = rbinom(n(), size = Pool, prob = p_Donor_Discounted),
    Recipients_SHA    = rbinom(n(), size = Pool, prob = p_Recipient_SHA)
  ) %>%
  group_by(Pool) %>%
  summarise(
    Donors_Full_Mean = round(mean(Donors_KNH_Full), 1),
    Donors_Full_CrI  = sprintf("%.0f - %.0f", quantile(Donors_KNH_Full, 0.025), quantile(Donors_KNH_Full, 0.975)),
    Donors_Disc_Mean = round(mean(Donors_Discounted), 1),
    Donors_Disc_CrI  = sprintf("%.0f - %.0f", quantile(Donors_Discounted, 0.025), quantile(Donors_Discounted, 0.975)),
    Recip_Mean       = round(mean(Recipients_SHA), 1),
    Recip_CrI        = sprintf("%.0f - %.0f", quantile(Recipients_SHA, 0.025), quantile(Recipients_SHA, 0.975)),
    .groups = "drop"
  )

cat("\n=== TABLE 2: DONORS CLEARED / RECIPIENTS APPROVED BY EVALUATION POOL SIZE ===\n")
print(matched_table)

cat("\n=== CURRENT POSTERIOR PARAMETERS (FOR NEXT UPDATE) ===\n")
cat(sprintf("Donor posterior (%s): Beta(alpha = %.1f, beta = %.1f)\n", donor_label, donor_alpha, donor_beta))
cat(sprintf("Recipient posterior (SHA): Beta(alpha = %.1f, beta = %.1f)\n\n", recip_alpha, recip_beta))

# ------------------------------------------------------------------------------
# 4. PLOTS
# ------------------------------------------------------------------------------
lab_donor_full <- sprintf("Donors: all donor data, full weight (%d/%d = %.1f%%)", knh_donated + sha_donor_donated, knh_evaluated + sha_donor_evaluated, 100 * donor_full_alpha / (donor_full_alpha + donor_full_beta))
lab_donor_disc <- sprintf("Donors: %s (delta = %.2f, mean %.1f%%)", donor_label, delta, 100 * donor_alpha / (donor_alpha + donor_beta))
lab_recip      <- sprintf("Recipients: SHA (%d/%d = %.1f%%)", sha_recip_approved, sha_recip_evaluated, 100 * sha_recip_approved / sha_recip_evaluated)

p_rate_df <- sim %>%
  select(sim_year, starts_with("p_")) %>%
  pivot_longer(-sim_year, names_to = "Model", values_to = "Rate") %>%
  mutate(Model = recode(Model, p_Donor_KNH_Full = lab_donor_full,
                        p_Donor_Discounted = lab_donor_disc, p_Recipient_SHA = lab_recip))

p_need_df <- sim %>%
  select(sim_year, Donors_KNH_Full, Donors_Discounted, Recipients_SHA) %>%
  pivot_longer(-sim_year, names_to = "Model", values_to = "Needed") %>%
  mutate(Model = recode(Model, Donors_KNH_Full = lab_donor_full,
                        Donors_Discounted = lab_donor_disc, Recipients_SHA = lab_recip))

g1 <- ggplot(p_rate_df, aes(x = Rate * 100, fill = Model)) +
  geom_density(alpha = 0.55, color = "black", linewidth = 0.4) +
  scale_fill_manual(values = model_cols) +
  labs(title = "Posterior Conversion Rates: Donor Clearance (KNH) vs Recipient Approval (SHA)",
       subtitle = "SHA 44/70 refers to recipients and is not used to update the donor rate",
       x = "Conversion / approval rate (%)", y = "Posterior density") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

g2 <- ggplot(p_need_df, aes(x = Needed, fill = Model)) +
  geom_density(alpha = 0.55, color = "black", linewidth = 0.4) +
  scale_fill_manual(values = model_cols) +
  labs(title = sprintf("Evaluations Needed per Year for %d Transplants", annual_transplants),
       subtitle = "Negative-Binomial projection with Beta-uncertain rate; donors and recipients shown separately",
       x = "Total evaluations needed per year", y = "Posterior predictive density", fill = "Model") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold")) +
  guides(fill = guide_legend(nrow = 3))
grid.arrange(g1, g2, ncol = 1, heights = c(1, 1.25))


# ==============================================================================
# 4B. ANNUAL SCENARIOS: 40 TO 150 RECIPIENTS TRANSPLANTED PER YEAR
# ==============================================================================
# For each yearly number of transplants, how many donors and recipients must be
# evaluated? Uses the recommended donor posterior and the SHA recipient posterior.
p_donor_draw <- rbeta(n_sim_years, donor_alpha, donor_beta)
p_recip_draw <- rbeta(n_sim_years, recip_alpha, recip_beta)

scenario_table <- lapply(scenario_transplants, function(N) {
  donors     <- rnbinom(n_sim_years, size = N, prob = p_donor_draw) + N
  recipients <- rnbinom(n_sim_years, size = N, prob = p_recip_draw) + N
  data.frame(
    Recipients_transplanted_per_year = N,
    Donors_evaluated_mean  = round(mean(donors), 1),
    Donors_evaluated_low95 = round(unname(quantile(donors, 0.025))),
    Donors_evaluated_high95 = round(unname(quantile(donors, 0.975))),
    Recipients_evaluated_mean  = round(mean(recipients), 1),
    Recipients_evaluated_low95 = round(unname(quantile(recipients, 0.025))),
    Recipients_evaluated_high95 = round(unname(quantile(recipients, 0.975))),
    Avg_donors_per_recipient = round(mean(donors) / N, 2),
    Avg_recipients_evaluated_per_transplant = round(mean(recipients) / N, 2)
  )
}) %>% bind_rows()
scenario_table$Donors_evaluated_95CrI <- sprintf("%.0f (%d - %d)", scenario_table$Donors_evaluated_mean, scenario_table$Donors_evaluated_low95, scenario_table$Donors_evaluated_high95)
scenario_table$Recipients_evaluated_95CrI <- sprintf("%.0f (%d - %d)", scenario_table$Recipients_evaluated_mean, scenario_table$Recipients_evaluated_low95, scenario_table$Recipients_evaluated_high95)

cat("\n=== SCENARIOS: EVALUATIONS NEEDED FOR 40-150 TRANSPLANTS PER YEAR ===\n")
print(scenario_table[, c("Recipients_transplanted_per_year", "Donors_evaluated_95CrI", "Recipients_evaluated_95CrI",
                         "Avg_donors_per_recipient", "Avg_recipients_evaluated_per_transplant")], row.names = FALSE)

scen_long <- bind_rows(
  transform(scenario_table[, c(1, 2, 3, 4)], Group = "Donors evaluated"),
  transform(setNames(scenario_table[, c(1, 5, 6, 7)], names(scenario_table)[1:4]), Group = "Recipients evaluated")
)
names(scen_long)[2:4] <- c("Mean", "Low95", "High95")
g_scen <- ggplot(scen_long, aes(x = Recipients_transplanted_per_year, y = Mean, colour = Group, fill = Group)) +
  geom_ribbon(aes(ymin = Low95, ymax = High95), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1) + geom_point(size = 2) +
  scale_colour_manual(values = unname(colors_cema[c("blue", "orange")])) +
  scale_fill_manual(values = unname(colors_cema[c("blue", "orange")])) +
  scale_x_continuous(breaks = scenario_transplants) +
  labs(title = "Donors and recipients to evaluate by annual transplant volume",
       subtitle = "Mean and 95% credible interval, 40 to 150 recipients transplanted per year",
       x = "Recipients transplanted per year", y = "People evaluated per year", colour = NULL, fill = NULL) +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
print(g_scen)


# ==============================================================================
# 4C. HOW MANY DONORS ARE EVALUATED FOR ONE RECIPIENT? (GEOMETRIC DISTRIBUTION)
# ==============================================================================
# Donors are screened one at a time until one passes, so for a single recipient
# P(k donors evaluated) = p * (1 - p)^(k - 1). The probability p is uncertain, so
# it is drawn from the donor posterior and the results are summarised with 95% intervals.
p_d <- rbeta(n_sim_years, donor_alpha, donor_beta)
prob_k <- cbind(`1 donor` = p_d, `2 donors` = p_d * (1 - p_d), `3 donors` = p_d * (1 - p_d)^2, `4 or more` = (1 - p_d)^3)
donors_per_recipient <- data.frame(
  Donors_evaluated_for_one_recipient = colnames(prob_k),
  Percent_of_recipients_mean  = round(100 * colMeans(prob_k), 1),
  Percent_low95  = round(100 * apply(prob_k, 2, quantile, 0.025), 1),
  Percent_high95 = round(100 * apply(prob_k, 2, quantile, 0.975), 1),
  row.names = NULL
)
donors_per_recipient$Percent_95CrI <- sprintf("%.1f (%.1f - %.1f)", donors_per_recipient$Percent_of_recipients_mean, donors_per_recipient$Percent_low95, donors_per_recipient$Percent_high95)
cat("\n=== DONORS EVALUATED FOR ONE RECIPIENT (GEOMETRIC) ===\n")
print(donors_per_recipient[, c(1, 5)], row.names = FALSE)
cat(sprintf("Average: %.2f donors per recipient (1 / p)\n", mean(1 / p_d)))

# ==============================================================================
# DIAGNOSTIC 1: RECIPIENT POSTERIOR PREDICTIVE CHECK (SHA)
# ==============================================================================
# Does the recipient model reproduce the observed 44/70? (Donor data cannot be
# checked against SHA, because SHA donor evaluations are not yet available.)
y_rep_recip <- rbinom(n_sim_years, size = sha_recip_evaluated, prob = sim$p_Recipient_SHA)
ppc_pval    <- mean(y_rep_recip >= sha_recip_approved)

cat("\n=== DIAGNOSTIC 1: RECIPIENT POSTERIOR PREDICTIVE CHECK ===\n")
cat(sprintf("Predicted approvals out of %d: %.1f (95%% CrI: %.0f - %.0f); observed %d\n",
            sha_recip_evaluated, mean(y_rep_recip),
            quantile(y_rep_recip, 0.025), quantile(y_rep_recip, 0.975), sha_recip_approved))
cat(sprintf("Bayesian PPC P-value: %.3f (ideal 0.10 - 0.90)\n", ppc_pval))

# ==============================================================================
# DIAGNOSTIC 2: SENSITIVITY OF DONOR PROJECTION TO KNH DISCOUNT (delta)
# ==============================================================================
# delta changes the donor interval width, not its mean (KNH data only).
delta_grid <- seq(0.1, 1, by = 0.1)

sensitivity_df <- lapply(delta_grid, function(d) {
  a <- (knh_donated * d) + sha_donor_donated
  b <- (knh_failed  * d) + sha_donor_failed
  p_draws <- rbeta(n_sim_years, a, b)
  donors_needed <- rnbinom(n_sim_years, size = annual_transplants, prob = p_draws) + annual_transplants
  tibble(
    Delta = d,
    Effective_Prior_N = round(d * knh_evaluated, 1),
    Post_Rate_Mean = round(mean(p_draws) * 100, 1),
    Donors_Mean = round(mean(donors_needed), 1),
    Donors_Low95 = round(quantile(donors_needed, 0.025), 0),
    Donors_High95 = round(quantile(donors_needed, 0.975), 0)
  )
}) %>% bind_rows()

cat("\n=== DIAGNOSTIC 2: DONOR PROJECTION SENSITIVITY TO KNH DISCOUNT (DELTA) ===\n")
print(sensitivity_df)

# ==============================================================================
# DIAGNOSTIC 3: MONTE CARLO CONVERGENCE & STANDARD ERROR (MCSE) CHECK
# ==============================================================================
donors_blended <- sim$Donors_Discounted
mcse_donors <- sd(donors_blended) / sqrt(n_sim_years)
running_mean <- cumsum(donors_blended) / seq_along(donors_blended)

cat("\n=== DIAGNOSTIC 3: MONTE CARLO CONVERGENCE CHECK (DONORS) ===\n")
cat(sprintf("Posterior Mean Donors: %.2f | MCSE: +/-%.3f donors\n", mean(donors_blended), mcse_donors))
cat("Status: MCSE < 0.20 donors confirms 10,000 draws have converged.\n\n")

# ==============================================================================
# 4-PANEL DIAGNOSTIC VISUALIZATION
# ==============================================================================
d1 <- ggplot(tibble(y_rep = y_rep_recip), aes(x = y_rep)) +
  geom_histogram(binwidth = 1, fill = colors_cema[["blue"]], alpha = 0.65, color = "white") +
  geom_vline(xintercept = sha_recip_approved, linetype = "dashed", linewidth = 1.1, color = "black") +
  annotate("text", x = sha_recip_approved + 1, y = Inf, vjust = 2, hjust = 0,
           label = sprintf("Observed SHA = %d\n(PPC p = %.2f)", sha_recip_approved, ppc_pval), size = 3.2) +
  labs(title = "1. Recipient Posterior Predictive Check",
       subtitle = sprintf("SHA recipients approved (%d/%d)", sha_recip_approved, sha_recip_evaluated),
       x = sprintf("Predicted approvals (out of %d)", sha_recip_evaluated), y = "Frequency") +
  theme_minimal(base_size = 10)

d2 <- ggplot(sensitivity_df, aes(x = Delta, y = Donors_Mean)) +
  geom_ribbon(aes(ymin = Donors_Low95, ymax = Donors_High95), fill = colors_cema[["green"]], alpha = 0.25) +
  geom_line(color = colors_cema[["green"]], linewidth = 1) +
  geom_point(size = 2.2, color = colors_cema[["green"]]) +
  geom_vline(xintercept = delta, linetype = "dotted", color = "black") +
  labs(title = "2. Donor Projection Sensitivity to KNH Weight (delta)",
       subtitle = "Donors needed for 100 transplants (mean & 95% CrI)",
       x = "KNH weight (delta)", y = "Donors needed / year") +
  theme_minimal(base_size = 10)

trace_idx <- seq(100, n_sim_years, by = 50)
d3 <- ggplot(tibble(Iteration = trace_idx, Running_Mean = running_mean[trace_idx]),
             aes(x = Iteration, y = Running_Mean)) +
  geom_line(color = colors_cema[["teal"]], linewidth = 0.8) +
  geom_hline(yintercept = mean(donors_blended), linetype = "dashed", color = "black") +
  labs(title = "3. Monte Carlo Convergence Trace (Donors)",
       subtitle = sprintf("Running mean stabilises (MCSE = +/-%.3f)", mcse_donors),
       x = "Simulation iteration", y = "Cumulative mean donors") +
  theme_minimal(base_size = 10)

# ==============================================================================
# DIAGNOSTIC SUMMARY TABLE (shown in console, as panel 4, and saved to CSV)
# ==============================================================================
diag_rows <- list(
  data.frame(Check = "Recipient posterior predictive check",
             Result = sprintf("PPC p = %.3f", ppc_pval),
             Criterion = "0.10 - 0.90",
             Status = ifelse(ppc_pval >= 0.10 & ppc_pval <= 0.90, "PASS", "REVIEW")),
  data.frame(Check = "Monte Carlo standard error (donors)",
             Result = sprintf("MCSE = %.3f", mcse_donors),
             Criterion = "< 0.20 donors",
             Status = ifelse(mcse_donors < 0.20, "PASS", "REVIEW: raise n_sim_years")),
  data.frame(Check = "Donor sensitivity to KNH weight",
             Result = sprintf("Mean donors %.0f - %.0f across delta", min(sensitivity_df$Donors_Mean), max(sensitivity_df$Donors_Mean)),
             Criterion = "range < 10% of mean",
             Status = ifelse((max(sensitivity_df$Donors_Mean) - min(sensitivity_df$Donors_Mean)) < 0.10 * mean(sensitivity_df$Donors_Mean),
                             "PASS", "REVIEW: mean depends on delta"))
)
# Prior-data conflict (valid only once SHA DONOR evaluations exist)
if (sha_donor_evaluated > 0) {
  p_prior_draws    <- rbeta(n_sim_years, knh_donated, knh_failed)
  y_rep_from_prior <- rbinom(n_sim_years, size = sha_donor_evaluated, prob = p_prior_draws)
  conflict_p <- 2 * min(mean(y_rep_from_prior <= sha_donor_donated), mean(y_rep_from_prior >= sha_donor_donated))
  diag_rows[[length(diag_rows) + 1]] <- data.frame(
    Check = "Prior-data conflict (KNH vs SHA donors)",
    Result = sprintf("p = %.3f", conflict_p), Criterion = ">= 0.05",
    Status = ifelse(conflict_p >= 0.05, "PASS", "CONFLICT: discounting justified"))
} else {
  diag_rows[[length(diag_rows) + 1]] <- data.frame(
    Check = "Prior-data conflict (KNH vs SHA donors)",
    Result = "No SHA donor data yet", Criterion = "-", Status = "NOT RUN")
}
diagnostics_summary <- do.call(rbind, diag_rows)
cat("\n=== DIAGNOSTIC SUMMARY ===\n")
print(diagnostics_summary, row.names = FALSE)

wrap_df <- function(df, w) { for (i in seq_along(w)) df[[i]] <- vapply(df[[i]], function(s) paste(strwrap(s, w[i]), collapse = "\n"), ""); df }
diag_tbl <- gridExtra::tableGrob(wrap_df(diagnostics_summary, c(24, 20, 12, 18)), rows = NULL,
        theme = gridExtra::ttheme_minimal(base_size = 7.5,
                  core = list(fg_params = list(hjust = 0, x = 0.02)),
                  colhead = list(fg_params = list(fontface = "bold", hjust = 0, x = 0.02))))
d4 <- gridExtra::arrangeGrob(
        grid::textGrob("4. Diagnostic Summary", x = 0.02, hjust = 0, gp = grid::gpar(fontsize = 12)),
        diag_tbl, ncol = 1, heights = c(0.12, 0.88))

grid.arrange(d1, d2, d3, d4, ncol = 2)

# ==============================================================================
# 5. SAVE OUTPUTS (dated) AND APPEND RUN HISTORY
# ==============================================================================
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(summary_table,  file.path(out_dir, paste0("table1_evaluations_needed_", run_date, ".csv")),  row.names = FALSE)
write.csv(matched_table,  file.path(out_dir, paste0("table2_cleared_by_pool_", run_date, ".csv")),     row.names = FALSE)
write.csv(sensitivity_df, file.path(out_dir, paste0("donor_delta_sensitivity_", run_date, ".csv")),    row.names = FALSE)
# Headline table: donors and recipients with 95% credible intervals
ci <- function(v, scale = 1, d = 1) c(Mean = mean(v) * scale, Low95 = unname(quantile(v, 0.025)) * scale, High95 = unname(quantile(v, 0.975)) * scale)
mk_row <- function(group, scenario, data_used, p, need) {
  pr <- ci(p, 100); nd <- ci(need); pt <- ci(need / annual_transplants)
  data.frame(Group = group, Scenario = scenario, Data_used = data_used,
             Conversion_rate_pct_mean = round(pr["Mean"], 1), Conversion_rate_pct_low95 = round(pr["Low95"], 1), Conversion_rate_pct_high95 = round(pr["High95"], 1),
             Conversion_rate_pct_95CrI = sprintf("%.1f (%.1f - %.1f)", pr["Mean"], pr["Low95"], pr["High95"]),
             Evaluations_needed_mean = round(nd["Mean"], 1), Evaluations_needed_low95 = round(nd["Low95"]), Evaluations_needed_high95 = round(nd["High95"]),
             Evaluations_needed_95CrI = sprintf("%.0f (%.0f - %.0f)", nd["Mean"], nd["Low95"], nd["High95"]),
             Avg_evaluated_per_transplant_mean = round(pt["Mean"], 2), Avg_evaluated_per_transplant_low95 = round(pt["Low95"], 2), Avg_evaluated_per_transplant_high95 = round(pt["High95"], 2),
             Avg_evaluated_per_transplant_95CrI = sprintf("%.2f (%.2f - %.2f)", pt["Mean"], pt["Low95"], pt["High95"]),
             Target_transplants = annual_transplants, row.names = NULL)
}
donor_data_txt <- sprintf("%s: %d evaluated, %d donated", "KNH historical", knh_evaluated, knh_donated)
if (sha_donor_evaluated > 0) donor_data_txt <- paste0(donor_data_txt, sprintf("; SHA donors: %d evaluated, %d donated", sha_donor_evaluated, sha_donor_donated))
recip_data_txt <- sprintf("SHA recipients: %d evaluated, %d approved", sha_recip_evaluated, sha_recip_approved)
if (hist_recip_evaluated > 0) recip_data_txt <- paste0(recip_data_txt, sprintf("; historical: %d evaluated, %d approved", hist_recip_evaluated, hist_recip_approved))
headline_table <- rbind(
  mk_row("Donors",     "Full weight, all donor data",          donor_data_txt, sim$p_Donor_KNH_Full,   sim$Donors_KNH_Full),
  mk_row("Donors",     sprintf("Historical discounted (delta = %.2f) - recommended", delta), donor_data_txt, sim$p_Donor_Discounted, sim$Donors_Discounted),
  mk_row("Recipients", "SHA programme data",                   recip_data_txt, sim$p_Recipient_SHA,    sim$Recipients_SHA)
)
print(headline_table[, c("Group", "Scenario", "Conversion_rate_pct_95CrI", "Avg_evaluated_per_transplant_95CrI", "Evaluations_needed_95CrI")], row.names = FALSE)
rec <- headline_table[2, ]; rcp <- headline_table[3, ]
cat(sprintf("\nAVERAGE PER TRANSPLANT: %s donors evaluated per recipient transplanted (95%% CrI %.2f - %.2f); %s recipients evaluated per transplant.\n",
            sprintf("%.2f", rec$Avg_evaluated_per_transplant_mean), rec$Avg_evaluated_per_transplant_low95, rec$Avg_evaluated_per_transplant_high95,
            sprintf("%.2f", rcp$Avg_evaluated_per_transplant_mean)))
write.csv(headline_table, file.path(out_dir, paste0("donor_recipient_estimates_95CrI_", run_date, ".csv")), row.names = FALSE)
write.csv(scenario_table, file.path(out_dir, paste0("scenarios_40_to_150_transplants_per_year_", run_date, ".csv")), row.names = FALSE)
ggsave(file.path(out_dir, paste0("scenarios_40_to_150_transplants_per_year_", run_date, ".png")), g_scen, width = 9, height = 5.5, dpi = 300)
write.csv(donors_per_recipient, file.path(out_dir, paste0("donors_evaluated_per_recipient_distribution_", run_date, ".csv")), row.names = FALSE)
write.csv(diagnostics_summary, file.path(out_dir, paste0("diagnostics_summary_", run_date, ".csv")), row.names = FALSE)

ggsave(file.path(out_dir, paste0("projection_plots_", run_date, ".png")),
       grid.arrange(g1, g2, ncol = 1, heights = c(1, 1.25)), width = 10, height = 9, dpi = 300)
ggsave(file.path(out_dir, paste0("diagnostic_plots_", run_date, ".png")),
       grid.arrange(d1, d2, d3, d4, ncol = 2), width = 11, height = 7, dpi = 300)

get_row <- function(q) summary_table[summary_table$Quantity == q, ]
history_row <- data.frame(
  run_date = as.character(Sys.Date()),
  delta = delta, seed = 2026, n_sim = n_sim_years,
  donors_evaluated = knh_evaluated + sha_donor_evaluated,
  donors_completed = knh_donated + sha_donor_donated,
  recipients_evaluated = sha_recip_evaluated + hist_recip_evaluated,
  recipients_approved  = sha_recip_approved + hist_recip_approved,
  donor_post_alpha = donor_alpha, donor_post_beta = donor_beta,
  recip_post_alpha = recip_alpha, recip_post_beta = recip_beta,
  donors_needed_mean = get_row("Donors_Discounted")$Mean,
  donors_needed_low95 = get_row("Donors_Discounted")$Low95,
  donors_needed_high95 = get_row("Donors_Discounted")$High95,
  recipients_needed_mean = get_row("Recipients_SHA")$Mean,
  recipients_needed_low95 = get_row("Recipients_SHA")$Low95,
  recipients_needed_high95 = get_row("Recipients_SHA")$High95
)
hist_file <- file.path(out_dir, "run_history.csv")
if (file.exists(hist_file)) {
  old_hist <- read.csv(hist_file, stringsAsFactors = FALSE)
  old_hist <- old_hist[old_hist$run_date != as.character(Sys.Date()), ]   # one row per day, latest wins
  history_row <- rbind(old_hist, history_row)
}
write.csv(history_row, hist_file, row.names = FALSE)
cat("\nOutputs saved to", out_dir, "(run history updated)\n")

