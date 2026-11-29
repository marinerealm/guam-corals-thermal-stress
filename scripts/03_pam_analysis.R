# =============================================================================
# 03_pam_analysis.R — dark-adapted photosynthetic efficiency (Fv/Fm)
#
# READS   data/processed/PAM_fragment_night.csv  (written by 02_pam_assignment.R)
#         data/raw/pam/PAM_10Mar.csv              (10 March readings, tank only)
#         results/tables/dose_by_night.csv        (written by 01_logger_analysis.R)
# WRITES  results/tables/TableS2_descriptive.csv
#         results/tables/TableS3_prewarming_pairs.csv
#         results/tables/TableS4_difference_by_colony_night.csv
#         results/tables/TableS5_difference_by_night.csv
#         results/tables/TableS6_sensitivity.csv
#         results/tables/TableS7_night_interaction.csv
#         results/reports/PAM_report.txt          (every Fv/Fm value in the text)
#         results/figures/Figure2_FvFm_by_night.*
#         results/figures/Figure3_heated_minus_control.*
#         results/figures/Figure4_difference_vs_heat.*
#
# DESIGN
#   Each colony gave one fragment to the control tank and one to the heated
#   tank. A fragment's value on a night is the mean of its usable readings.
#   The effect of warming on a colony is its heated fragment minus its control
#   fragment, on the same night. Colonies are the replicates.
#
# TEST
#   Paired t-test per species on the colony means over the warming nights
#   (12-16 March). Null hypothesis: the heated and control fragments of a
#   colony do not differ. With one tank per treatment, a difference cannot be
#   separated from any other difference between the two tanks; the manuscript
#   says so. Nothing else is tested: species are compared descriptively.
#
# PAIRED SET
#   A colony enters a night's comparison only if both of its fragments were
#   measured that night. Sclerophytum colony 3 is paired on 11-15 March;
#   Sclerophytum colony 4 (heated tank only, 11-12 March) and Pavona colonies
#   3-4 on 12 March (heated fragments not measured) cannot be paired.
#   Tank means (Figure 2, Table S2) use every fragment of a colony alive in
#   both tanks, so the two Pavona control fragments of 12 March are included.
#
# Run from scripts/ after 01 and 02:  Rscript 03_pam_analysis.R
# =============================================================================

source("00_common.R")

frag <- read_csv(file.path(DIR_PROC, "PAM_fragment_night.csv"), show_col_types = FALSE,
                 col_types = cols(Colony = col_character())) |>
  filter(Colony %in% c("1", "2", "3", "4")) |>
  mutate(Species = factor(Species, levels = sp_levels))
h10 <- read_csv(file.path(DIR_RAW, "pam", "PAM_10Mar.csv"), show_col_types = FALSE) |>
  mutate(Species = factor(Species, levels = sp_levels))
dose <- read_csv(file.path(DIR_TAB, "dose_by_night.csv"), show_col_types = FALSE)
tS1  <- read_csv(file.path(DIR_TAB, "TableS1_nightly_temperature.csv"), show_col_types = FALSE)
DOSE <- setNames(round(dose$Dose, 2), as.character(dose$Date))
DOSE["2025-03-11"] <- 0            # that night's readings preceded the heater

WARM <- as.Date("2025-03-12") + 0:4
LATE <- as.Date("2025-03-14") + 0:2
D11  <- as.Date("2025-03-11"); D17 <- as.Date("2025-03-17")
fmt  <- function(x, d = 3) sub("^-", "\u2212", sprintf(paste0("%+.", d, "f"), x))

# ---- pairs ------------------------------------------------------------------
pairs_of <- function(value = "FvFm")
  frag |> select(Date, Species, Colony, Tank, v = all_of(value)) |>
    pivot_wider(names_from = Tank, values_from = v) |>
    filter(!is.na(Control), !is.na(Heat)) |>
    mutate(Diff = Heat - Control)
P <- pairs_of("FvFm")
paired_set <- P |> select(Date, Species, Colony)
colony_mean <- function(P, dates) P |> filter(Date %in% dates) |>
  group_by(Species, Colony) |> summarise(Diff = mean(Diff), nights = n(), .groups = "drop")
ptest <- function(cm) cm |> group_by(Species) |> group_modify(function(d, k){
  tt <- t.test(d$Diff)
  tibble(n = nrow(d), mean = mean(d$Diff), lo = tt$conf.int[1], hi = tt$conf.int[2],
         t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value,
         lowest = min(d$Diff), highest = max(d$Diff))
}) |> ungroup()

sink(file.path(DIR_REP, "PAM_report.txt"), split = TRUE)
cat("=====================================================================\n")
cat(" PHOTOSYNTHETIC EFFICIENCY REPORT  ", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
cat("=====================================================================\n")
cat("Effect = heated fragment minus control fragment of the same colony (Fv/Fm).\n\n")

cat("--- Colonies paired on each night ---\n")
print(as.data.frame(count(P, Species, Date) |> pivot_wider(names_from = Date, values_from = n)))

W  <- colony_mean(P, WARM)
TT <- ptest(W)
cat("\n--- Warming period 12-16 March: colony means ---\n")
print(as.data.frame(W |> mutate(Diff = round(Diff, 4))))
cat("\n--- Paired t-test per species (n = colonies) ---\n")
cat("Null hypothesis: heated and control fragments of a colony do not differ.\n")
print(as.data.frame(TT |> mutate(across(where(is.numeric), \(x) signif(x, 3)))))
cat(sprintf("\nHighest Pavona colony %.4f; lowest Acropora colony %.4f\n",
            max(W$Diff[W$Species == "Pavona"]), min(W$Diff[W$Species == "Acropora"])))

for (lab in c("pre-warming 11 March", "14-16 March", "recovery 17 March")) {
  dates <- switch(lab, "pre-warming 11 March" = D11, "14-16 March" = LATE, "recovery 17 March" = D17)
  cat(sprintf("\n--- %s: colony values and species summary ---\n", lab))
  cm <- colony_mean(P, dates)
  print(as.data.frame(cm |> mutate(Diff = round(Diff, 4))))
  print(as.data.frame(cm |> group_by(Species) |> summarise(n = n(), mean = round(mean(Diff), 4),
    lowest = round(min(Diff), 4), highest = round(max(Diff), 4), .groups = "drop")))
}

cat("\n--- Absolute Fv/Fm on 11 March, paired fragments, both tanks ---\n")
abs11 <- frag |> semi_join(paired_set, by = c("Date", "Species", "Colony")) |>
  filter(Date == D11) |> group_by(Species, Tank) |>
  summarise(n = n(), mean = round(mean(FvFm), 3), .groups = "drop")
print(as.data.frame(abs11))
print(as.data.frame(frag |> semi_join(paired_set, by = c("Date", "Species", "Colony")) |>
  filter(Date == D11) |> group_by(Species) |> summarise(n = n(), mean = round(mean(FvFm), 3))))

cat("\n--- Species mean of heated minus control, by night (Table S5, Figure 4) ---\n")
S5 <- P |> group_by(Date, Species) |>
  summarise(n = n(), mean = mean(Diff), se = sd(Diff) / sqrt(n()), lowest = min(Diff),
            highest = max(Diff), .groups = "drop")
print(as.data.frame(S5 |> mutate(across(c(mean, se, lowest, highest), \(x) round(x, 3)))))

cat("\n--- Control and heated tank means by night (Figure 2) ---\n")
# Tank means (Figure 2, Table S2) use every fragment of a colony that was alive in
# both tanks: Sclerophytum colony 4 (no control fragment) and the heated fragment
# of Sclerophytum colony 3 after its control fragment died are left out.
excluded <- function(d) d$Species == "Sclerophytum" &
  (d$Colony == "4" | (d$Colony == "3" & d$Date >= as.Date("2025-03-16")))
fr_set <- frag[!excluded(frag), ]
tank_m <- bind_rows(
  fr_set |> select(Species, Tank, Date, FvFm),
  h10 |> select(Species, Tank, Date, FvFm)) |>
  group_by(Species, Tank, Date) |>
  summarise(n = n(), mean = mean(FvFm), se = sd(FvFm) / sqrt(n()), .groups = "drop")
print(as.data.frame(tank_m |> mutate(across(c(mean, se), \(x) round(x, 3)))))

cat("\n--- Repeated readings on one fragment ---\n")
rd <- read_csv(file.path(DIR_PROC, "PAM_night_readings.csv"), show_col_types = FALSE,
               col_types = cols(Colony = col_character())) |>
  filter(!Blank, !is.na(Colony), Colony != "3 or 4") |> arrange(Shot) |>
  group_by(Date, Species, Tank, Colony) |> filter(n() >= 3, all(Valid[1:3])) |>
  summarise(first = as.numeric(Y[1]), rest = mean(as.numeric(Y[2:3])), .groups = "drop")
cat(sprintf("Fragments with three usable readings: %d; first reading minus mean of the\n", nrow(rd)))
cat(sprintf("next two: mean %.3f, median %.3f\n", mean(rd$first - rd$rest), median(rd$first - rd$rest)))

cat("\n--- Cumulative excess heat and nightly elevation, 11-16 March ---\n")
d6 <- as.character(D11 + 0:5)
elev6 <- c(0, tS1$Elevation[match(d6[-1], as.character(tS1$Date))])
cat(sprintf("r = %.2f (11 March elevation taken as 0: readings preceded the heater)\n",
            cor(DOSE[d6], elev6)))

# ---- Table S6: sensitivity ---------------------------------------------------
cat("\n--- Table S6: sensitivity of the warming-period result ---\n")
pre <- P |> filter(Date == D11) |> select(Species, Colony, Pre = Diff)
variants <- list(
  "Primary: mean of each fragment's readings"   = colony_mean(P, WARM),
  "Median of each fragment's readings"           = colony_mean(pairs_of("FvFm_median"), WARM),
  "First reading of each fragment only"          = colony_mean(pairs_of("FvFm_first"), WARM),
  "Corrected for each pair's 11 March difference" = colony_mean(P, WARM) |>
      inner_join(pre, by = c("Species", "Colony")) |> mutate(Diff = Diff - Pre),
  "Sclerophytum colony 3 excluded"               = colony_mean(P, WARM) |>
      filter(!(Species == "Sclerophytum" & Colony == "3")))
S6 <- purrr::imap_dfr(variants, function(cm, nm) ptest(cm) |> mutate(Analysis = nm)) |>
  mutate(cell = sprintf("%s (p = %.3f)", fmt(mean), p))
print(as.data.frame(S6 |> select(Analysis, Species, n, mean, p) |>
  mutate(across(c(mean, p), \(x) round(x, 4)))))
write_csv(S6 |> select(Analysis, Species, n, mean, lo, hi, t, df, p) |>
            mutate(across(c(mean, lo, hi, t, p), \(x) signif(x, 4))),
          file.path(DIR_TAB, "TableS6_sensitivity.csv"))

# ---- Table S7: does the difference change across warming nights? -------------
# Two-way repeated-measures ANOVA, tank and night within colony. With colony as
# the subject, the tank x night interaction equals a one-way repeated-measures
# ANOVA on the nightly heated-minus-control differences. Null hypothesis: the
# difference is the same on every warming night. Greenhouse-Geisser corrected.
# Every colony must be present on every night, so Pavona uses 13-16 March
# (colonies 3 and 4 not measured heated on 12 March) and Sclerophytum 12-15 March
# (colony 3 has no pair on 16 March).
cat("\n--- Table S7: tank x night, repeated-measures ANOVA (Greenhouse-Geisser) ---\n")
cat("Null hypothesis: the heated-minus-control difference is the same on every night.\n")
rm_nights <- list(Acropora = WARM, Pavona = WARM[-1], Sclerophytum = WARM[-length(WARM)])
S7 <- purrr::imap_dfr(rm_nights, function(nights, sp){
  D <- P |> filter(Species == sp, Date %in% nights) |>
    select(Colony, Date, Diff) |> pivot_wider(names_from = Date, values_from = Diff)
  D <- as.matrix(D[complete.cases(D), -1]); n <- nrow(D); k <- ncol(D)
  S <- cov(D %*% contr.poly(k))
  eps <- max(min(sum(diag(S))^2 / ((k - 1) * sum(S * S)), 1), 1 / (k - 1))
  gm  <- mean(D)
  ssN <- n * sum((colMeans(D) - gm)^2)
  ssE <- sum((D - rowMeans(D) - rep(colMeans(D), each = n) + gm)^2)
  df1 <- k - 1; df2 <- (k - 1) * (n - 1)
  Fv  <- (ssN / df1) / (ssE / df2)
  tm  <- t.test(rowMeans(D))
  tibble(Species = sp, Colonies = n, First_night = format(min(nights)), Last_night = format(max(nights)),
         F = Fv, df1 = df1, df2 = df2, epsilon = eps,
         p_uncorrected = pf(Fv, df1, df2, lower.tail = FALSE),
         p_GG = pf(Fv, df1 * eps, df2 * eps, lower.tail = FALSE),
         Tank_F = unname(tm$statistic)^2, Tank_df2 = n - 1, Tank_p = tm$p.value)
})
print(as.data.frame(S7 |> mutate(across(where(is.numeric), \(x) round(x, 4)))))
write_csv(S7 |> mutate(across(c(F, epsilon, p_uncorrected, p_GG, Tank_F, Tank_p), \(x) signif(x, 4))),
          file.path(DIR_TAB, "TableS7_night_interaction.csv"))
sink()

# ---- tables -------------------------------------------------------------------
phase_of <- function(d) case_when(d == D11 ~ "Pre-warming (11 March)",
                                  d <= as.Date("2025-03-16") ~ "Warming (12-16 March)",
                                  TRUE ~ "Recovery (17 March)")
S2 <- fr_set |> mutate(Phase = phase_of(Date)) |>
  group_by(Species, Tank, Colony, Phase) |>
  summarise(v = mean(FvFm), readings = sum(n_readings), .groups = "drop") |>
  group_by(Species, Tank, Phase) |>
  summarise(Fragments = n(), Mean = round(mean(v), 3), SD = round(sd(v), 3),
            Readings = sum(readings), .groups = "drop") |>
  mutate(Phase = factor(Phase, levels = c("Pre-warming (11 March)", "Warming (12-16 March)",
                                          "Recovery (17 March)"))) |>
  arrange(Species, Tank, Phase)
write_csv(S2, file.path(DIR_TAB, "TableS2_descriptive.csv"))

S3 <- P |> filter(Date == D11) |>
  transmute(Species, Colony, Control = round(Control, 3), Heated = round(Heat, 3),
            Difference = round(Diff, 3)) |> arrange(Species, Colony)
write_csv(S3, file.path(DIR_TAB, "TableS3_prewarming_pairs.csv"))

S4 <- P |> transmute(Species, Colony, Night = format(Date, "%d Mar"), Diff = round(Diff, 3)) |>
  pivot_wider(names_from = Night, values_from = Diff) |>
  left_join(W |> transmute(Species, Colony, `Mean 12-16 Mar` = round(Diff, 3)),
            by = c("Species", "Colony")) |> arrange(Species, Colony)
write_csv(S4, file.path(DIR_TAB, "TableS4_difference_by_colony_night.csv"), na = "")

write_csv(S5 |> mutate(Elevation = c(`2025-03-11` = 0, setNames(tS1$Elevation, as.character(tS1$Date)))[as.character(Date)],
                       Dose = DOSE[as.character(Date)]) |>
            mutate(across(c(mean, se, lowest, highest), \(x) round(x, 3))),
          file.path(DIR_TAB, "TableS5_difference_by_night.csv"))

# ---- Figure 2: Fv/Fm by night, control and heated -----------------------------
xl  <- as.character(as.Date("2025-03-10") + 0:7)
xlab <- c("10 Mar\n\u2013\n\u2013",
          sapply(xl[-1], function(d) sprintf("%s\n%s\n%.1f", format(as.Date(d), "%d Mar"),
                 sub("^-", "\u2212", sprintf("%+.1f", ELEV_MAP[d])), DOSE[d])))
xi  <- function(d) match(as.character(d), xl)
dx  <- c(Control = -0.12, Heat = 0.12)
band <- tibble(xmin = c(0.5, 2.5, 7.5), xmax = c(2.5, 7.5, 8.5),
               Phase = c("Baseline", "Thermal Stress", "Recovery"))
set.seed(1)
died <- function(sp, col) sp == "Sclerophytum" & col %in% c("3", "4")
pts <- frag |> left_join(paired_set |> mutate(inset = TRUE), by = c("Date", "Species", "Colony")) |>
  mutate(inset = !is.na(inset), open = died(as.character(Species), Colony),
         x = xi(Date) + dx[Tank] + runif(n(), -0.05, 0.05))
p10 <- h10 |> mutate(x = xi(Date) + dx[Tank] + runif(n(), -0.05, 0.05))
M   <- tank_m |> mutate(x = xi(Date) + dx[Tank])
rowlab <- tibble(Species = factor("Acropora", levels = sp_levels), x = 0.42,
                 y = c(0.2045, 0.1875, 0.1705), lab = c("Date", "\u0394T (\u00b0C)", "CEH (\u00b0C-d)"))
fig2 <- ggplot() +
  geom_rect(data = band, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = Phase),
            alpha = 0.7, show.legend = FALSE) +
  scale_fill_manual(values = phase_cols, guide = "none") +
  geom_text(data = band, aes(x = (xmin + xmax) / 2, y = 0.80, label = Phase), size = 3.1,
            fontface = "italic", colour = "grey35") +
  geom_point(data = filter(pts, !open), aes(x, FvFm, colour = Tank), size = 1.2, alpha = 0.45) +
  geom_point(data = filter(pts, open), aes(x, FvFm, colour = Tank), shape = 21, fill = "white",
             size = 1.5, stroke = 0.6) +
  geom_point(data = p10, aes(x, FvFm, colour = Tank), size = 1.2, alpha = 0.45) +
  geom_line(data = M, aes(x, mean, colour = Tank, group = Tank), linewidth = 0.8) +
  geom_errorbar(data = M, aes(x, ymin = mean - se, ymax = mean + se, colour = Tank),
                width = 0.12, linewidth = 0.6) +
  geom_point(data = M, aes(x, mean, colour = Tank), size = 2.6) +
  geom_text(data = rowlab, aes(x, y, label = lab), hjust = 1, size = 2.6, colour = "grey15") +
  scale_colour_manual(values = tank_cols[c("Control", "Heat")], labels = c("Control", "Heated")) +
  facet_wrap(~ Species, labeller = labeller(Species = sp_labeller)) +
  scale_x_continuous(breaks = 1:8, labels = unname(xlab), expand = expansion(add = 0.05)) +
  coord_cartesian(ylim = c(0.25, 0.82), clip = "off") +
  scale_y_continuous(breaks = seq(0.3, 0.8, 0.1)) +
  labs(x = NULL, y = LAB_FVFM_RAW) +
  theme_pub(11) +
  theme(axis.text.x = element_text(size = 7.3), panel.grid.major.x = element_blank(),
        plot.margin = margin(5.5, 5.5, 5.5, 38))
save_fig(fig2, "Figure2_FvFm_by_night", 13, 5.6)

# ---- Figure 3: heated minus control per colony, mean and 95% CI ----------------
off <- c(`1` = -0.18, `2` = -0.06, `3` = 0.06, `4` = 0.18)
W3 <- W |> mutate(x = as.numeric(Species) + off[Colony] - 0.08,
                  open = died(as.character(Species), Colony))
fig3 <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_errorbar(data = TT, aes(x = as.numeric(Species) + 0.32, ymin = lo, ymax = hi),
                width = 0.08, linewidth = 0.7, colour = "grey20") +
  geom_point(data = TT, aes(x = as.numeric(Species) + 0.32, y = mean), size = 3, colour = "grey20") +
  geom_point(data = filter(W3, !open), aes(x, Diff, colour = Species, shape = Colony),
             size = 2.8, stroke = 0.9) +
  geom_point(data = filter(W3, open), aes(x, Diff, colour = Species), shape = 0, size = 2.8, stroke = 1) +
  geom_text(data = TT, aes(x = as.numeric(Species) + 0.06, y = 0.16,
            label = sprintf("n = %d colonies\np = %.3f", n, p)), size = 3.2, lineheight = 0.95) +
  scale_colour_manual(values = sp_cols, guide = "none") +
  scale_shape_manual(values = c(`1` = 16, `2` = 17, `3` = 15, `4` = 18),
                     labels = paste("Colony", 1:4), drop = FALSE) +
  scale_x_continuous(breaks = 1:3, labels = sp_axis_labels_2line(), limits = c(0.6, 3.5)) +
  scale_y_continuous(limits = c(-0.12, 0.175), breaks = seq(-0.10, 0.15, 0.05),
                     labels = function(x) sub("^-", "\u2212", sprintf("%.2f", x))) +
  labs(x = NULL, y = expression(paste("Heated minus control ", italic(F)[v]/italic(F)[m],
                                      " (mean of 12\u201316 March)"))) +
  theme_pub(11) + theme(panel.grid.major.x = element_blank())
save_fig(fig3, "Figure3_heated_minus_control", 6.5, 5)

# ---- Figure 4: heated minus control against cumulative excess heat -------------
F4 <- S5 |> filter(Date <= as.Date("2025-03-16")) |>
  mutate(x = DOSE[as.character(Date)] + c(Acropora = -0.2, Pavona = 0, Sclerophytum = 0.2)[as.character(Species)])
fig4 <- ggplot(F4, aes(x, mean, colour = Species)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0, linewidth = 0.6) +
  geom_line(linewidth = 0.9) + geom_point(size = 2.6) +
  scale_colour_manual(values = sp_cols, labels = sp_axis_labels()) +
  scale_x_continuous(breaks = DOSE[d6], labels = sprintf("%.1f", DOSE[d6])) +
  scale_y_continuous(labels = function(x) sub("^-", "\u2212", sprintf("%.2f", x))) +
  labs(x = "Cumulative excess heat (\u00b0C-days)",
       y = expression(paste("Heated minus control ", italic(F)[v]/italic(F)[m]))) +
  theme_pub(11) + theme(panel.grid.major.x = element_blank())
save_fig(fig4, "Figure4_difference_vs_heat", 7, 4.6)

# ---- verification against the manuscript ----------------------------------------
cat("\n--- VERIFICATION against the manuscript ---\n")
check("warming difference, Acropora/Pavona/Sclerophytum", round(TT$mean, 3), PUB$pam_diff, 0.0005)
check("paired t-test p, Acropora/Pavona/Sclerophytum",    round(TT$p, 3),    PUB$pam_p,    0.0011)
check("tank x night p (GG), Acropora/Pavona/Sclerophytum", round(S7$p_GG, 3), PUB$pam_night_p, 0.0011)
cat("03_pam_analysis.R complete.\n")
