# =============================================================================
# 04_qpcr_analysis.R
# Symbiont abundance at the end of warming, compared within colonies.
# Each colony gave one fragment to the control tank and one to the heated tank
# (AC1/AT1 = Acropora colony 1, and so on). For each colony and target:
#   dCq  = Cq(target) - Cq(host reference Cni_ACTB), per fragment
#   ddCq = dCq(heated fragment) - dCq(control fragment of the same colony)
#   fold change = 2^-ddCq
# Species means are taken on the ddCq scale and back-transformed.
# Descriptive only: no inferential test is applied. With two colonies for
# Sclerophytum, and two pairs for Acropora Endozoicomonas, a test would carry
# almost no information.
#
# Run from scripts/:  Rscript 04_qpcr_analysis.R
# Outputs: Table 1 (results/tables/Table1_qPCR_fold_change.csv), Figure 5,
#          results/reports/qPCR_report.txt
# =============================================================================

source("00_common.R")
sink(file.path(DIR_REP, "qPCR_report.txt"), split = TRUE)

REF_GENE <- "Cni_ACTB"
TARGETS  <- c("Endozoicomonas", "Cladocopium", "Durusdinium")
MAX_TECH_DIFF <- 0.5   # technical replicates differing by more than this are flagged (and kept)
CQ_WARN       <- 32    # above this: approaching the limit of quantification (flagged, kept)

raw <- read_csv(file.path(DIR_RAW, "qpcr", "qPCR_Cq_values.csv"), show_col_types = FALSE) |>
  mutate(Cq = suppressWarnings(as.numeric(Cq)))
tech <- raw |> filter(!is.na(Cq)) |>
  group_by(Sample_ID, Species, Treatment, Target) |>
  summarise(n_tech = n(), range_Cq = diff(range(Cq)), Cq = mean(Cq), .groups = "drop")

cat("Technical replicates differing by more than 0.5 Cq (kept):", sum(tech$range_Cq > MAX_TECH_DIFF),
    "of", nrow(tech), "sample-target combinations\n")
cat("Samples with no amplification for a target:\n")
print(as.data.frame(raw |> group_by(Sample_ID, Target) |> summarise(ok = any(!is.na(Cq)), .groups = "drop") |>
                      filter(!ok)))

ref <- tech |> filter(Target == REF_GENE) |> select(Sample_ID, Cq_ref = Cq)
d <- tech |> filter(Target %in% TARGETS) |> left_join(ref, by = "Sample_ID") |>
  mutate(dCq = Cq - Cq_ref, Colony = sub("^..", "", Sample_ID))
pairs <- d |> select(Species, Target, Colony, Treatment, dCq, Cq) |>
  pivot_wider(names_from = Treatment, values_from = c(dCq, Cq)) |>
  filter(!is.na(dCq_Control), !is.na(dCq_Heat)) |>
  mutate(ddCq = dCq_Heat - dCq_Control, FC = 2^(-ddCq),
         nearLOQ = pmax(Cq_Control, Cq_Heat) > CQ_WARN,
         Species = factor(Species, levels = sp_levels),
         Target = factor(Target, levels = TARGETS))

cat("\nPer-colony pairs:\n")
print(as.data.frame(pairs |> arrange(Target, Species, Colony) |>
  mutate(across(where(is.numeric), \(x) round(x, 2)))))

T1 <- pairs |> group_by(Target, Species) |>
  summarise(n = n(), mean_ddCq = mean(ddCq), FC_mean = 2^(-mean(ddCq)),
            per_colony = paste(sprintf("%s: %.2f", Colony, FC), collapse = "; "),
            Cq_range = sprintf("%.1f-%.1f", min(c(Cq_Control, Cq_Heat)), max(c(Cq_Control, Cq_Heat))),
            nearLOQ = any(nearLOQ), .groups = "drop") |>
  arrange(Target, Species)
cat("\nTable 1:\n"); print(as.data.frame(T1 |> mutate(across(where(is.numeric), \(x) round(x, 2)))))
write_csv(T1 |> mutate(across(where(is.numeric), \(x) round(x, 2))),
          file.path(DIR_TAB, "Table1_qPCR_fold_change.csv"))
sink()

# ---- Figure 5 ---------------------------------------------------------------
pm <- pairs |> group_by(Target, Species) |> summarise(FC = 2^(-mean(ddCq)), n = n(), .groups = "drop")
off <- c(`1` = -0.15, `2` = -0.05, `3` = 0.05, `4` = 0.15)
pairs <- pairs |> mutate(x = as.numeric(Species) + off[Colony])
fig5 <- ggplot(pairs) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_segment(data = pm, aes(x = as.numeric(Species) - 0.28, xend = as.numeric(Species) + 0.28,
                              y = FC, yend = FC), linewidth = 0.9, colour = "grey20") +
  geom_point(aes(x, FC, colour = Species, shape = Colony), size = 2.8, stroke = 1) +
  geom_text(data = pm, aes(x = as.numeric(Species), y = 0.05, label = paste0("n = ", n)),
            size = 3.2, colour = "grey40") +
  facet_wrap(~ Target) +
  scale_colour_manual(values = sp_cols, guide = "none") +
  scale_shape_manual(values = c(`1` = 16, `2` = 17, `3` = 15, `4` = 18), labels = paste("Colony", 1:4)) +
  scale_x_continuous(breaks = 1:3, labels = sp_axis_labels_2line(), limits = c(0.6, 3.4)) +
  scale_y_continuous(trans = "log2", breaks = 2^(-4:4), labels = c("1/16","1/8","1/4","1/2","1","2","4","8","16"),
                     limits = c(0.045, 16)) +
  labs(x = NULL, y = expression("Fold change, heated vs control fragment (2"^{-Delta*Delta*"Cq"}*")")) +
  theme_pub(11) + theme(axis.text.x = element_text(size = 9.5, lineheight = 1.1),
                        panel.grid.major.x = element_blank())
save_fig(fig5, "Figure5_qPCR_fold_change", 10, 4.8)

cat("\n--- VERIFICATION against the manuscript ---\n")
check("Sclerophytum Endozoicomonas, mean fold change",
      round(T1$FC_mean[T1$Target == "Endozoicomonas" & T1$Species == "Sclerophytum"], 2), PUB$qpcr_endo_scl, 0.005)
check("Acropora Durusdinium, mean fold change",
      round(T1$FC_mean[T1$Target == "Durusdinium" & T1$Species == "Acropora"], 2), PUB$qpcr_duru_acr, 0.005)
cat("04_qpcr_analysis.R complete.\n")
