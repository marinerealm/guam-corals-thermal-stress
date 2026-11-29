# =============================================================================
# 02_pam_assignment.R
# Assigns every night-time Diving-PAM II shot (11-17 March) to species, tank
# and colony, and averages the readings of each fragment on each night.
#
# Run from the scripts/ directory:  Rscript 02_pam_assignment.R
#
# Inputs : data/raw/pam/VK-1.csv, VK-2.csv, VK-3.csv  (instrument exports)
# Outputs: data/processed/PAM_night_readings.csv   one row per shot
#          data/processed/PAM_fragment_night.csv   one row per fragment-night
#          results/tables/PAM_blocks.csv           one row per measured block
#
# HOW THE READINGS WERE TAKEN
#   Colonies were numbered 1-4 within each species and always measured in that
#   order, with two to three readings per fragment. The control fragments of a
#   species were measured before the heated fragments. On 11-13 March each
#   species was measured in both tanks before moving to the next species
#   (one blank shot between species). From 14 March the whole control tank
#   was measured first and then the whole heated tank (one blank between
#   species, two blanks between tanks). Species order: Acropora, Pavona,
#   Sclerophytum.
#
# RULES
#   1. A shot is a blank if Y(II) is "-" or F < 50 (background level; the
#      probe was not on tissue). Blanks are not readings.
#   2. Each night is divided into the blocks listed in BLOCKS below.
#   3. Within a block, the non-blank shots are divided into equal runs, one
#      per live colony, in colony order. If the shots do not divide evenly,
#      the run boundaries are placed at the longest pauses between shots.
#   4. Two blocks are split explicitly (OVERRIDE), for the reasons given there.
#   5. A reading is used if 0.15 <= Fv/Fm <= 0.80. A fragment's value on a
#      night is the mean of its usable readings.
#
# SCLEROPHYTUM COLONIES ALIVE (from the number of shots per night)
#   Control: 3 colonies 11-15 March (1, 2, 3), 2 from 16 March (1, 2).
#   Heated : 4 colonies 11-12 March (1-4), 3 from 13 March (1, 2, 3),
#            2 on 17 March (1, 2).
#   Colonies 1 and 2 survived in both tanks (qPCR samples SC1, SC2, ST1, ST2).
#   Colony 4 had no control fragment from the start of measurements; in the
#   heated tank it received only two readings a night and gave the lowest
#   value before it died after 12 March. The third surviving colony in each
#   tank is therefore taken to be colony 3.
# =============================================================================

source("00_common.R")

# ---- 1. read the raw instrument exports --------------------------------------
read_vk <- function(f){
  x <- readLines(f, encoding = "latin1")
  x <- x[grepl(';"FO";', x, fixed = TRUE)]
  p <- strsplit(gsub('"', "", x), ";", fixed = TRUE)
  tibble(Date = vapply(p, `[`, "", 4), Time = vapply(p, `[`, "", 5),
         Shot = as.integer(vapply(p, `[`, "", 7)),
         F = as.integer(vapply(p, `[`, "", 8)), Fm = as.integer(vapply(p, `[`, "", 9)),
         Y = vapply(p, `[`, "", 11))
}
shots <- purrr::map_dfr(file.path(DIR_RAW, "pam", paste0("VK-", 1:3, ".csv")), read_vk) |>
  arrange(Shot)

NIGHT_START <- c("2025-03-11" = "19:04:50", "2025-03-12" = "18:55:10",
                 "2025-03-13" = "18:52:44", "2025-03-14" = "19:19:21",
                 "2025-03-15" = "19:10:41", "2025-03-16" = "19:07:16",
                 "2025-03-17" = "19:11:21")
night <- shots |>
  filter(Date %in% names(NIGHT_START)) |>
  filter(Time >= NIGHT_START[Date], Time <= "20:30:00") |>
  mutate(DT = as.POSIXct(paste(Date, Time), tz = TZ)) |>
  group_by(Date) |> mutate(Gap_s = c(0, diff(as.numeric(DT)))) |> ungroup() |>
  mutate(Blank = Y == "-" | F < 50,
         FvFm  = suppressWarnings(as.numeric(ifelse(Y == "-", NA, Y))),
         Valid = !Blank & !is.na(FvFm) & FvFm >= 0.15 & FvFm <= 0.80)

# ---- 2. blocks: first shot, content, tank ------------------------------------
BLOCKS <- tribble(
  ~Date,        ~Start,     ~Content,                ~Tank,
  "2025-03-11", "19:04:50", "Acropora",              "C+H",
  "2025-03-11", "19:08:33", "Pavona",                "C+H",
  "2025-03-11", "19:13:37", "Sclerophytum",          "C+H",
  "2025-03-12", "18:55:10", "Acropora",              "C+H",  # 5 + 19 shots; the double blank after shot 5 is a mis-point
  "2025-03-12", "18:58:53", "Pavona",                "C+H",
  "2025-03-12", "19:01:52", "Sclerophytum",          "C+H",
  "2025-03-13", "18:52:44", "Acropora",              "C+H",
  "2025-03-13", "18:57:15", "Pavona",                "C+H",
  "2025-03-13", "19:05:16", "Sclerophytum",          "C+H",
  "2025-03-14", "19:19:21", "Acropora",              "C",
  "2025-03-14", "19:21:18", "Pavona",                "C",
  "2025-03-14", "19:23:43", "Sclerophytum",          "C",
  "2025-03-14", "19:25:50", "Acropora",              "H",    # tank change marked by a 51 s pause, no blank
  "2025-03-14", "19:28:00", "Pavona",                "H",
  "2025-03-14", "19:30:58", "Sclerophytum",          "H",
  "2025-03-15", "19:10:41", "Acropora",              "C",
  "2025-03-15", "19:12:07", "Pavona+Sclerophytum",   "C",    # no blank between the two species
  "2025-03-15", "19:14:35", "Acropora",              "H",
  "2025-03-15", "19:16:10", "Pavona",                "H",    # single blank after shot 3 is a mis-point
  "2025-03-15", "19:17:57", "Sclerophytum",          "H",
  "2025-03-16", "19:07:16", "Acropora",              "C",
  "2025-03-16", "19:09:02", "Pavona",                "C",
  "2025-03-16", "19:11:17", "Sclerophytum",          "C",
  "2025-03-16", "19:13:25", "Acropora",              "H",
  "2025-03-16", "19:15:08", "Pavona",                "H",
  "2025-03-16", "19:17:43", "Sclerophytum",          "H",
  "2025-03-17", "19:11:21", "Acropora",              "C",
  "2025-03-17", "19:12:37", "Pavona",                "C",
  "2025-03-17", "19:14:29", "Sclerophytum",          "C",
  "2025-03-17", "19:15:54", "Acropora",              "H",
  "2025-03-17", "19:17:56", "Pavona",                "H",
  "2025-03-17", "19:19:36", "Sclerophytum",          "H"
) |> group_by(Date) |> mutate(Block = row_number()) |> ungroup()

SCL_ALIVE <- list(C = c(`11` = 3, `12` = 3, `13` = 3, `14` = 3, `15` = 3, `16` = 2, `17` = 2),
                  H = c(`11` = 4, `12` = 4, `13` = 3, `14` = 3, `15` = 3, `16` = 3, `17` = 2))
scl_labels <- function(k) switch(as.character(k), `4` = c("1","2","3","4"),
                                 `3` = c("1","2","3"), `2` = c("1","2"))

slots_for <- function(content, tank, day){
  tanks <- if (tank == "C+H") c("C","H") else tank
  out <- list()
  for (t in tanks) for (s in strsplit(content, "+", fixed = TRUE)[[1]]) {
    lab <- if (s == "Sclerophytum") scl_labels(SCL_ALIVE[[t]][[day]]) else c("1","2","3","4")
    out[[length(out) + 1]] <- tibble(Species = s, Tank = t, Colony = lab)
  }
  bind_rows(out)
}

# Explicit splits (run lengths in shots, and the fragment each run belongs to)
OVERRIDE <- list(
  # 19 shots = six clear groups of three plus one single shot: 7 of the 8
  # fragments were measured. The single shot could be heated colony 3 or 4
  # and is not used.
  "2025-03-12_2" = list(sizes = c(3,3,3,3,3,3,1),
    slots = tibble(Species = "Pavona", Tank = c(rep("C",4), "H","H","H"),
                   Colony = c("1","2","3","4","1","2","3 or 4"))),
  # No blank between Pavona and Sclerophytum. The first 12 shots are the four
  # Pavona colonies x 3 (two failed 0.000 shots included); the last 5 fall in
  # three pause-separated clusters (2, 1, 2) = the three live Sclerophytum.
  "2025-03-15_2" = list(sizes = c(3,3,3,3,2,1,2),
    slots = tibble(Species = c(rep("Pavona",4), rep("Sclerophytum",3)), Tank = "C",
                   Colony = c("1","2","3","4","1","2","3")))
)

# all ways of dividing n shots into k runs whose lengths differ by at most 1,
# in the same order as the Python check script (lexicographic on run lengths)
equal_splits <- function(n, k){
  lo <- n %/% k; r <- n - lo * k
  if (r == 0) return(list(rep(lo, k)))
  pos <- combn(k, r, simplify = FALSE)
  out <- lapply(pos, function(p){ s <- rep(lo, k); s[p] <- lo + 1; s })
  out[order(sapply(out, paste, collapse = ","))]
}

night <- night |> left_join(BLOCKS |> select(Date, Start, Block), by = "Date",
                            relationship = "many-to-many") |>
  filter(Time >= Start) |> group_by(Date, Shot) |> slice_max(Block, n = 1) |> ungroup() |>
  select(-Start)

assigned <- list(); block_log <- list()
for (i in seq_len(nrow(BLOCKS))) {
  b <- BLOCKS[i, ]; day <- substr(b$Date, 9, 10)
  x <- night |> filter(Date == b$Date, Block == b$Block, !Blank) |> arrange(Shot)
  gaps <- c(0, diff(as.numeric(x$DT)))
  key <- paste0(b$Date, "_", b$Block)
  if (!is.null(OVERRIDE[[key]])) {
    sizes <- OVERRIDE[[key]]$sizes; sl <- OVERRIDE[[key]]$slots; n_alt <- NA
    stopifnot(sum(sizes) == nrow(x))
  } else {
    sl <- slots_for(b$Content, b$Tank, day)
    cand <- equal_splits(nrow(x), nrow(sl))
    score <- sapply(cand, function(s) sum(gaps[cumsum(s)[-length(s)] + 1]))
    sizes <- cand[[which(score == max(score))[1]]]; n_alt <- length(cand)
  }
  idx <- rep(seq_along(sizes), sizes)
  assigned[[i]] <- bind_cols(x |> select(Date, Shot), sl[idx, ])
  block_log[[i]] <- tibble(Date = b$Date, Block = b$Block, First_shot = b$Start,
                           Content = b$Content, Tank = b$Tank, Shots = nrow(x),
                           Fragments = length(sizes), Split = paste(sizes, collapse = "-"),
                           Possible_splits = n_alt)
}
assigned <- bind_rows(assigned)
readings <- night |> left_join(assigned, by = c("Date", "Shot")) |>
  mutate(Tank = recode(Tank, C = "Control", H = "Heat")) |>
  select(Date, Time, Shot, Gap_s, F, Fm, Y, Blank, Valid, Block, Species, Tank, Colony)
write_csv(readings, file.path(DIR_PROC, "PAM_night_readings.csv"), na = "")
write_csv(bind_rows(block_log), file.path(DIR_TAB, "PAM_blocks.csv"), na = "")

# One value per fragment per night: the mean of its usable readings. The median
# and the first reading are kept for the sensitivity analysis (Table S6).
frag <- readings |>
  filter(Valid, !is.na(Colony), Colony != "3 or 4") |>
  mutate(y = as.numeric(Y)) |> arrange(Shot) |>
  group_by(Date, Species, Tank, Colony) |>
  summarise(n_readings = n(), FvFm = mean(y), FvFm_median = median(y),
            FvFm_first = first(y), .groups = "drop")
write_csv(frag, file.path(DIR_PROC, "PAM_fragment_night.csv"))

cat(sprintf("Night shots: %d | blanks: %d | usable readings: %d | fragment-nights: %d\n",
            nrow(readings), sum(readings$Blank), sum(readings$Valid), nrow(frag)))
print(as.data.frame(bind_rows(block_log)))
