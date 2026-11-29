# Thermal stress experiment on three Guam corals, March 2025

Data and analysis code for the manuscript:

> Shimpi GG, Kim V, Bentlage B. *Endozoicomonas and Symbiodiniaceae abundance
> during short-term experimental warming in two hard corals and a soft coral.*
> Submitted to Access Microbiology.

Two hard corals, *Acropora* cf. *manni* and *Pavona decussata*, and the soft
coral *Sclerophytum* sp. were held in two outdoor flow-through tanks at the
University of Guam Marine Laboratory. Each of four colonies per species was
cut into two fragments, one placed in each tank. One tank was heated from
about 19:30 on 11 March 2025 until 17 March. Dark-adapted photosynthetic
efficiency (Fv/Fm) was measured nightly, seawater temperature and
illuminance were logged every 15 minutes, and symbiont abundance was
quantified by qPCR at the end of warming.

---

## Design in brief

**Paired fragments.** Every heated fragment has a control fragment from the
same colony. The response to warming is measured within colonies, as the
heated fragment minus the control fragment on the same night. Colonies are
the replicates: four per species, three for *Sclerophytum* sp. in the Fv/Fm
analysis and two in the qPCR analysis (see *Sclerophytum mortality* below).

**One tank per treatment.** All heated fragments shared one tank. A difference
between paired fragments therefore reflects every way in which the two tanks
differed, of which temperature was the intended one. The paired t-test asks
whether fragments in the heated tank differed from their controls; it does not
by itself show that temperature caused the difference.

**Phases.** The logger record places heater switch-on at about 19:30 on
11 March: the tanks were both 28.9 °C at 19:15 and 2.0 °C apart ninety
minutes later. That night's measurements ran 19:04–19:17, before the heater.
Phases are baseline 10–11 March, warming 12–16 March and recovery 17 March.

---

## Layout

```
data/raw/logger/   HOBO UA-002-64 logger files (.hobo, .hproj) and CSV exports
data/raw/pam/      Diving-PAM II files (.pam) and CSV exports, 11-17 March;
                   PAM_10Mar.csv, the 10 March readings with tank labels
data/raw/qpcr/     Cq values, one row per technical replicate
data/processed/    PAM readings assigned to species, tank and colony
scripts/           00_common.R and four numbered analysis scripts
results/tables/    tables as they appear in the manuscript
results/reports/   every number quoted in the text, with checks
results/figures/   written when the scripts are run (not tracked by git)
docs/              data dictionary
```

## Running the analysis

Requires R 4.1 or later and the packages `readr`, `dplyr`, `tidyr`,
`ggplot2`, `purrr` and `scales`; missing packages are installed on first
run. `svglite` is optional (see *Figures*).

Run R in a UTF-8 locale. The figures contain the degree sign, Δ and a true
minus sign, which a non-UTF-8 session draws as dots. `00_common.R` warns if
the locale is wrong.

From the `scripts/` directory, in order:

```
Rscript 01_logger_analysis.R
Rscript 02_pam_assignment.R
Rscript 03_pam_analysis.R
Rscript 04_qpcr_analysis.R
```

`00_common.R` holds shared settings and helpers and is sourced by the other
scripts. Figures are written at 300 dpi; for 900 dpi, run with
`FIG_DPI=900` set in the environment.

| Script | Reproduces |
|---|---|
| `01_logger_analysis.R` | Supplementary Table S1; thermal and light values in Methods and Results; Figure 1; Supplementary Figures S1 (light) and S2 (complete logger record) |
| `02_pam_assignment.R` | assignment of every PAM reading to species, tank and colony; `data/processed/` |
| `03_pam_analysis.R` | all Fv/Fm values and tests; Supplementary Tables S2–S7; Figures 2–4 |
| `04_qpcr_analysis.R` | Table 1; all qPCR values; Figure 5 |

### Each script checks itself

Each analysis script ends by comparing its output with the values in the
manuscript (listed in `PUB` in `00_common.R`) and stops with an error if they
disagree.

## How PAM readings were assigned to fragments

The Diving-PAM II records a continuous series of shots with timestamps but no
species, tank or colony labels. Fragments were always measured in the same
order: species *Acropora*, *Pavona*, *Sclerophytum*; colonies 1–4 within each
species; control before heated. On 11–13 March each species was measured in
both tanks before moving to the next species; from 14 March the whole control
tank was measured first, then the whole heated tank.
`02_pam_assignment.R` applies these rules:

1. A shot is blank if Y(II) is "-" or F is below 50 (probe not on tissue).
   One blank separates species; from 14 March, two blanks separate the tanks.
2. Each night is divided into blocks at these separators (`BLOCKS` in the
   script; summarised in `results/tables/PAM_blocks.csv`).
3. Within a block, readings are divided into equal runs, one per colony, in
   colony order. Where they do not divide evenly, the boundary is placed at
   the longest pause between shots.
4. Two blocks are split explicitly (`OVERRIDE` in the script), with the reason
   given there: 12 March *Pavona* and 15 March control.
5. A reading is used if 0.15 ≤ Fv/Fm ≤ 0.80. A fragment's value on a night is
   the mean of its usable readings.

The 10 March readings were recorded with tank but not colony identity
(`data/raw/pam/PAM_10Mar.csv`). They appear in the tank means of Figure 2 and
are not used in any paired comparison.

### *Sclerophytum* mortality

The number of *Sclerophytum* readings per night shows when fragments died.
Colony 4 had no control fragment from the start of measurements, and its
heated fragment was last measured on 12 March. The control and heated
fragments of colony 3 were last measured on 15 and 16 March. Colonies 1 and 2
survived in both tanks and were sampled for qPCR.

## Statistics

**Fv/Fm.** For each colony, heated-minus-control differences are averaged over
the warming nights (12–16 March). For each species, the mean difference is
tested against zero with a two-sided paired t-test (null hypothesis: heated
and control fragments of the same colony do not differ), reported with its
95% confidence interval. Whether the difference changed across warming nights
is tested with a two-way repeated-measures ANOVA, tank and night within colony
(null hypothesis: the difference is the same on every night), with
Greenhouse–Geisser correction (Supplementary Table S7). This needs every colony
on every night, so *Pavona* uses 13–16 March and *Sclerophytum* 12–15 March.
Comparisons among species, and the relationship with
cumulative excess heat, are described and not tested. Supplementary Table S6
repeats the test with the median or the first reading of each fragment, after
subtracting each pair's 11 March difference, and without *Sclerophytum*
colony 3.

**Heat exposure** is expressed as cumulative excess heat in °C-days, the
integral of the temperature difference between the two tanks over the paired
15-minute records. It is referenced to the concurrent control, not to a
climatological maximum monthly mean, so it is not Degree Heating Weeks.

**qPCR** follows the 2^−ΔΔCq method with `Cni_ACTB` as the host reference.
For each colony, ΔΔCq is the ΔCq of the heated fragment minus that of the
control fragment; species means are taken on the ΔΔCq scale and
back-transformed. qPCR results are descriptive: the *Sclerophytum*
*Endozoicomonas* result rests on two colonies, and the *Acropora*
*Endozoicomonas* and *Durusdinium* assays ran near the limit of quantification
(Cq 31–36).

## Figures

Figures are written as PNG, SVG and PDF. The SVG is written with `svglite`
when it is installed, so the labels remain editable text in Inkscape or
Illustrator; without it R's `svg()` device converts text to outlines. If
`svglite` fails to load because of a clash with `systemfonts`, reinstall both
from source:

```r
install.packages(c("systemfonts", "svglite"), type = "source")
```

## Licence

Code: MIT (`LICENSE-CODE`). Data and derived results: CC BY 4.0
(`LICENSE-DATA`).

## Contact

Gaurav G. Shimpi — nature.gaurav@gmail.com
