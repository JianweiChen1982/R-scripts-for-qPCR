# Author: Jianwei(Joe) Chen
# The university of Sydney
# The westmead institute for medical research
# Group: CTRR
# Function: qPCR


# ── Install library────────────────────────────────────────────────────────────
# install.packages("tidyverse")
# install.packages("readxl")
# install.packages("pheatmap")
# install.packages("ggrepel")
# install.packages("openxlsx")

# ── LIBRARIES ─────────────────────────────────────────────────────────────────
library(tidyverse)
library(readxl)
library(pheatmap)
library(ggrepel)
library(openxlsx)

# ── CONFIG ────────────────────────────────────────────────────────────────────
raw_full <- read_excel("Example.xlsx")
OUT_DIR    <- "qpcr_results_yikun"
REF_GENE   <- "18s"

SAMPLES <- c("Sample 1", "Sample 2", "Sample 3", 
             "Sample 4", "Sample 5", "Sample 6",
             "Sample 7")

# Mapping for group-specific controls
CONTROLS_MAP <- data.frame(
  sample = SAMPLES,
  ctrl_sample = c("Sample 1", "Sample 1", "Sample 1", 
                  "Sample 1", "Sample 5", "Sample 5",
                  "Sample 5")
)

BAR_COLORS <- c("#4C72B0", "#DD8452", "#55A868", "#DA8BC3", "#937860")

if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR)

# ── 1. LOAD DATA (The Final Fix) ──────────────────────────────────────────────
cat("Loading data ...\n")

raw <- raw_full %>%
  # Use names instead of numbers for safety
  select(
    target = Target, 
    sample = Sample, 
    cq = Cq
  ) %>%
  mutate(
    # Clean up the text (strip spaces, ensure character type)
    target = trimws(as.character(target)),
    sample = trimws(as.character(sample)),
    cq     = as.numeric(cq)
  ) %>%
  # Filter for your specific samples
  filter(!is.na(target), !is.na(sample), sample %in% SAMPLES)

# DEBUG CHECK
cat(sprintf("Success! Found %d rows matching your samples.\n", nrow(raw)))
cat("Samples found:", paste(unique(raw$sample), collapse=", "), "\n")

# ── 2 & 3. AVERAGE Cq & REFERENCE ─────────────────────────────────────────────
avg <- raw %>%
  group_by(target, sample) %>%
  summarise(Avg_Cq = mean(cq, na.rm = TRUE), .groups = "drop")

ref <- avg %>%
  filter(target == REF_GENE) %>%
  select(sample, Ref_Cq = Avg_Cq)

# ── 4 & 5. DELTA Ct & RQ CALCULATIONS (Re-run after fix) ──────────────────────
genes <- avg %>%
  filter(target != REF_GENE) %>%
  left_join(ref, by = "sample") %>%
  mutate(
    Delta_Ct = Avg_Cq - Ref_Cq,
    RQ_raw = 2.0^(-Delta_Ct)
  )

# Calculate RQ vs Group-Specific Untreated
ctrl_rq_lookup <- genes %>%
  # We use inner_join to find the RQ of the specific samples designated as controls
  inner_join(CONTROLS_MAP, by = c("sample" = "ctrl_sample")) %>%
  select(target, ctrl_sample = sample, RQ_ctrl = RQ_raw) %>%
  distinct()

genes <- genes %>%
  left_join(CONTROLS_MAP, by = "sample") %>%
  left_join(ctrl_rq_lookup, by = c("target", "ctrl_sample")) %>%
  mutate(RQ_vs_group_untreated = RQ_raw / RQ_ctrl)

# ── 6 & 7. CSV OUTPUTS ────────────────────────────────────────────────────────
export <- genes %>%
  select(Target = target, Sample = sample, Avg_Cq, `Ref_Cq(beta-act)` = Ref_Cq,
         Delta_Ct, RQ_raw, RQ_vs_group_untreated) %>%
  arrange(Target, Sample)

# write_csv(export, file.path(OUT_DIR, "qpcr_full_results.csv"))

# Pivot for Wide Table
combined_master <- raw %>%
  left_join(genes, by = c("target", "sample")) %>%
  select(
    Target = target, Sample = sample, Cq_Raw = cq, 
    Avg_Cq, Ref_Cq, Delta_Ct, RQ_raw, 
    RQ_vs_group_untreated
  )

Ct_wide_group <- genes %>%
  select(target, sample, Delta_Ct) %>%
  pivot_wider(names_from = sample, values_from = Delta_Ct) %>%
  column_to_rownames("target") %>%
  select(all_of(SAMPLES)) %>% t() %>% data.frame() %>% 
  rownames_to_column(var = "Samples/Targets")



RQ_raw_wide_group <- genes %>%
  select(target, sample, RQ_raw) %>%
  pivot_wider(names_from = sample, values_from = RQ_raw) %>%
  column_to_rownames("target") %>%
  select(all_of(SAMPLES)) %>% t() %>% data.frame() %>% 
  rownames_to_column(var = "Samples/Targets")



rq_wide_group <- genes %>%
  select(target, sample, RQ_vs_group_untreated) %>%
  pivot_wider(names_from = sample, values_from = RQ_vs_group_untreated) %>%
  column_to_rownames("target") %>%
  select(all_of(SAMPLES)) %>% t() %>% data.frame() %>% 
  rownames_to_column(var = "Samples/Targets")



openxlsx::write.xlsx(list(qpcr_full_results=export, 
                          qpcr_raw=combined_master,
                          delta_Ct=Ct_wide_group, 
                          RQ_raw=RQ_raw_wide_group, 
                          RQ_table=rq_wide_group),
                     file.path(OUT_DIR, "result_all.xlsx"))

# ── 8. HEATMAP ────────────────────────────────────────────────────────────────
RQ_raw_wide_group <- genes %>%
  select(target, sample, RQ_raw) %>%
  pivot_wider(names_from = sample, values_from = RQ_raw) %>%
  column_to_rownames("target") %>%
  select(all_of(SAMPLES)) 

heatmap_matrix <- log2(as.matrix(RQ_raw_wide_group))

pheatmap(heatmap_matrix, 
         main = "Heatmap of Log2 Fold Change (General Baseline)",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
         border_color = "white",
         display_numbers = TRUE, 
         number_format = "%.2f",
         filename = file.path(OUT_DIR, "plot_heatmap.png"),
         width = 8, height = 10)

############################################################################





