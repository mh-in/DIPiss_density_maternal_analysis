## =============================================================================
## DIPiss: Density-dependent maternal bias analysis
## 
## Purpose: Test whether the locally rarer parent species is overrepresented
##          as the maternal parent (cp haplotype donor) in D. × issleri,
##          using data from Supplementary File 1.
##
## Input:   Supplementary_file_1_accession_list_final.xlsx
## Output:  Summary table (console + CSV) and figure (PDF)
##
## Dependencies: readxl, ggplot2, dplyr, tidyr
## 
## Create: Maho Inoue
## Created Date: 2026-06-20
## Last updated: 2026-06-23
## =============================================================================

library(readxl)
library(dplyr)
library(ggplot2)
library(tidyr)

## --- 1. Read data -----------------------------------------------------------

# Adjust path as needed
input_file <- "../_data/Supplementary_file_1_accession_list_final.xlsx"

# Skip 5 rows (4 header rows + 1 sub-header row) to reach data directly
raw <- read_excel(input_file, sheet = "DIP_accessions", skip = 5,
                  col_names = FALSE)

# Key columns verified against the Excel structure:
#   col  2 = Lab_No
#   col  3 = repeat_extr
#   col  4 = mol_ID (molecular species determination)
#   col  8 = Code (species abbreviation)
#   col  10 = Rep_I (replicate status for Dataset I: "tr" or "cr")
#   col 18 = HT (cp haplotype: A/G - AAAT repeats - AT repeats - ATTT repeats)
#   col 33 = Region (ByF / ThF / Har / Alps)
col_map <- c("Lab_No", "repeat_extr", "mol_ID", "Code", "Rep_I", "HT", "Region")
col_idx <- c(2, 3, 4, 8, 10, 18, 33)
for (i in seq_along(col_map)) {
  colnames(raw)[col_idx[i]] <- col_map[i]
}

dat <- raw %>%
  filter(!is.na(mol_ID)) %>%
  # Exclude re-extractions whose original is already present,
  # but for mutual cross-references (A→B and B→A), keep the lower Lab_No
  filter(is.na(repeat_extr) | 
         !(repeat_extr %in% Lab_No) | 
         Lab_No < as.numeric(repeat_extr)) %>%
  filter(!grepl("^R_", Lab_No) | !is.na(HT))

## --- 2. Define haplotype groups ---------------------------------------------

# Haplotypes observed in pure parent species (from this dataset)
alp_haplotypes <- dat %>%
  filter(mol_ID == "DIPalp", !is.na(HT)) %>%
  pull(HT) %>% unique()

# A-10-2-6 is unique to D. × issleri but classified as D. alpinum-type
# based on ATTT repeat count (= 6, matching alpinum range 5-6;
# see Schnittler et al. 2019)
alp_haplotypes <- c(alp_haplotypes, "A-10-2-6")

com_haplotypes <- dat %>%
  filter(mol_ID == "DIPcom", !is.na(HT)) %>%
  pull(HT) %>% unique()

cat("D. alpinum cp haplotypes:", paste(sort(alp_haplotypes), collapse = ", "), "\n")
cat("D. complanatum cp haplotypes:", paste(sort(com_haplotypes), collapse = ", "), "\n")

# Classification function
classify_maternal <- function(ht, alp_ht, com_ht) {
  case_when(
    is.na(ht)      ~ NA_character_,
    ht %in% alp_ht ~ "alp",
    ht %in% com_ht ~ "com",
    # A-10-2-6: ATTT repeat = 6 matches alpinum range (5-6)
    TRUE           ~ "alp"
  )
}

## --- 3. Count parent locations per region -----------------------------------

# Three study regions only
study_regions <- c("ByF", "ThF", "Har")

# Parent density: use all entries with mol_ID (= confirmed molecular ID)
parent_density <- dat %>%
  filter(Region %in% study_regions,
         mol_ID %in% c("DIPalp", "DIPcom")) %>%
  count(Region, mol_ID, name = "n_locations") %>%
  pivot_wider(names_from = mol_ID, values_from = n_locations, values_fill = 0) %>%
  dplyr::rename(alp_locations = DIPalp, com_locations = DIPcom) %>%
  mutate(total_parent_loc = alp_locations + com_locations,
         alp_density_prop = alp_locations / total_parent_loc)

# Count hybrids per region (DIPACC/DIPAAC counted as D. × issleri, matching Table 2)
hybrid_count <- dat %>%
  filter(Region %in% study_regions,
         mol_ID %in% c("DIPiss", "DIPACC", "DIPAAC"),
         !is.na(HT)) %>%
  count(Region, name = "total_hybrids")

parent_density <- parent_density %>%
  left_join(hybrid_count, by = "Region") %>%
  mutate(total_all = alp_locations + com_locations + total_hybrids)


## --- 4. Maternal cp analysis ------------------------------------------------

# D. × issleri + triploids (DIPACC, DIPAAC) with HT data,
# excluding clonal replicates
hybrid_maternal <- dat %>%
  filter(Region %in% study_regions,
         mol_ID %in% c("DIPiss", "DIPACC", "DIPAAC"),
         !is.na(HT),
         is.na(Rep_I) | Rep_I != "cr") %>%
  mutate(maternal = classify_maternal(HT, alp_haplotypes, com_haplotypes))

maternal_counts <- hybrid_maternal %>%
  count(Region, maternal, name = "n_maternal") %>%
  pivot_wider(names_from = maternal, values_from = n_maternal, values_fill = 0) %>%
  dplyr::rename(alp_maternal = alp, com_maternal = com) %>%
  mutate(n_maternal_total = alp_maternal + com_maternal,
         alp_maternal_prop = alp_maternal / n_maternal_total)

## --- 5. Combine and test ----------------------------------------------------

results <- left_join(parent_density, maternal_counts, by = "Region") %>%
  mutate(
    rarer_species = if_else(alp_locations < com_locations,
                            "D. alpinum", "D. complanatum"),
    rarer_density_prop = pmin(alp_density_prop, 1 - alp_density_prop),
    rarer_maternal_n = if_else(rarer_species == "D. alpinum",
                               alp_maternal, com_maternal),
    rarer_maternal_prop = if_else(rarer_species == "D. alpinum",
                                  alp_maternal_prop, 1 - alp_maternal_prop),
    overrepresentation = rarer_maternal_prop / rarer_density_prop
  )

# Binomial test: is the rarer species overrepresented as mother?
results$binom_p <- mapply(function(k, n, p) {
  binom.test(k, n, p, alternative = "greater")$p.value
}, results$rarer_maternal_n, results$total_hybrids, results$rarer_density_prop)

# Region labels for display
region_labels <- c(ByF = "Bavarian Forest", Har = "Harz Mountains",
                   ThF = "Thuringian Forest")
results$Region_label <- region_labels[results$Region]

## --- 6. Print summary -------------------------------------------------------

cat("\n====================================================================\n")
cat("DENSITY-DEPENDENT MATERNAL BIAS IN D. × issleri\n")
cat("====================================================================\n\n")

for (i in seq_len(nrow(results))) {
  r <- results[i, ]
  cat(sprintf("--- %s (%s) ---\n", r$Region_label, r$Region))
  cat(sprintf("  Parent locations: D. alp = %d, D. com = %d\n",
              r$alp_locations, r$com_locations))
  cat(sprintf("  Rarer species: %s (%.1f%% of locations)\n",
              r$rarer_species, r$rarer_density_prop * 100))
  cat(sprintf("  Hybrid maternal cp: alp = %d, com = %d (n = %d)\n",
              r$alp_maternal, r$com_maternal, r$total_hybrids))
  cat(sprintf("  Expected (density): alp = %.1f%%, com = %.1f%%\n",
              r$alp_density_prop * 100, (1 - r$alp_density_prop) * 100))
  cat(sprintf("  Observed:           alp = %.1f%%, com = %.1f%%\n",
              r$alp_maternal_prop * 100, (1 - r$alp_maternal_prop) * 100))
  cat(sprintf("  Rarer as mother: expected %.1f%% -> observed %.1f%% (%.1f×)\n",
              r$rarer_density_prop * 100, r$rarer_maternal_prop * 100,
              r$overrepresentation))
  sig <- if (r$binom_p < 0.001) "***" else if (r$binom_p < 0.01) "**" else
    if (r$binom_p < 0.05) "*" else "n.s."
  cat(sprintf("  Binomial test (one-sided): p = %.4f %s\n\n", r$binom_p, sig))
}

## --- 7. Export summary table ------------------------------------------------

export_table <- results %>%
  select(Region, Region_label, alp_locations, com_locations,
         alp_maternal, com_maternal, total_hybrids,
         rarer_species, rarer_density_prop, rarer_maternal_prop,
         overrepresentation, binom_p)

write.csv(export_table, "../_results/DIPiss_density_maternal_summary_re.csv", row.names = FALSE)
cat("Summary table saved: DIPiss_density_maternal_summary.csv\n")

## --- 8. Figure: Two-panel density-maternal bias plot ------------------------

library(patchwork)  # install.packages("patchwork") if needed

# Prepare data for Panel A — rarer species proportion
plot_data <- results %>%
  mutate(
    rarer_density  = rarer_density_prop,
    rarer_maternal = rarer_maternal_prop,
    rarer_label = if_else(rarer_species == "D. alpinum", "DIPalp", "DIPcom"),
    Region_label = factor(Region_label,
                          levels = c("Bavarian Forest",
                                     "Harz Mountains",
                                     "Thuringian Forest"))
  ) %>%
  pivot_longer(cols = c(rarer_density, rarer_maternal),
               names_to = "measure", values_to = "proportion") %>%
  mutate(
    measure_label = if_else(measure == "rarer_density",
                            "Proportion of locations",
                            "Proportion of maternal cp"),
    n_label = if_else(measure == "rarer_density",
                      paste0("n=", total_parent_loc),
                      paste0("n=", n_maternal_total))
  )

rarer_annot <- results %>%
  mutate(
    label = if_else(rarer_species == "D. alpinum", "DIPalp", "DIPcom"),
    Region_label = factor(Region_label,
                          levels = c("Bavarian Forest",
                                     "Harz Mountains",
                                     "Thuringian Forest"))
  )

pA <- ggplot(plot_data, aes(x = Region_label, y = proportion * 100,
                             fill = measure_label)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6,
           colour = "grey30", linewidth = 0.3) +
  geom_text(aes(label = n_label),
            position = position_dodge(width = 0.7), vjust = -0.5,
            size = 2.8, colour = "grey30") +
  geom_text(data = rarer_annot,
            aes(x = Region_label, y = -5, label = label),
            inherit.aes = FALSE, size = 2.8, fontface = "italic",
            colour = "grey40") +
  scale_fill_manual(
    values = c("Proportion of locations" = "#7FB3D8",
               "Proportion of maternal cp" = "#F4A460"),
    name = NULL
  ) +
  scale_y_continuous(limits = c(-10, 105), breaks = seq(0, 100, 25)) +
  labs(x = NULL,
       y = "Rarer parent species proportion (%)") +
  theme_classic(base_size = 10) +
  theme(legend.position = "top",
        legend.text = element_text(size = 8),
        axis.text.x = element_text(size = 9))

# Prepare data for Panel B
panel_b_data <- results %>%
  mutate(
    Region_label = factor(Region_label,
                          levels = rev(c("Bavarian Forest",
                                         "Harz Mountains",
                                         "Thuringian Forest"))),
    rarer_label = if_else(rarer_species == "D. alpinum",
                          "DIPalp", "DIPcom"),
    sig_label = case_when(
      binom_p < 0.001 ~ paste0(sprintf("%.1f×", overrepresentation), "\np < 0.001"),
      binom_p < 0.05  ~ paste0(sprintf("%.1f×", overrepresentation), "\np = ", sprintf("%.3f", binom_p)),
      TRUE            ~ paste0(sprintf("%.1f×", overrepresentation), "\nn.s.")
    ),
    bar_color = if_else(overrepresentation > 1, "#E8856C", "#A8C4D8")
  )

pB <- ggplot(panel_b_data, aes(x = Region_label, y = overrepresentation)) +
  geom_col(aes(fill = bar_color), width = 0.5,
           colour = "grey30", linewidth = 0.3) +
  geom_hline(yintercept = 1.0, colour = "black", linewidth = 0.6) +
  geom_text(aes(label = sig_label),
            hjust = -0.15, size = 2.8, lineheight = 0.85) +
  geom_text(aes(y = 0.05, label = paste0("(", rarer_label, ")")),
            hjust = 0, size = 2.5, fontface = "italic", colour = "grey30") +
  scale_fill_identity() +
  scale_y_continuous(limits = c(0, 5), breaks = seq(0, 4, 1)) +
  coord_flip() +
  labs(x = NULL,
       y = "Overrepresentation of rarer\nspecies as mother (obs / exp)") +
  theme_classic(base_size = 10) +
  theme(axis.text.y = element_text(size = 9))

# Combine panels
p_combined <- pA + pB +
  plot_layout(widths = c(3, 2)) +
  plot_annotation(tag_levels = "A",
                  theme = theme(plot.tag = element_text(face = "bold", size = 12)))

ggsave("../_results/DIPiss_density_maternal_bias_re.pdf", p_combined,
       width = 10, height = 5)
cat("Figure saved: DIPiss_density_maternal_bias.pdf\n")
