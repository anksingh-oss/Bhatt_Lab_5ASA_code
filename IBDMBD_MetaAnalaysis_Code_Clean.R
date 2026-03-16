###Clean code IBDMBD Analysis 

# ==============================================================================
# 0. GLOBAL SETUP & METADATA PREPARATION
# ==============================================================================
library(tidyverse)
library(readxl)
library(RColorBrewer)
library(ggplot2)
library(tidytext)
library(phyloseq)
library(ggpubr)
library(coin)

ECS_full_data <- read_tsv("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/Full data/enzyme_abundance.tsv")
Full_pathabd <- read_tsv("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/Full data/pathabundance_relab.tsv")
gene_families_full <- read_tsv("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/Full data/genefamilies.tsv")
HMP2_DiagnosesMetaData <- read_excel("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/MetaData/hmp2_metadata_2018-08-20.xlsx", sheet = 2)
HMP2_DiagnosesMetaData_Full <- read_excel("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/MetaData/hmp2_metadata_2018-08-20.xlsx", sheet = 1)
Full_Tax <- read_tsv("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/Full data/MGX_taxonomic_profiles.tsv")
HMP2_Full_Tax <- read_tsv("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/Full data/hmp2_mgx_taxonomy.tsv")
HMP2_Tax_16S <- read_tsv("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/Full data/16S_taxonomic_profiles.tsv")


# 1. Identify medication columns
mesalamine_cols <- names(HMP2_DiagnosesMetaData_Full)[grep("mesalamine", names(HMP2_DiagnosesMetaData_Full), ignore.case = TRUE)]

# 2. Fix Metadata: Propagation & Binary Logic
HMP2_mesal_stat <- HMP2_DiagnosesMetaData_Full %>%
  group_by(`Participant ID`) %>% 
  fill(all_of(mesalamine_cols), .direction = "downup") %>%
  ungroup() %>%
  rowwise() %>%
  mutate(
    combined_status = list(na.omit(c_across(all_of(mesalamine_cols)))),
    mesalamine_binary = case_when(
      length(combined_status) == 0 ~ NA_real_,
      any(str_detect(combined_status, "Current|prior|since")) ~ 1,
      all(combined_status == "Never taken") ~ 0,
      TRUE ~ 0
    )
  ) %>%
  ungroup() %>%
  select(`External ID`, mesalamine_binary)

# 3. Define Standard Plot Comparisons
comp_diag <- list(c("CD", "UC"), c("CD", "nonIBD"), c("UC", "nonIBD"))
comp_4group <- list(c("UC + Mesalamine", "CD + Mesalamine"), c("UC - Never Taken", "CD - Never Taken"), c("UC - Never Taken", "UC + Mesalamine"), c("CD - Never Taken", "CD + Mesalamine"))
comp_mesal_all <- list(c("Never Taken", "Mesalamine User"), c("Never Taken", "Unknown"), c("Mesalamine User", "Unknown"))
comp_mesal_ibd <- list(c("Never Taken", "Mesalamine User"))


# ==============================================================================
# 1. FOLATE SYNTHESIS PATHWAY ANALYSIS
# ==============================================================================

# --- A. Data Prep ---
folate_synth_long <- Full_pathabd %>%
  filter(str_detect(`# Pathway`, regex("folate.*biosynthesis", ignore_case = TRUE))) %>%
  select(-1) %>%
  summarise(across(everything(), \(x) sum(x, na.rm = TRUE))) %>%
  pivot_longer(cols = everything(), names_to = "External ID", values_to = "Abundance")

folsyn_data <- folate_synth_long %>%
  left_join(HMP2_DiagnosesMetaData, by = "External ID") %>%
  left_join(HMP2_mesal_stat, by = "External ID") %>%
  mutate(
    mesalamine_group = case_when(
      is.na(mesalamine_binary) ~ "Unknown",
      mesalamine_binary == 1 ~ "Mesalamine User",
      mesalamine_binary == 0 ~ "Never Taken"
    ),
    mesalamine_group = fct_relevel(mesalamine_group, "Never Taken", "Mesalamine User", "Unknown"),
    analysis_group = case_when(
      diagnosis == "UC" & mesalamine_binary == 1 ~ "UC + Mesalamine",
      diagnosis == "UC" & mesalamine_binary == 0 ~ "UC - Never Taken",
      diagnosis == "CD" & mesalamine_binary == 1 ~ "CD + Mesalamine",
      diagnosis == "CD" & mesalamine_binary == 0 ~ "CD - Never Taken",
      TRUE ~ "Exclude/Unknown"
    )
  )

# --- B. Stats & Tables ---
cat("\n--- Folate Synthesis Stats ---\n")
print(shapiro.test(folsyn_data$Abundance))
print(kruskal.test(Abundance ~ diagnosis, data = folsyn_data))
print(pairwise.wilcox.test(x = folsyn_data$Abundance, g = folsyn_data$diagnosis, p.adjust.method = "BH"))

folsyn_ibd_only <- folsyn_data %>% filter(diagnosis %in% c("CD", "UC"), mesalamine_group != "Unknown")
print(wilcox.test(Abundance ~ mesalamine_group, data = folsyn_ibd_only, conf.int = TRUE))

folsyn_medians_table <- folsyn_ibd_only %>%
  group_by(diagnosis, mesalamine_group) %>%
  summarise(n = n(), median = median(Abundance, na.rm=TRUE), mean = mean(Abundance, na.rm=TRUE), iqr = IQR(Abundance, na.rm=TRUE), .groups='drop')
print(folsyn_medians_table)

# --- C. Plots ---
# Plot 1: By Diagnosis
p1_fs <- ggplot(folsyn_data, aes(x = diagnosis, y = Abundance)) + geom_boxplot(outlier.shape=NA) + geom_jitter(aes(color=diagnosis), width=0.2, alpha=0.5) + scale_color_brewer(palette="Set1") + stat_compare_means(comparisons=comp_diag, method="wilcox.test") + theme_minimal() + theme(legend.position="none")
ggsave("FolSyn_Abundance_Diagnosis.png", p1_fs, width=11, height=9, dpi=600)

# Plot 2: 4-Group Longitudinal
p2_fs <- ggplot(folsyn_data %>% filter(analysis_group != "Exclude/Unknown"), aes(x = analysis_group, y = Abundance)) + geom_boxplot(outlier.shape=NA, alpha=0.5) + geom_jitter(aes(color=diagnosis), position=position_jitterdodge(jitter.width=0.2), alpha=0.3) + scale_color_manual(values=c("UC"="green", "CD"="red")) + stat_compare_means(comparisons=comp_4group, method="wilcox.test", label="p.format") + theme_minimal() + theme(axis.text.x=element_text(angle=45, hjust=1), axis.title.x=element_blank())
ggsave("FolSyn_4Group_Comparisons.png", p2_fs, width=11, height=9, dpi=600)

# Plot 3: All Diagnoses by Mesalamine
p3_fs <- ggplot(folsyn_data, aes(x = mesalamine_group, y = Abundance)) + geom_boxplot(outlier.shape=NA) + geom_jitter(aes(color=mesalamine_group), width=0.2, alpha=0.5) + scale_color_manual(values=c("Never Taken"="orange", "Mesalamine User"="pink1", "Unknown"="black")) + stat_compare_means(comparisons=comp_mesal_all, method="wilcox.test", label="p.format") + theme_minimal() + theme(legend.position="none", axis.title.x=element_blank())
ggsave("FolSyn_By_Mesal_Usage_All.png", p3_fs, width=11, height=9, dpi=600)

# Plot 4: IBD Only by Mesalamine
p4_fs <- ggplot(folsyn_ibd_only, aes(x = mesalamine_group, y = Abundance)) + geom_boxplot(outlier.shape=NA) + geom_jitter(aes(color=mesalamine_group), width=0.2, alpha=0.5) + scale_color_manual(values=c("Never Taken"="orange", "Mesalamine User"="pink1")) + stat_compare_means(comparisons=comp_mesal_ibd, method="wilcox.test", label="p.format") + theme_minimal() + theme(legend.position="none")
ggsave("FolSyn_By_Mesal_Usage_IBD.png", p4_fs, width=11, height=9, dpi=600)


# ==============================================================================
# 2. DHPS ANALYSIS (EC 2.5.1.15)
# ==============================================================================

# --- A. Data Prep ---
dhps_long <- ECS_full_data %>%
  filter(str_detect(`# Gene Family`, "2.5.1.15")) %>%
  select(-1) %>%
  summarise(across(everything(), \(x) sum(x, na.rm = TRUE))) %>%
  pivot_longer(cols = everything(), names_to = "External ID", values_to = "Abundance")

dhps_data <- dhps_long %>%
  left_join(HMP2_DiagnosesMetaData, by = "External ID") %>%
  left_join(HMP2_mesal_stat, by = "External ID") %>%
  mutate(
    mesalamine_group = case_when(
      is.na(mesalamine_binary) ~ "Unknown",
      mesalamine_binary == 1 ~ "Mesalamine User",
      mesalamine_binary == 0 ~ "Never Taken"
    ),
    mesalamine_group = fct_relevel(mesalamine_group, "Never Taken", "Mesalamine User", "Unknown"),
    analysis_group = case_when(
      diagnosis == "UC" & mesalamine_binary == 1 ~ "UC + Mesalamine",
      diagnosis == "UC" & mesalamine_binary == 0 ~ "UC - Never Taken",
      diagnosis == "CD" & mesalamine_binary == 1 ~ "CD + Mesalamine",
      diagnosis == "CD" & mesalamine_binary == 0 ~ "CD - Never Taken",
      TRUE ~ "Exclude/Unknown"
    )
  )

# --- B. Stats & Tables ---
cat("\n--- DHPS Stats ---\n")
print(shapiro.test(dhps_data$Abundance))
print(kruskal.test(Abundance ~ diagnosis, data = dhps_data))
print(pairwise.wilcox.test(x = dhps_data$Abundance, g = dhps_data$diagnosis, p.adjust.method = "BH"))

dhps_ibd_only <- dhps_data %>% filter(diagnosis %in% c("CD", "UC"), mesalamine_group != "Unknown")
print(wilcox.test(Abundance ~ mesalamine_group, data = dhps_ibd_only, conf.int = TRUE))

dhps_medians_table <- dhps_ibd_only %>%
  group_by(diagnosis, mesalamine_group) %>%
  summarise(n = n(), median = median(Abundance, na.rm=TRUE), mean = mean(Abundance, na.rm=TRUE), iqr = IQR(Abundance, na.rm=TRUE), .groups='drop')
print(dhps_medians_table)

# --- C. Plots ---
p1_dhps <- ggplot(dhps_data, aes(x = diagnosis, y = Abundance)) + geom_boxplot(outlier.shape=NA) + geom_jitter(aes(color=diagnosis), width=0.2, alpha=0.5) + scale_color_brewer(palette="Set1") + stat_compare_means(comparisons=comp_diag, method="wilcox.test") + theme_minimal() + theme(legend.position="none")
ggsave("DHPS_Abundance_Diagnosis.png", p1_dhps, width=11, height=9, dpi=600)

p2_dhps <- ggplot(dhps_data %>% filter(analysis_group != "Exclude/Unknown"), aes(x = analysis_group, y = Abundance)) + geom_boxplot(outlier.shape=NA, alpha=0.5) + geom_jitter(aes(color=diagnosis), position=position_jitterdodge(jitter.width=0.2), alpha=0.3) + scale_color_manual(values=c("UC"="green", "CD"="red")) + stat_compare_means(comparisons=comp_4group, method="wilcox.test", label="p.format") + theme_minimal() + theme(axis.text.x=element_text(angle=45, hjust=1), axis.title.x=element_blank())
ggsave("DHPS_4Group_Comparisons.png", p2_dhps, width=11, height=9, dpi=600)

p3_dhps <- ggplot(dhps_data, aes(x = mesalamine_group, y = Abundance)) + geom_boxplot(outlier.shape=NA) + geom_jitter(aes(color=mesalamine_group), width=0.2, alpha=0.5) + scale_color_manual(values=c("Never Taken"="orange", "Mesalamine User"="pink1", "Unknown"="black")) + stat_compare_means(comparisons=comp_mesal_all, method="wilcox.test", label="p.format") + theme_minimal() + theme(legend.position="none", axis.title.x=element_blank())
ggsave("DHPS_By_Mesal_Usage_All.png", p3_dhps, width=11, height=9, dpi=600)

p4_dhps <- ggplot(dhps_ibd_only, aes(x = mesalamine_group, y = Abundance)) + geom_boxplot(outlier.shape=NA) + geom_jitter(aes(color=mesalamine_group), width=0.2, alpha=0.5) + scale_color_manual(values=c("Never Taken"="orange", "Mesalamine User"="pink1")) + stat_compare_means(comparisons=comp_mesal_ibd, method="wilcox.test", label="p.format") + theme_minimal() + theme(legend.position="none")
ggsave("DHPS_By_Mesal_Usage_IBD.png", p4_dhps, width=11, height=9, dpi=600)


# ==============================================================================
# 3. DHFR ANALYSIS (EC 1.5.1.3)
# ==============================================================================

# --- A. Data Prep ---
dhfr_long <- ECS_full_data %>%
  filter(str_detect(`# Gene Family`, regex("1.5.1.3|dihydrofolate reductase", ignore_case=TRUE))) %>%
  select(-1) %>%
  summarise(across(everything(), \(x) sum(x, na.rm = TRUE))) %>%
  pivot_longer(cols = everything(), names_to = "External ID", values_to = "Abundance")

dhfr_data <- dhfr_long %>%
  left_join(HMP2_DiagnosesMetaData, by = "External ID") %>%
  left_join(HMP2_mesal_stat, by = "External ID") %>%
  mutate(
    mesalamine_group = case_when(
      is.na(mesalamine_binary) ~ "Unknown",
      mesalamine_binary == 1 ~ "Mesalamine User",
      mesalamine_binary == 0 ~ "Never Taken"
    ),
    mesalamine_group = fct_relevel(mesalamine_group, "Never Taken", "Mesalamine User", "Unknown"),
    analysis_group = case_when(
      diagnosis == "UC" & mesalamine_binary == 1 ~ "UC + Mesalamine",
      diagnosis == "UC" & mesalamine_binary == 0 ~ "UC - Never Taken",
      diagnosis == "CD" & mesalamine_binary == 1 ~ "CD + Mesalamine",
      diagnosis == "CD" & mesalamine_binary == 0 ~ "CD - Never Taken",
      TRUE ~ "Exclude/Unknown"
    )
  )

# --- B. Stats & Tables ---
cat("\n--- DHFR Stats ---\n")
print(shapiro.test(dhfr_data$Abundance))
print(kruskal.test(Abundance ~ diagnosis, data = dhfr_data))
print(pairwise.wilcox.test(x = dhfr_data$Abundance, g = dhfr_data$diagnosis, p.adjust.method = "BH"))

dhfr_ibd_only <- dhfr_data %>% filter(diagnosis %in% c("CD", "UC"), mesalamine_group != "Unknown")
print(wilcox.test(Abundance ~ mesalamine_group, data = dhfr_ibd_only, conf.int = TRUE))

dhfr_medians_table <- dhfr_ibd_only %>%
  group_by(diagnosis, mesalamine_group) %>%
  summarise(n = n(), median = median(Abundance, na.rm=TRUE), mean = mean(Abundance, na.rm=TRUE), iqr = IQR(Abundance, na.rm=TRUE), .groups='drop')
print(dhfr_medians_table)

# --- C. Plots ---
p1_dhfr <- ggplot(dhfr_data, aes(x = diagnosis, y = Abundance)) + geom_boxplot(outlier.shape=NA) + geom_jitter(aes(color=diagnosis), width=0.2, alpha=0.5) + scale_color_brewer(palette="Set1") + stat_compare_means(comparisons=comp_diag, method="wilcox.test") + theme_minimal() + theme(legend.position="none")
ggsave("DHFR_Abundance_Diagnosis.png", p1_dhfr, width=11, height=9, dpi=600)

p2_dhfr <- ggplot(dhfr_data %>% filter(analysis_group != "Exclude/Unknown"), aes(x = analysis_group, y = Abundance)) + geom_boxplot(outlier.shape=NA, alpha=0.5) + geom_jitter(aes(color=diagnosis), position=position_jitterdodge(jitter.width=0.2), alpha=0.3) + scale_color_manual(values=c("UC"="green", "CD"="red")) + stat_compare_means(comparisons=comp_4group, method="wilcox.test", label="p.format") + theme_minimal() + theme(axis.text.x=element_text(angle=45, hjust=1), axis.title.x=element_blank())
ggsave("DHFR_4Group_Comparisons.png", p2_dhfr, width=11, height=9, dpi=600)

p3_dhfr <- ggplot(dhfr_data, aes(x = mesalamine_group, y = Abundance)) + geom_boxplot(outlier.shape=NA) + geom_jitter(aes(color=mesalamine_group), width=0.2, alpha=0.5) + scale_color_manual(values=c("Never Taken"="orange", "Mesalamine User"="pink1", "Unknown"="black")) + stat_compare_means(comparisons=comp_mesal_all, method="wilcox.test", label="p.format") + theme_minimal() + theme(legend.position="none", axis.title.x=element_blank())
ggsave("DHFR_By_Mesal_Usage_All.png", p3_dhfr, width=11, height=9, dpi=600)

p4_dhfr <- ggplot(dhfr_ibd_only, aes(x = mesalamine_group, y = Abundance)) + geom_boxplot(outlier.shape=NA) + geom_jitter(aes(color=mesalamine_group), width=0.2, alpha=0.5) + scale_color_manual(values=c("Never Taken"="orange", "Mesalamine User"="pink1")) + stat_compare_means(comparisons=comp_mesal_ibd, method="wilcox.test", label="p.format") + theme_minimal() + theme(legend.position="none")
ggsave("DHFR_By_Mesal_Usage_IBD.png", p4_dhfr, width=11, height=9, dpi=600)

cat("\nAll sections processed and plots saved successfully!\n")


# ==============================================================================
# 4. FINAL SUMMARY TABLE EXPORT
# ==============================================================================

# 1. Combine the three tables and add a label column for each
final_summary_table <- bind_rows(
  folsyn_medians_table %>% mutate(Target = "Folate Synthesis (Overall)"),
  dhps_medians_table %>% mutate(Target = "DHPS (EC 2.5.1.15)"),
  dhfr_medians_table %>% mutate(Target = "DHFR (EC 1.5.1.3)")
) %>%
  # Move the 'Target' column to the very front for readability
  select(Target, everything()) %>%
  # Optional: Sort by Target and then Diagnosis to group things logically
  arrange(Target, diagnosis, desc(mesalamine_group))

# 2. View the combined table in the console
print(final_summary_table)

# 3. Export to a CSV file so you can open it in Excel or Word
write_csv(final_summary_table, "Final_Folate_Summary_Table.csv")

cat("\nSummary table exported as 'Final_Folate_Summary_Table.csv'!\n")







#===========================================
#Most prominent taxa by diagnosis 
#===========================================

# 1. DATA CLEANING & PREPARATION
# Filter for species level and remove viral/unclassified noise
Full_tax_filtered <- HMP2_Tax_16S %>%
  filter(str_detect(`#SampleID`, "s__")) %>% 
  filter(!str_detect(`#SampleID`, "Viruses|unclassified")) %>%
  mutate(`#SampleID` = str_extract(`#SampleID`, "s__.*"))

# 2. TRANSPOSE & JOIN
taxa_flipped <- Full_tax_filtered %>%
  pivot_longer(cols = -`#SampleID`, names_to = "External ID", values_to = "abundance") %>%
  pivot_wider(names_from = `#SampleID`, values_from = abundance)

taxa_joined <- taxa_flipped %>%
  left_join(HMP2_DiagnosesMetaData, by = "External ID") %>%
  filter(!is.na(diagnosis))

# 3. NORMALIZATION (Matrix Math for speed)
numeric_data <- taxa_joined %>% select(where(is.numeric))
metadata_cols <- taxa_joined %>% select(!where(is.numeric))
sample_totals <- rowSums(numeric_data, na.rm = TRUE)

relative_abundance_matrix <- numeric_data / sample_totals
relative_abundance_df <- bind_cols(metadata_cols, relative_abundance_matrix)

# 4. SUMMARIZE BY DIAGNOSIS
# We calculate the mean relative abundance to keep groups comparable
diagnosis_totals <- relative_abundance_df %>%
  select(-`External ID`) %>%
  group_by(diagnosis) %>%
  summarise(across(where(is.numeric), \(x) mean(x, na.rm = TRUE))) %>%
  pivot_longer(cols = -diagnosis, names_to = "taxon", values_to = "rel_abund") %>%
  # Remove strain info and clean prefix
  mutate(taxon = str_extract(taxon, "s__[^|]+")) %>%
  mutate(taxon = str_replace(taxon, "s__", "")) %>%
  group_by(diagnosis, taxon) %>%
  summarise(rel_abund = sum(rel_abund, na.rm = TRUE), .groups = "drop")

# 5. RANKING & LUMPING WITHIN EACH GROUP
plot_data_reordered <- diagnosis_totals %>%
  group_by(diagnosis) %>%
  mutate(rank = min_rank(desc(rel_abund))) %>%
  mutate(taxon_lumped = if_else(rank <= 15, taxon, "Other")) %>%
  group_by(diagnosis, taxon_lumped) %>%
  summarise(total_rel_abund = sum(rel_abund, na.rm = TRUE), .groups = "drop") %>%
  # Reorder within facets so bars descend correctly
  mutate(taxon_reordered = reorder_within(taxon_lumped, total_rel_abund, diagnosis)) %>%
  # Anchor 'Other' at the bottom of the axis
  mutate(taxon_reordered = fct_relevel(taxon_reordered, str_subset(levels(taxon_reordered), "Other"), after = 0))

# 6. FINAL FACETED PLOT
p9 <- ggplot(plot_data_reordered, aes(x = taxon_reordered, y = total_rel_abund, fill = taxon_lumped)) +
  geom_col() +
  coord_flip() +
  facet_wrap(~diagnosis, scales = "free_y") +
  scale_x_reordered() +
  scale_y_continuous(labels = scales::percent) +
  # Custom color palette to handle 10+ species
  scale_fill_manual(values = c("Other" = "grey80", 
                               setNames(colorRampPalette(brewer.pal(12, "Paired"))(22), 
                                        unique(plot_data_reordered$taxon_lumped[plot_data_reordered$taxon_lumped != "Other"])))) +
  theme_minimal() +
  theme(legend.position = "right", 
        axis.text.y = element_text(face = "italic"),
        strip.text = element_text(size = 12, face = "bold")) + # Bold headers for CD, UC, etc.
  labs(x = NULL,
       y = "Mean Relative Abundance (%)",
       fill = "Species")
#SavePlot
ggsave(
  "Top10SpeciesByDiagnosis.png",
  plot = p9,
  width = 15,
  height = 9,
  units = "in",
  dpi = 600
)
