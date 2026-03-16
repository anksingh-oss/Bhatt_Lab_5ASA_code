library(tidyverse)
library(readxl)
library(RColorBrewer)
library(ggplot2)
library(tidytext)
library(phyloseq)
library(ggpubr)
Pilot_MetaT_genefam <- read_tsv("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/Pilot Merged Tables/genefamilies.tsv")
Pilot_MetaT_pathabd <- read_tsv("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/Pilot Merged Tables/pathabundance_2016-11-11.tsv")
Pilot_MetaT_tax <- read_tsv("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/Pilot Merged Tables/taxonomic_profiles.tsv")
ECS_full_data <- read_tsv("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/Full data/enzyme_abundance.tsv")
Full_pathabd <- read_tsv("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/Full data/pathabundance_relab.tsv")
hmp2_pathabd_set <- read_tsv("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/Full data/hmp2_mtx_pathabundance.tsv")
ecs_3_set <- read_tsv("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/Full data/enzymeabd_ecs_3.tsv")
gene_families_full <- read_tsv("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/Full data/genefamilies.tsv")
HMP2_DiagnosesMetaData <- read_excel("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/MetaData/hmp2_metadata_2018-08-20.xlsx", sheet = 2)
HMP2_DiagnosesMetaData_Full <- read_excel("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/MetaData/hmp2_metadata_2018-08-20.xlsx", sheet = 1)
Full_Tax <- read_tsv("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/Full data/MGX_taxonomic_profiles.tsv")
HMP2_Full_Tax <- read_tsv("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/Full data/hmp2_mgx_taxonomy.tsv")
HMP2_Tax_16S <- read_tsv("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/IBDMBD/Full data/16S_taxonomic_profiles.tsv")




#Filtered pathways to find all pathways pertaining to folate transformation or synthesis
folate_pathways <- Pilot_MetaT_pathabd %>%
  filter(str_detect(`#pathway_or_genefamily`, regex("folate", ignore_case = TRUE)))
#Summation of abundances across samples
folate_sums <- folate_pathways %>%
  select(-1) %>%               
  summarise(across(everything(), \(x) sum(x, na.rm = TRUE)))
#Turn columns into rows 
folate_long <- folate_sums %>%
  pivot_longer(
    cols = everything(), 
    names_to = "External ID", 
    values_to = "Folate Pathway Abundance"
  )
#Join with metadata for diagnoses
folate_by_sample <- folate_long %>%
  left_join(HMP2_DiagnosesMetaData, by = "External ID")
#Averages per diagnosis 
folate_summary <- folate_by_sample %>%
  group_by(diagnosis) %>%
  summarise(
    mean_abundance = mean(`Folate Pathway Abundance`, na.rm = TRUE),
    sd_abundance = sd(`Folate Pathway Abundance`, na.rm = TRUE),
    n = n()
  )
#Plot average per diagnosis (not recommended)
ggplot(folate_summary, aes(x = diagnosis, y = mean_abundance, fill = diagnosis)) +
  geom_col(alpha = 0.7) + 
  geom_errorbar(aes(ymin = mean_abundance - sd_abundance, 
                    ymax = mean_abundance + sd_abundance),
                width = 0.2, 
                linewidth = 0.7) +
  theme_minimal() +
  labs(
    x = "Diagnosis",
    y = "Average Folate Pathway Abundance"
  )
#Plot average + sd and include all data points as jitter plot (recommended)
p1 <- ggplot(folate_by_sample, aes(x = diagnosis, y = `Folate Pathway Abundance`)) +
  geom_boxplot(outlier.shape = NA) + 
  geom_jitter(
    aes(color = diagnosis),
    width = 0.2,   
    height = 0,    
    alpha = 0.5
  ) +
  scale_color_brewer(palette = "Set1") +
  theme_minimal()+
  theme(legend.position = "none")
#SavePlot
ggsave(
  "Folate_Pathway_Abundance.png",
  plot = p1,
  width = 11,
  height = 9,
  units = "in",
  dpi = 600
)

#Only folate synthesis 
synthesis_pathways <- Pilot_MetaT_pathabd %>%
  filter(str_detect(`#pathway_or_genefamily`, regex("biosynthesis", ignore_case = TRUE)))
folate_synthesis_pathways <- synthesis_pathways %>%
  filter(str_detect(`#pathway_or_genefamily`, regex("folate", ignore_case = TRUE)))
#Summation of abundances across samples
folate_synth_sums <- folate_synthesis_pathways %>%
  select(-1) %>%               
  summarise(across(everything(), \(x) sum(x, na.rm = TRUE)))
#Turn columns into rows 
folate_synth_long <- folate_synth_sums %>%
  pivot_longer(
    cols = everything(), 
    names_to = "External ID", 
    values_to = "Folate Synthesis Pathway Abundance"
  )
#Join with metadata for diagnoses
folate_synth_diag <- folate_synth_long %>%
  left_join(HMP2_DiagnosesMetaData, by = "External ID")
#Plot average + sd and include all data points as jitter plot (recommended)
p2 <- ggplot(folate_synth_diag, aes(x = diagnosis, y = `Folate Synthesis Pathway Abundance`)) +
  geom_boxplot(outlier.shape = NA) + 
  geom_jitter(
    aes(color = diagnosis),
    width = 0.2,   
    height = 0,    
    alpha = 0.5
  ) +
  scale_color_brewer(palette = "Set1") +
  theme_minimal()+
  theme(legend.position = "none")
#SavePlot
ggsave(
  "Folate_Synthesis_Pathway_Abundance.png",
  plot = p2,
  width = 11,
  height = 9,
  units = "in",
  dpi = 600
)




#Most prominent taxa by diagnosis 
# 1. DATA CLEANING & PREPARATION
# Filter for species level and remove viral/unclassified noise
Pilot_MetaT_tax_filtered <- Pilot_MetaT_tax %>%
  filter(str_detect(`#Clade_name`, "s__")) %>% 
  filter(!str_detect(`#Clade_name`, "Viruses|unclassified")) %>%
  mutate(`#Clade_name` = str_extract(`#Clade_name`, "s__.*"))

# 2. TRANSPOSE & JOIN
taxa_flipped <- Pilot_MetaT_tax_filtered %>%
  pivot_longer(cols = -`#Clade_name`, names_to = "External ID", values_to = "abundance") %>%
  pivot_wider(names_from = `#Clade_name`, values_from = abundance)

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
  mutate(taxon_lumped = if_else(rank <= 10, taxon, "Other")) %>%
  group_by(diagnosis, taxon_lumped) %>%
  summarise(total_rel_abund = sum(rel_abund, na.rm = TRUE), .groups = "drop") %>%
  # Reorder within facets so bars descend correctly
  mutate(taxon_reordered = reorder_within(taxon_lumped, total_rel_abund, diagnosis)) %>%
  # Anchor 'Other' at the bottom of the axis
  mutate(taxon_reordered = fct_relevel(taxon_reordered, str_subset(levels(taxon_reordered), "Other"), after = 0))

# 6. FINAL FACETED PLOT
p3 <- ggplot(plot_data_reordered, aes(x = taxon_reordered, y = total_rel_abund, fill = taxon_lumped)) +
  geom_col() +
  coord_flip() +
  facet_wrap(~diagnosis, scales = "free_y") +
  scale_x_reordered() +
  scale_y_continuous(labels = scales::percent) +
  # Custom color palette to handle 10+ species
  scale_fill_manual(values = c("Other" = "grey80", 
                               setNames(colorRampPalette(brewer.pal(12, "Paired"))(15), 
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
  plot = p3,
  width = 15,
  height = 9,
  units = "in",
  dpi = 600
)









### Full Data folate pathway plotting
#Filtered pathways to find all pathways pertaining to folate transformation or synthesis
folate_pathways <- Full_pathabd %>%
  filter(str_detect(`# Pathway`, regex("folate", ignore_case = TRUE)))
#Summation of abundances across samples
folate_sums <- folate_pathways %>%
  select(-1) %>%               
  summarise(across(everything(), \(x) sum(x, na.rm = TRUE)))
#Turn columns into rows 
folate_long <- folate_sums %>%
  pivot_longer(
    cols = everything(), 
    names_to = "External ID", 
    values_to = "Folate Pathway Abundance"
  )
#Join with metadata for diagnoses
folate_by_sample <- folate_long %>%
  left_join(HMP2_DiagnosesMetaData, by = "External ID")
#Averages per diagnosis 
folate_summary <- folate_by_sample %>%
  group_by(diagnosis) %>%
  summarise(
    mean_abundance = mean(`Folate Pathway Abundance`, na.rm = TRUE),
    sd_abundance = sd(`Folate Pathway Abundance`, na.rm = TRUE),
    n = n()
  )
p3 <- ggplot(folate_by_sample, aes(x = diagnosis, y = `Folate Pathway Abundance`)) +
  geom_boxplot(outlier.shape = NA) + 
  geom_jitter(
    aes(color = diagnosis),
    width = 0.2,   
    height = 0,    
    alpha = 0.5
  ) +
  scale_color_brewer(palette = "Set1") +
  theme_minimal()+
  theme(legend.position = "none")
#SavePlot
ggsave(
  "Folate_Pathway_Abundance.png",
  plot = p3,
  width = 11,
  height = 9,
  units = "in",
  dpi = 600
)
#Only folate synthesis 
synthesis_pathways <- Full_pathabd %>%
  filter(str_detect(`# Pathway`, regex("biosynthesis", ignore_case = TRUE)))
folate_synthesis_pathways <- synthesis_pathways %>%
  filter(str_detect(`# Pathway`, regex("folate", ignore_case = TRUE)))
#Summation of abundances across samples
folate_synth_sums <- folate_synthesis_pathways %>%
  select(-1) %>%               
  summarise(across(everything(), \(x) sum(x, na.rm = TRUE)))
#Turn columns into rows 
folate_synth_long <- folate_synth_sums %>%
  pivot_longer(
    cols = everything(), 
    names_to = "External ID", 
    values_to = "Folate Synthesis Pathway Abundance"
  )
#Join with metadata for diagnoses
folate_synth_diag <- folate_synth_long %>%
  left_join(HMP2_DiagnosesMetaData, by = "External ID")
#Plot average + sd and include all data points as jitter plot (recommended)
p4 <- ggplot(folate_synth_diag, aes(x = diagnosis, y = `Folate Synthesis Pathway Abundance`)) +
  geom_boxplot(outlier.shape = NA) + 
  geom_jitter(
    aes(color = diagnosis),
    width = 0.2,   
    height = 0,    
    alpha = 0.5
  ) +
  scale_color_brewer(palette = "Set1") +
  theme_minimal()+
  theme(legend.position = "none")
#SavePlot
ggsave(
  "Folate_Synthesis_Pathway_Abundance.png",
  plot = p4,
  width = 11,
  height = 9,
  units = "in",
  dpi = 600
)






### Full Data DHPS plotting
#Filtered pathways to find all pathways pertaining to folate transformation or synthesis
dhps_rows <- ECS_full_data %>%
  filter(str_detect(`# Gene Family`, "2.5.1.15"))
#Summation of abundances across samples
DHPS_sums <- dhps_rows %>%
  select(-1) %>%               
  summarise(across(everything(), \(x) sum(x, na.rm = TRUE)))
#Turn columns into rows 
DHPS_long <- DHPS_sums %>%
  pivot_longer(
    cols = everything(), 
    names_to = "External ID", 
    values_to = "DHPS Abundance"
  )
#Join with metadata for diagnoses
DHPS_by_sample <- DHPS_long %>%
  left_join(HMP2_DiagnosesMetaData, by = "External ID")
#Averages per diagnosis 
DHPS_summary <- DHPS_by_sample %>%
  group_by(diagnosis) %>%
  summarise(
    mean_abundance = mean(`DHPS Abundance`, na.rm = TRUE),
    sd_abundance = sd(`DHPS Abundance`, na.rm = TRUE),
    n = n()
  )
p5 <- ggplot(folate_synth_diag, aes(x = diagnosis, y = `Folate Synthesis Pathway Abundance`)) +
  geom_boxplot(outlier.shape = NA) + 
  geom_jitter(
    aes(color = diagnosis),
    width = 0.2,   
    height = 0,    
    alpha = 0.5
  ) +
  scale_color_brewer(palette = "Set1") +
  theme_minimal()+
  theme(legend.position = "none")
#SavePlot
ggsave(
  "DHPS_Abundance.png",
  plot = p5,
  width = 11,
  height = 9,
  units = "in",
  dpi = 600
)

# Test for normality
shapiro.test(DHFR_by_sample$`DHFR Abundance`)
# 1. Run the Kruskal-Wallis Test
dhfr_kruskal <- kruskal.test(`DHFR Abundance` ~ diagnosis, data = DHFR_by_sample)
print(dhfr_kruskal)
# If the p-value here is < 0.05, at least one diagnosis group is significantly different.

# 2. Run the Post-Hoc Test
# Since we aren't using ANOVA, we can't use the Tukey test. 
# The non-parametric equivalent is a pairwise Wilcoxon test. 
# We use a "BH" (Benjamini-Hochberg) correction to prevent false positives from multiple comparisons.
pairwise.wilcox.test(
  x = folate_synth_diag$`Folate Synthesis Pathway Abundance`, 
  g = folate_synth_diag$diagnosis, 
  p.adjust.method = "BH"
)

library(ggpubr)

# Define your comparisons (update these strings to match your exact diagnosis names!)
my_comparisons <- list( c("CD", "UC"), c("CD", "nonIBD"), c("UC", "nonIBD") )

p5_nonparametric <- p5 + 
  # Pairwise Wilcoxon brackets
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test")  

print(p5_nonparametric)

#SavePlot
ggsave(
  "FolSyn_Abundance_With_PVals.png",
  plot = p5_nonparametric,
  width = 11,
  height = 9,
  units = "in",
  dpi = 600
)


# Join abundance, medication status, and diagnosis without any filtering/uniqueness
folate_synth_longitudinal <- folate_synth_long %>%
  left_join(HMP2_mesal_stat, by = "External ID") %>%
  left_join(HMP2_DiagnosesMetaData, by = "External ID") %>%
  # Filter for only UC/CD to keep the comparison clean
  filter(diagnosis %in% c("UC", "CD")) %>%
  # Create a clean grouping variable for the 4 categories
  mutate(analysis_group = case_when(
    diagnosis == "UC" & mesalamine_binary == 1 ~ "UC + Mesalamine",
    diagnosis == "UC" & mesalamine_binary == 0 ~ "UC - Never Taken",
    diagnosis == "CD" & mesalamine_binary == 1 ~ "CD + Mesalamine",
    diagnosis == "CD" & mesalamine_binary == 0 ~ "CD - Never Taken",
    TRUE ~ "Exclude/Unknown"
  )) %>%
  filter(analysis_group != "Exclude/Unknown")

# 2. Define the specific pairs you want to compare
# These are the pairs that address your hypothesis about diagnosis vs. medication
my_comparisons <- list(
  c("UC + Mesalamine", "CD + Mesalamine"),    # Compare UC vs CD for Users
  c("UC - Never Taken", "CD - Never Taken"), # Compare UC vs CD for Non-Users
  c("UC - Never Taken", "UC + Mesalamine"),  # Effect of drug in UC
  c("CD - Never Taken", "CD + Mesalamine")   # Effect of drug in CD
)

#Plot with Wilcoxon results
ggplot(folate_synth_longitudinal, aes(x = analysis_group, y = `Folate Synthesis Pathway Abundance`)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5) +
  geom_jitter(aes(color = diagnosis), 
              position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8), 
              size = 1, alpha = 0.3) +
  scale_color_manual(values = c("UC" = "green", "CD" = "red")) +
  # Change label to "p.format" to see the actual numbers
  stat_compare_means(comparisons = my_comparisons, 
                     method = "wilcox.test", 
                     label = "p.format",
                     tip.length = 0.02) + 
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title.x = element_blank(),
  ) +
  labs(
    y = "Abundance"
  )


# Compare CD vs UC in the 'Mesalamine User' subset
user_subset <- DHPS_final_longitudinal %>% filter(mesalamine_binary == 1)
wilcox_users <- wilcox.test(`DHPS Abundance` ~ diagnosis, data = user_subset)

# Compare CD vs UC in the 'Never Taken' subset
never_subset <- DHPS_final_longitudinal %>% filter(mesalamine_binary == 0)
wilcox_never <- wilcox.test(`DHPS Abundance` ~ diagnosis, data = never_subset)

# Print results
print(wilcox_users)
print(wilcox_never)

library(coin)
# Ensure diagnosis is a factor so the test can 'shuffle' the levels
user_subset$diagnosis <- as.factor(user_subset$diagnosis)

# Now run the permutation test
perm_test <- independence_test(`DHPS Abundance` ~ diagnosis, 
                               data = user_subset, 
                               distribution = approximate(nresample = 10000))

# View the results
print(perm_test)

#Generating median table for comparison
Folate_synth_medians_table <- folate_synth_longitudinal %>%
  mutate(mesalamine_status = case_when(
    mesalamine_binary == 1 ~ "Mesalamine User",
    mesalamine_binary == 0 ~ "Never Taken",
    TRUE ~ "Unknown"
  )) %>%
  group_by(diagnosis, mesalamine_status) %>%
  summarise(
    n_samples = n(),
    median_abundance = median(`Folate Synthesis Pathway Abundance`, na.rm = TRUE),
    mean_abundance = mean(`Folate Synthesis Pathway Abundance`, na.rm = TRUE),
    iqr = IQR(`Folate Synthesis Pathway Abundance`, na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  arrange(desc(median_abundance))

# View the result
print(Folate_synth_medians_table)







### Full Data DHFR plotting
#Filtered pathways to find all pathways pertaining to folate transformation or synthesis
dhfr_rows <- ECS_full_data %>%
  filter(str_detect(`# Gene Family`, regex("dihydrofolate reductase", ignore_case = TRUE)))
#Summation of abundances across samples
DHFR_sums <- dhfr_rows %>%
  select(-1) %>%               
  summarise(across(everything(), \(x) sum(x, na.rm = TRUE)))
#Turn columns into rows 
DHFR_long <- DHFR_sums %>%
  pivot_longer(
    cols = everything(), 
    names_to = "External ID", 
    values_to = "DHFR Abundance"
  )
#Join with metadata for diagnoses
DHFR_by_sample <- DHFR_long %>%
  left_join(HMP2_DiagnosesMetaData, by = "External ID")
#Averages per diagnosis 
DHFR_summary <- DHFR_by_sample %>%
  group_by(diagnosis) %>%
  summarise(
    mean_abundance = mean(`DHFR Abundance`, na.rm = TRUE),
    sd_abundance = sd(`DHFR Abundance`, na.rm = TRUE),
    n = n()
  )
p6 <- ggplot(DHFR_by_sample, aes(x = diagnosis, y = `DHFR Abundance`)) +
  geom_boxplot(outlier.shape = NA) + 
  geom_jitter(
    aes(color = diagnosis),
    width = 0.2,   
    height = 0,    
    alpha = 0.5
  ) +
  scale_color_brewer(palette = "Set1") +
  theme_minimal()+
  theme(legend.position = "none")
#SavePlot
ggsave(
  "DHFR_Abundance.png",
  plot = p6,
  width = 11,
  height = 9,
  units = "in",
  dpi = 600
)






# 1. Identify your medication columns
mesalamine_cols <- names(HMP2_DiagnosesMetaData_Full)[grep("mesalamine", names(HMP2_DiagnosesMetaData_Full), ignore.case = TRUE)]

# 2. Fix the Metadata: Propagation
# We group by 'Participant ID' (the person) and fill the medication status
HMP2_fixed_metadata <- HMP2_DiagnosesMetaData_Full %>%
  group_by(`Participant ID`) %>% 
  # This 'fills' the medication info up and down for each person
  fill(all_of(mesalamine_cols), .direction = "downup") %>%
  ungroup()

# 3. Now run your binary logic on the FIXED metadata
HMP2_mesal_vals <- HMP2_fixed_metadata %>%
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
  ungroup()

# 4. Join this to your DHPS data
# Ensure you use 'HMP2_mesal_vals' which now has the info for every row
HMP2_mesal_stat <- HMP2_mesal_vals %>%
  select(`External ID`, mesalamine_binary)

folsyn_by_mesal <- folate_synth_long %>%
  left_join(HMP2_mesal_stat, by = "External ID")

# 1. Prepare the data for plotting
folsyn_mesal_data <- folsyn_by_mesal %>%
  mutate(mesalamine_group = case_when(
    is.na(mesalamine_binary) ~ "Unknown",
    mesalamine_binary == 1 ~ "Mesalamine User",
    mesalamine_binary == 0 ~ "Never Taken"
  )) %>%
  # 2. Relevel to ensure a logical order on the x-axis
  mutate(mesalamine_group = fct_relevel(mesalamine_group, "Never Taken", "Mesalamine User", "Unknown"))

mesal_diagnosis <- folsyn_mesal_data %>%
  left_join(HMP2_DiagnosesMetaData, by = "External ID")

# 1. Define the specific comparisons for the brackets
# This tells R which groups to draw a line between
my_comparisons <- list(
  c("Never Taken", "Mesalamine User"),
  c("Never Taken", "Unknown"),
  c("Mesalamine User", "Unknown")
)

# 2. Add the statistical layer to your plot
p7 <- ggplot(folsyn_mesal_data, aes(x = mesalamine_group, y = `Folate Synthesis Pathway Abundance`)) +
  geom_boxplot(outlier.shape = NA) + 
  geom_jitter(
    aes(color = `mesalamine_group`),
    width = 0.2,   
    height = 0,    
    alpha = 0.5
  ) +
  # Use label = "p.format" to show the actual number instead of stars
  stat_compare_means(
    comparisons = my_comparisons,
    method = "wilcox.test",
    label = "p.format",
    tip.length = 0.02
  ) +
  scale_color_manual(values = c("Never Taken" = "orange", "Mesalamine User" = "pink1", "Unknown" = "black"))  +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.title.x = element_blank() # Following your preference for no x-label
  )

ggsave(
  "FolSyn_Abundance_By_Mesal_Usage.png",
  plot = p7,
  width = 20,
  height = 15,
  units = "in",
  dpi = 600
)

# Perform a Wilcoxon test between Users and Non-Users (excluding Unknowns)
stat_test <- DHFR_mesal_data %>%
  filter(mesalamine_group != "Unknown") %>%
  wilcox.test(`DHFR Abundance` ~ mesalamine_group, data = .)

print(stat_test)

# Filter to only include CD (Crohn's) and UC (Ulcerative Colitis)
ibd_only_data <- mesal_diagnosis %>%
  filter(diagnosis %in% c("CD", "UC")) %>%
  filter(mesalamine_group != "Unknown")

my_comparisons <- list(
  c("Never Taken", "Mesalamine User")
)

p8 <- ggplot(ibd_only_data, aes(x = mesalamine_group, y = `Folate Synthesis Pathway Abundance`)) +
  geom_boxplot(outlier.shape = NA) + 
  geom_jitter(
    aes(color = `mesalamine_group`),
    width = 0.2,   
    height = 0,    
    alpha = 0.5
  ) +
  stat_compare_means(
    comparisons = my_comparisons,
    method = "wilcox.test",
    label = "p.format",
    tip.length = 0.02
  ) +
  scale_color_manual(values = c("Never Taken" = "orange", "Mesalamine User" = "pink1")) +
  theme_minimal()+
  theme(legend.position = "none")

ggsave(
  "FolSyn_Abundance_By_Mesal_Usage_onlyIBD.png",
  plot = p8,
  width = 11,
  height = 9,
  units = "in",
  dpi = 600
)

DHFR_mesal_data %>%
  group_by(mesalamine_group) %>%
  summarise(
    n = n(),
    median = median(`DHFR Abundance`, na.rm = TRUE)
  )

# Run the Wilcoxon test again on just IBD patients
stat_test_ibd <- wilcox.test(`DHFR Abundance` ~ mesalamine_group, data = ibd_only_data)
print(stat_test_ibd)
# Re-run the test with the 'estimate' enabled
test_results <- wilcox.test(`DHFR Abundance` ~ mesalamine_group, 
                            data = ibd_only_data, 
                            conf.int = TRUE)
print(test_results)









#Most prominent taxa by diagnosis 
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




