library(tibble)
library(readxl)
library(tidyr)
library(dplyr)
library(gt)
library(forcats)
library(grid)
library(ggplot2)
library(stringr)
library(tidyverse)
library(lubridate)
library(ggh4x) 

my_custom_colors <- c(
  "10 mM 5ASA"   = "black",
  "5 mM 5ASA"    = "blue",
  "2.5 mM 5ASA"  = "lightsteelblue3",
  "DMSO control" = "cadetblue1",
  "No DMSO"      = "purple"
)



Feb_2526_OD600 <- read.csv("C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/Pathogenic Bacteria + 5ASA Growth Data/26-02-25 14-17-35 OD 600.CSV")

Feb_2526_OD600 <- Feb_2526_OD600 %>% select(-Time)

Feb_2526_OD600_plotting <- Feb_2526_OD600 %>%
  # Step 1: Gather all the time columns into two columns (Timepoint and OD reading)
  pivot_longer(
    cols = -Well,               # Selects all columns EXCEPT 'Well'
    names_to = "Timepoint",     # The new column that will hold your time labels (e.g., "0 h")
    values_to = "OD"            # The new column that will hold the actual numbers
  )

Feb_2526_OD600_plotting <- Feb_2526_OD600_plotting %>%
  mutate(
    # The [\\s\\.] tells R to look for spaces OR dots before the "h" or "min"
    hours = as.numeric(str_extract(Timepoint, "\\d+(?=[\\s\\.]*h)")),
    minutes = as.numeric(str_extract(Timepoint, "\\d+(?=[\\s\\.]*min)")),
    
    # Replace any NA values (e.g. times with no minutes) with 0
    hours = replace_na(hours, 0),
    minutes = replace_na(minutes, 0),
    
    # Calculate total continuous time in minutes
    Time_in_minutes = (hours * 60) + minutes
  ) %>%
  # Clean up temporary columns
  select(-hours, -minutes, -Timepoint)

# Plot all 96 wells in individual graphs
growth_curves_all <- ggplot(Feb_2526_OD600_plotting, aes(x = Time_in_minutes, y = OD)) +
  geom_line(color = "black") +      # Adds the lines
  geom_point(size = 0.5) +         # Adds small points 
  theme_minimal() +
  labs(
    x = "Time (Minutes)",
    y = "OD 600"
  ) +
  # This is the magic line that splits the data by Well!
  # ncol = 12 forces the graphs into a 12-column grid, mimicking a real 96-well plate.
  facet_wrap(~ Well, ncol = 12) 

# Display the plot
print(growth_curves_all)
# Save the plot as a large PDF so you can zoom in on individual wells
ggsave(
  filename = "All_96_Wells_Growth_Curves.png", 
  plot = growth_curves_all, 
  width = 16,     # Width in inches
  height = 10,    # Height in inches
  limitsize = FALSE
)




# Transpose the data
Feb_2526_OD600_transposed <- Feb_2526_OD600 %>%
  # Step 1: Gather all the time columns into two columns (Timepoint and OD reading)
  pivot_longer(
    cols = -Well,               # Selects all columns EXCEPT 'Well'
    names_to = "Timepoint",     # The new column that will hold your time labels (e.g., "0 h")
    values_to = "OD"            # The new column that will hold the actual numbers
  ) %>%
  # Step 2: Spread the Wells out into their own columns
  pivot_wider(
    names_from = Well,          # Creates new columns named after your Wells (e.g., A1, B1)
    values_from = OD            # Fills those new columns with the OD readings
  )

Feb_2526_OD600_transposed <- Feb_2526_OD600_transposed %>%
  mutate(
    # The [\\s\\.] tells R to look for spaces OR dots before the "h" or "min"
    hours = as.numeric(str_extract(Timepoint, "\\d+(?=[\\s\\.]*h)")),
    minutes = as.numeric(str_extract(Timepoint, "\\d+(?=[\\s\\.]*min)")),
    
    # Replace any NA values (e.g. times with no minutes) with 0
    hours = replace_na(hours, 0),
    minutes = replace_na(minutes, 0),
    
    # Calculate total continuous time in minutes
    Time_in_minutes = (hours * 60) + minutes
  ) %>%
  # Clean up temporary columns
  select(-hours, -minutes, -Timepoint)

Feb_2526_OD600_transposed <- Feb_2526_OD600_transposed %>% select(-c(A12, A07, A11, C04, H08))

# Calculate the averages and SDs
Feb_2526_OD600_summary <- Feb_2526_OD600_transposed %>%
  # 1. Pivot back to long format 
  # (Note: Use -Timepoint instead if your time column is still named Timepoint)
  pivot_longer(
    cols = -Time_in_minutes,  
    names_to = "Well",
    values_to = "OD"
  ) %>%
  
  # 2. Extract the row letter and column number to figure out the groups
  mutate(
    Row_Letter = str_extract(Well, "[A-Za-z]+"),           # Extracts A, B, C...
    Column_Number = as.numeric(str_extract(Well, "\\d+")), # Extracts 1, 2, 3...
    
    # Assign the group name (e.g., "A01-A06" or "A07-A12")
    Replicate_Group = if_else(
      Column_Number <= 6, 
      paste0(Row_Letter, "01-06"), 
      paste0(Row_Letter, "07-12")
    )
  ) %>%
  
  # 3. Group the data by Time and by your new Replicate Groups
  group_by(Time_in_minutes, Replicate_Group) %>%
  
  # 4. Calculate the average and standard deviation
  # na.rm = TRUE ensures that missing/deleted wells don't break the math!
  summarise(
    Mean_OD = mean(OD, na.rm = TRUE),
    SD_OD = sd(OD, na.rm = TRUE),
    .groups = "drop"
  )

Feb_2526_OD600_summary <- Feb_2526_OD600_summary %>%
  mutate(
    # 1. Map the Bacterial Strains
    Strain = case_when(
      str_detect(Replicate_Group, "^A|^B") ~ "LF82",
      str_detect(Replicate_Group, "^C|^D") ~ "K. pneumoniae",
      str_detect(Replicate_Group, "^E|^F") ~ "K. aerogenes",
      Replicate_Group == "G01-06" ~ "LF82",
      Replicate_Group == "G07-12" ~ "K. pneumoniae",
      Replicate_Group == "H01-06" ~ "K. aerogenes",
      Replicate_Group == "H07-12" ~ "Media only",
      TRUE ~ "Unknown"
    ),
    
    # 2. Map the 5-ASA concentrations and Controls
    Concentration_5ASA = case_when(
      Replicate_Group %in% c("A01-06", "C01-06", "E01-06") ~ "10 mM 5ASA",
      Replicate_Group %in% c("A07-12", "C07-12", "E07-12") ~ "5 mM 5ASA",
      Replicate_Group %in% c("B01-06", "D01-06", "F01-06") ~ "2.5 mM 5ASA",
      Replicate_Group %in% c("B07-12", "D07-12", "F07-12") ~ "DMSO control",
      Replicate_Group %in% c("G01-06", "G07-12", "H01-06") ~ "No DMSO",
      Replicate_Group == "H07-12" ~ "Media only",
      TRUE ~ "Unknown"
    )
  )
# Order the concentrations logically for plotting
Feb_2526_OD600_summary <- Feb_2526_OD600_summary %>%
  mutate(
    Concentration_5ASA = factor(
      Concentration_5ASA, 
      levels = c("10 mM 5ASA", "5 mM 5ASA", "2.5 mM 5ASA", "DMSO control", "No DMSO", "Media only")
    )
  )
# Remove the 'Media only' rows from the dataset
Feb_2526_OD600_summary <- Feb_2526_OD600_summary %>%
  filter(Strain != "Media only")

# 1. Define your custom colors
# Make sure the names on the left match your dataset exactly!
my_custom_colors <- c(
  "10 mM 5ASA"   = "black",
  "5 mM 5ASA"    = "blue",
  "2.5 mM 5ASA"  = "lightsteelblue3",
  "DMSO control" = "cadetblue1",
  "No DMSO"      = "purple"
)

# 2. Plot the data
growth_curves_strain <- ggplot(Feb_2526_OD600_summary, aes(x = Time_in_minutes, y = Mean_OD, color = Concentration_5ASA, fill = Concentration_5ASA)) +
  
  # Error ribbons (Standard Deviation)
  geom_ribbon(aes(ymin = Mean_OD - SD_OD, ymax = Mean_OD + SD_OD), alpha = 0.2, color = NA) +
  
  # Average OD lines
  geom_line(linewidth = 1) +
  
  theme_minimal() +
  
  # Apply your custom colors to the lines and ribbons!
  scale_color_manual(values = my_custom_colors) +
  scale_fill_manual(values = my_custom_colors) +
  
  labs(
    x = "Time (Minutes)",
    y = "Average OD 600",
    color = "Treatment",
    fill = "Treatment"
  ) +
  
  # Set ncol = 2 to force two graphs on top, and one on the bottom
  facet_wrap(~ Strain, ncol = 2) +
  
  # Optional formatting to make it look clean
  theme(
    strip.text = element_text(size = 12, face = "bold"),
    legend.position = "bottom" # Puts the legend neatly at the bottom
  )

ggsave(
  filename = "Strain_Wise_Growth_Curves_2_26_26.png", 
  plot = growth_curves_strain, 
  width = 16,     # Width in inches
  height = 10,    # Height in inches
  limitsize = FALSE
)








#March 4 growth experiment plotting 

# 1.Bring in text file 
file_path <- "C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/Pathogenic Bacteria + 5ASA Growth Data/20260304_LF82_Kp_Ka_5ASA_BHI.txt"

# 2. Read the file as raw lines to find boundaries
# Using encoding = "latin1" handles the degree symbol safely
all_lines <- readLines(file_path, encoding = "latin1", warn = FALSE)

# 3. Find the exact row indices for the data block
# The header row starts with "Time" and contains well names
start_row <- grep("Time\tT", all_lines)[1]
# The kinetic data ends where the "Results" section begins
end_row <- grep("Results", all_lines)[1]

# 4. Extract only the lines belonging to the data table
# We stop at end_row - 1 to avoid the "Results" header
data_subset <- all_lines[start_row:(end_row - 1)]

# 5. Parse this subset into a data frame
# check.names = FALSE prevents A1 becoming X1
mar_526_df <- read.delim(text = data_subset, sep = "\t", check.names = FALSE)

# 6. Clean and Pivot
mar_526_clean <- mar_526_df %>%
  as_tibble() %>%
  # Rename the degree-symbol column by its position (Column 2) to "Temp"
  rename(Temp = 2) %>%
  # Select only Time and the Well columns (skipping Temp if you don't need it)
  select(Time, A1:H12) %>%
  # Transform to long format
  pivot_longer(
    cols = -Time, 
    names_to = "Well", 
    values_to = "OD600"
  ) %>%
  # Force values to numeric (removes any accidental text rows)
  mutate(OD600 = as.numeric(OD600)) %>%
  filter(!is.na(OD600))

mar_526_plotting <- mar_526_clean %>%
  mutate(
    # hms() parses the "H:MM:SS" format 
    # as.numeric(..., "minutes") converts the duration to total minutes (including decimals for seconds)
    Time_in_minutes = as.numeric(hms(Time), "minutes")
  )


# 1. Create a vector of well names in the correct physical order (A1..A12, B1..B12, etc.)
well_order <- paste0(rep(LETTERS[1:8], each = 12), rep(1:12, times = 8))

# 2. Convert the Well column to a factor with these specific levels
mar_526_plotting <- mar_526_plotting %>%
  mutate(Well = factor(Well, levels = well_order))

# 3. Now run your plot code
growth_curves_all <- ggplot(mar_526_plotting, aes(x = Time_in_minutes, y = OD600)) +
  geom_line(color = "black") +      
  geom_point(size = 0.5) +         
  theme_minimal() +
  labs(
    title = "96-Well Plate Growth Curves (March 4th Data)",
    x = "Time (Minutes)",
    y = "OD 600"
  ) +
  # ncol = 12 will now correctly display A1 through A12 in the first row
  facet_wrap(~ Well, ncol = 12)

print(growth_curves_all)
# Save the plot as a large PDF so you can zoom in on individual wells
ggsave(
  filename = "All_96_Wells_Growth_Curves_Anaero.png", 
  plot = growth_curves_all, 
  width = 16,     # Width in inches
  height = 10,    # Height in inches
  limitsize = FALSE
)





# 1. Calculate Averages and SDs for the March Data
mar_526_summary <- mar_526_plotting %>%
  # Identify Row and Column to group replicates
  mutate(
    Row_Letter = str_extract(Well, "[A-Za-z]+"),
    Column_Number = as.numeric(str_extract(Well, "\\d+")),
    
    # Groups based on your plate layout: 1-6 and 7-12
    Replicate_Group = if_else(
      Column_Number <= 6, 
      paste0(Row_Letter, "01-06"), 
      paste0(Row_Letter, "07-12")
    )
  ) %>%
  # Group by Time and the Replicate Group
  group_by(Time_in_minutes, Replicate_Group) %>%
  summarise(
    Mean_OD = mean(OD600, na.rm = TRUE),
    SD_OD = sd(OD600, na.rm = TRUE),
    .groups = "drop"
  )

# 2. Map Strains and 5-ASA Concentrations
mar_526_summary <- mar_526_summary %>%
  mutate(
    # Mapping Bacterial Strains
    Strain = case_when(
      str_detect(Replicate_Group, "^A|^B") ~ "LF82",
      str_detect(Replicate_Group, "^C|^D") ~ "K. pneumoniae",
      str_detect(Replicate_Group, "^E|^F") ~ "K. aerogenes",
      Replicate_Group == "G01-06" ~ "LF82",
      Replicate_Group == "G07-12" ~ "K. pneumoniae",
      Replicate_Group == "H01-06" ~ "K. aerogenes",
      Replicate_Group == "H07-12" ~ "Media only",
      TRUE ~ "Unknown"
    ),
    
    # Mapping Concentrations (Matches your 5ASA/DMSO layout)
    Concentration_5ASA = case_when(
      Replicate_Group %in% c("A01-06", "C01-06", "E01-06") ~ "10 mM 5ASA",
      Replicate_Group %in% c("A07-12", "C07-12", "E07-12") ~ "5 mM 5ASA",
      Replicate_Group %in% c("B01-06", "D01-06", "F01-06") ~ "2.5 mM 5ASA",
      Replicate_Group %in% c("B07-12", "D07-12", "F07-12") ~ "DMSO control",
      Replicate_Group %in% c("G01-06", "G07-12", "H01-06") ~ "No DMSO",
      Replicate_Group == "H07-12" ~ "Media only",
      TRUE ~ "Unknown"
    )
  ) %>%
  # Order concentrations for consistent plotting
  mutate(
    Concentration_5ASA = factor(
      Concentration_5ASA, 
      levels = c("10 mM 5ASA", "5 mM 5ASA", "2.5 mM 5ASA", "DMSO control", "No DMSO", "Media only")
    )
  ) %>%
  # Filter out media blanks for the final analysis
  filter(Strain != "Media only")

# 2. Plot the data
growth_curves_strain <- ggplot(mar_526_summary, aes(x = Time_in_minutes, y = Mean_OD, color = Concentration_5ASA, fill = Concentration_5ASA)) +
  
  # Error ribbons (Standard Deviation)
  geom_ribbon(aes(ymin = Mean_OD - SD_OD, ymax = Mean_OD + SD_OD), alpha = 0.2, color = NA) +
  
  # Average OD lines
  geom_line(linewidth = 1) +
  
  theme_minimal() +
  
  # Apply your custom colors to the lines and ribbons!
  scale_color_manual(values = my_custom_colors) +
  scale_fill_manual(values = my_custom_colors) +
  
  labs(
    x = "Time (Minutes)",
    y = "Average OD 600",
    color = "Treatment",
    fill = "Treatment"
  ) +
  
  # Set ncol = 2 to force two graphs on top, and one on the bottom
  facet_wrap(~ Strain, ncol = 2) +
  
  # Optional formatting to make it look clean
  theme(
    strip.text = element_text(size = 12, face = "bold"),
    legend.position = "bottom" # Puts the legend neatly at the bottom
  )

ggsave(
  filename = "LF82_Kp_Ka_Growth_Curves_anaerobic.png", 
  plot = growth_curves_strain, 
  width = 16,     # Width in inches
  height = 10,    # Height in inches
  limitsize = FALSE
)



#=================================
#New plotting - Combined avg growth plots
#=================================

# Add a Condition label to both datasets
feb_summary_labeled <- Feb_2526_OD600_summary %>%
  mutate(Condition = "Aerobic")

mar_summary_labeled <- mar_526_summary %>%
  mutate(Condition = "Anaerobic")

# Combine them into one "Master" summary
combined_growth_summary <- bind_rows(feb_summary_labeled, mar_summary_labeled) %>%
  # Set Condition as a factor to ensure Aerobic is on top
  mutate(Condition = factor(Condition, levels = c("Aerobic", "Anaerobic")))

combined_growth_summary <- combined_growth_summary %>% 


combined_plot <- ggplot(combined_growth_summary, 
                        # 1. Divide by 60 right here in the aesthetics
                        aes(x = Time_in_minutes / 60, y = Mean_OD, 
                            color = Concentration_5ASA, fill = Concentration_5ASA)) +
  geom_ribbon(aes(ymin = Mean_OD - SD_OD, ymax = Mean_OD + SD_OD), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1) +
  theme_minimal() +
  scale_color_manual(values = my_custom_colors) +
  scale_fill_manual(values = my_custom_colors) +
  labs(
    # 2. Update the label to reflect the new unit
    x = "Time (Hours)",
    y = "OD 600",
    color = "Treatment",
    fill = "Treatment"
  ) +
  
  # 3. Optional but recommended: Force clean tick marks every 6 hours
  scale_x_continuous(breaks = seq(0, 48, by = 6)) +
  
  # Allow independent Y axes for each row
  facet_grid(Condition ~ Strain, scales = "free_y") +
  
  # Define specific scales for each Condition
  facetted_pos_scales(
    y = list(
      Condition == "Aerobic" ~ scale_y_continuous(limits = c(0, 2.2), breaks = seq(0, 2, 0.5)),
      Condition == "Anaerobic" ~ scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2))
    )
  ) +
  
  # Publication-worthy theme settings
  theme(
    strip.text = element_text(size = 15, face = "bold"),
    strip.background = element_rect(fill = "gray95", color = "gray80"),
    legend.position = "left",
    panel.spacing = unit(1, "lines"), 
    axis.title = element_text(size = 12, face = "bold", family = "sans"),
    axis.text = element_text(size = 10, color = "black"),
    
    # Remove all grid lines (major and minor)
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    
    # Add space between Axis Titles and Axis Text
    axis.title.x = element_text(margin = margin(t = 14), size = 14, face = "bold"),
    axis.title.y = element_text(margin = margin(r = 14), size = 14, face = "bold"),
    
    legend.title = element_text(size = 15, face = "bold"),
    legend.text = element_text(size = 10),
    legend.key.size = unit(1, "cm"),
    
    # Ensure the background is clean white
    panel.background = element_rect(fill = "white", color = NA),
    
    # Keep the outer frame if desired for journals
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  )

print(combined_plot)

ggsave(
  filename = "Growth_Curves_KA_KP_LF.tiff", 
  plot = combined_plot, 
  width = 18, 
  height = 9, 
  units = "in", 
  dpi = 300,        # Standard for high-resolution printing
  compression = "lzw"
)  






#=====================
# New labelled 96 well curves 
#=====================

# 1. Define the correct order of a 96-well plate (A1...A12, B1...B12)
# THIS FIXES THE "10, 11, 12 COMING BEFORE 2, 3" ISSUE
well_order <- paste0(rep(LETTERS[1:8], each = 12), rep(1:12, times = 8))

# 2. Update your dataframe directly
mar_526_plotting <- mar_526_plotting %>%
  mutate(
    # Force the correct sorting order
    Well = factor(Well, levels = well_order), 
    Row = str_extract(as.character(Well), "[A-H]"),
    Col = as.numeric(str_extract(as.character(Well), "\\d+")),
    
    # Identify the Strain
    Strain = case_when(
      Row %in% c("A", "B") ~ "LF82",
      Row %in% c("C", "D") ~ "K. pneumoniae",
      Row %in% c("E", "F") ~ "K. aerogenes",
      Row == "G" & Col <= 6 ~ "LF82",
      Row == "G" & Col > 6  ~ "K. pneumoniae",
      Row == "H" & Col <= 6 ~ "K. aerogenes",
      Row == "H" & Col > 6  ~ "Media Blank"
    ),
    
    # Identify the Concentration
    Concentration = case_when(
      Row %in% c("A", "C", "E") & Col <= 6 ~ "10 mM 5ASA",
      Row %in% c("A", "C", "E") & Col > 6  ~ "5 mM 5ASA",
      Row %in% c("B", "D", "F") & Col <= 6 ~ "2.5 mM 5ASA",
      Row %in% c("B", "D", "F") & Col > 6  ~ "DMSO control",
      (Row == "G" | (Row == "H" & Col <= 6)) ~ "No DMSO"
    ),
    
    # Create ONE label for the group of 6 (e.g., "LF82 + 10 mM 5ASA")
    Group_Label = paste0(Strain, " + ", Concentration)
  ) %>%
  # Ensure the groups stay in the exact physical plate order row-by-row
  mutate(Group_Label = fct_inorder(Group_Label))

# 3. Plot the 96 Wells
ninesix_well <- ggplot(mar_526_plotting, aes(x = Time_in_minutes, y = OD600)) +
  geom_line(color = "black", linewidth = 0.5) +
  
  facet_nested_wrap(
    ~ Group_Label + Well, 
    ncol = 12,
    strip = strip_nested(
      text_x = list(
        element_text(face = "bold", size = 8),          # 1. Top layer (Group_Label)
        element_blank()                                 # 2. Bottom layer (Well) - Hides text
      ),
      background_x = list(
        element_rect(fill = "gray90", color = "black"), # 1. Top layer (Group_Label)
        element_blank()                                 # 2. Bottom layer (Well) - Hides background
      ),
      by_layer_x = TRUE 
    )
  ) +
  
  theme_minimal() +
  
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    
    # THE FIX: Shrink the empty gaps between plots so the panels grow
    panel.spacing.x = unit(0.2, "lines"), # Reduces horizontal space between columns
    panel.spacing.y = unit(0.3, "lines"), # Reduces vertical space between rows
    
    axis.title.x = element_text(margin = margin(t = 15), face = "bold"),
    axis.title.y = element_text(margin = margin(r = 15), face = "bold")
  )+
  
  labs(
    x = "Time (Minutes)",
    y = "OD 600"
  )

#=====================
# Plot 2
#=====================

# 1. Define the correct order of a 96-well plate (A1...A12, B1...B12)
well_order <- paste0(rep(LETTERS[1:8], each = 12), rep(1:12, times = 8))

# 2. Update your dataframe directly
feb_2526_plotting <- Feb_2526_OD600_plotting %>%
  mutate(
    # THE FIX: Remove the leading zero from single-digit wells (e.g., "A01" becomes "A1")
    Well_Clean = str_remove(as.character(Well), "(?<=[A-H])0"),
    
    # Force the correct sorting order using the cleaned well names
    Well = factor(Well_Clean, levels = well_order), 
    Row = str_extract(as.character(Well), "[A-H]"),
    Col = as.numeric(str_extract(as.character(Well), "\\d+")),
    
    # Identify the Strain
    Strain = case_when(
      Row %in% c("A", "B") ~ "LF82",
      Row %in% c("C", "D") ~ "K. pneumoniae",
      Row %in% c("E", "F") ~ "K. aerogenes",
      Row == "G" & Col <= 6 ~ "LF82",
      Row == "G" & Col > 6  ~ "K. pneumoniae",
      Row == "H" & Col <= 6 ~ "K. aerogenes",
      Row == "H" & Col > 6  ~ "Media Blank"
    ),
    
    # Identify the Concentration
    Concentration = case_when(
      Row %in% c("A", "C", "E") & Col <= 6 ~ "10 mM 5ASA",
      Row %in% c("A", "C", "E") & Col > 6  ~ "5 mM 5ASA",
      Row %in% c("B", "D", "F") & Col <= 6 ~ "2.5 mM 5ASA",
      Row %in% c("B", "D", "F") & Col > 6  ~ "DMSO control",
      (Row == "G" | (Row == "H" & Col <= 6)) ~ "No DMSO",
      Row == "H" & Col > 6 ~ "Media only" 
    ),
    
    # Create ONE label for the group of 6 (e.g., "LF82 + 10 mM 5ASA")
    Group_Label = paste0(Strain, " + ", Concentration)
  ) %>%
  # Ensure the groups stay in the exact physical plate order row-by-row
  mutate(Group_Label = fct_inorder(Group_Label))

# 3. Plot the 96 Wells
ninesix_well_2 <- ggplot(feb_2526_plotting, aes(x = Time_in_minutes, y = OD)) +
  geom_line(color = "black", linewidth = 0.5) +
  
  # Same fix applied here
  facet_nested_wrap(
    ~ Group_Label + Well, 
    ncol = 12,
    strip = strip_nested(
      text_x = list(
        element_text(face = "bold", size = 8),          # 1. Top layer (Group_Label)
        element_blank()                                 # 2. Bottom layer (Well) - Hides text
      ),
      background_x = list(
        element_rect(fill = "gray90", color = "black"), # 1. Top layer (Group_Label)
        element_blank()                                 # 2. Bottom layer (Well) - Hides background
      ),
      by_layer_x = TRUE 
    )
  ) +
  
  theme_minimal() +
  
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    
    # THE FIX: Shrink the empty gaps between plots so the panels grow
    panel.spacing.x = unit(0.2, "lines"), # Reduces horizontal space between columns
    panel.spacing.y = unit(0.3, "lines"), # Reduces vertical space between rows
    
    axis.title.x = element_text(margin = margin(t = 15), face = "bold"),
    axis.title.y = element_text(margin = margin(r = 15), face = "bold")
  )+
  
  labs(
    x = "Time (Minutes)",
    y = "OD 600"
  )

ggsave(
  filename = "Aerobic_LF_KP_KA_well.tiff", 
  plot = ninesix_well_2, 
  width = 18, 
  height = 15, 
  units = "in", 
  dpi = 300,        # Standard for high-resolution printing
  compression = "lzw"
)




#======================================
#March 9 experiment plotting B.O and S.W
#======================================

# 1.Bring in text file 
file_path <- "C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/Pathogenic Bacteria + 5ASA Growth Data/20260309_BOV_SWA_done.txt"

# 2. Read the file as raw lines to find boundaries
# Using encoding = "latin1" handles the degree symbol safely
all_lines <- readLines(file_path, encoding = "latin1", warn = FALSE)

# 3. Find the exact row indices for the data block
# The header row starts with "Time" and contains well names
start_row <- grep("Time\tT", all_lines)[1]
# The kinetic data ends where the "Results" section begins
end_row <- grep("Results", all_lines)[1]

# 4. Extract only the lines belonging to the data table
# We stop at end_row - 1 to avoid the "Results" header
data_subset <- all_lines[start_row:(end_row - 1)]

# 5. Parse this subset into a data frame
# check.names = FALSE prevents A1 becoming X1
mar_926_df <- read.delim(text = data_subset, sep = "\t", check.names = FALSE)

# 6. Clean and Pivot
mar_926_clean <- mar_926_df %>%
  as_tibble() %>%
  # Rename the degree-symbol column by its position (Column 2) to "Temp"
  rename(Temp = 2) %>%
  # Select only Time and the Well columns (skipping Temp if you don't need it)
  select(Time, A1:H12) %>%
  # Transform to long format
  pivot_longer(
    cols = -Time, 
    names_to = "Well", 
    values_to = "OD600"
  ) %>%
  # Force values to numeric (removes any accidental text rows)
  mutate(OD600 = as.numeric(OD600)) %>%
  filter(!is.na(OD600))

mar_926_plotting <- mar_926_clean %>%
  mutate(
    # hms() parses the "H:MM:SS" format 
    # as.numeric(..., "minutes") converts the duration to total minutes (including decimals for seconds)
    Time_in_minutes = as.numeric(hms(Time), "minutes")
  )


# 1. Calculate Averages and SDs for the March Data
mar_926_summary <- mar_926_plotting %>%
  # Identify Row and Column to group replicates
  mutate(
    Row_Letter = str_extract(Well, "[A-Za-z]+"),
    Column_Number = as.numeric(str_extract(Well, "\\d+")),
    
    # Groups based on your plate layout: 1-6 and 7-12
    Replicate_Group = if_else(
      Column_Number <= 6, 
      paste0(Row_Letter, "01-06"), 
      paste0(Row_Letter, "07-12")
    )
  ) %>%
  # Group by Time and the Replicate Group
  group_by(Time_in_minutes, Replicate_Group) %>%
  summarise(
    Mean_OD = mean(OD600, na.rm = TRUE),
    SD_OD = sd(OD600, na.rm = TRUE),
    .groups = "drop"
  )

# 2. Map Strains and 5-ASA Concentrations & Convert Time
mar_926_summary <- mar_926_summary %>%
  mutate(
    # Mapping Bacterial Strains
    Strain = case_when(
      str_detect(Replicate_Group, "^A|^B") ~ "S. wadsworthensis",
      str_detect(Replicate_Group, "^C|^D") ~ "B. ovatus",
      Replicate_Group == "E01-06" ~ "B. ovatus",
      Replicate_Group == "E07-12" ~ "S. wadsworthensis",
      Replicate_Group %in% c("F01-06", "F07-12") ~ "Media only",
      TRUE ~ "Unknown"
    ),
    
    # Mapping Concentrations (Matches your 5ASA/DMSO layout)
    Concentration_5ASA = case_when(
      Replicate_Group %in% c("A01-06", "C01-06") ~ "10 mM 5ASA",
      Replicate_Group %in% c("A07-12", "C07-12") ~ "5 mM 5ASA",
      Replicate_Group %in% c("B01-06", "D01-06") ~ "2.5 mM 5ASA",
      Replicate_Group %in% c("B07-12", "D07-12") ~ "DMSO control",
      Replicate_Group %in% c("E01-06", "E07-12") ~ "No DMSO",
      str_detect(Replicate_Group, "^F") ~ "Media only",
      TRUE ~ "Unknown"
    ),
    
    # Convert minutes to hours for plotting
    Time_in_hours = Time_in_minutes / 60
  ) %>%
  # Order concentrations for consistent plotting
  mutate(
    Concentration_5ASA = factor(
      Concentration_5ASA, 
      levels = c("10 mM 5ASA", "5 mM 5ASA", "2.5 mM 5ASA", "DMSO control", "No DMSO", "Media only")
    )
  ) %>%
  # Filter out media blanks for the final analysis
  filter(Strain != "Media only")



#==============================
#Plot all 96 wells 
#==============================

# 1. Create a vector of well names in the correct physical order (A1..A12, B1..B12, etc.)
well_order <- paste0(rep(LETTERS[1:8], each = 12), rep(1:12, times = 8))

# 2. Convert the Well column to a factor with these specific levels
mar_926_plotting <- mar_926_plotting %>%
  mutate(Well = factor(Well, levels = well_order))

# 2. Update your dataframe directly
mar_926_plotting <- mar_926_plotting %>%
  mutate(
    # THE FIX: Remove the leading zero from single-digit wells (e.g., "A01" becomes "A1")
    Well_Clean = str_remove(as.character(Well), "(?<=[A-H])0"),
    
    # Force the correct sorting order using the cleaned well names
    Well = factor(Well_Clean, levels = well_order), 
    Row = str_extract(as.character(Well), "[A-H]"),
    Col = as.numeric(str_extract(as.character(Well), "\\d+")),
    
    # Identify the Strain
    Strain = case_when(
      Row %in% c("A", "B") ~ "S. wadsworthensis",
      Row %in% c("C", "D") ~ "B. ovatus",
      Row %in% c("F") ~ "Media Blank",
      Row == "E" & Col <= 6 ~ "B. ovatus",
      Row == "E" & Col > 6  ~ "S. wadsworthensis"
    ),
    
    # Identify the Concentration
    Concentration = case_when(
      Row %in% c("A", "C") & Col <= 6 ~ "10 mM 5ASA",
      Row %in% c("A", "C") & Col > 6  ~ "5 mM 5ASA",
      Row %in% c("B", "D") & Col <= 6 ~ "2.5 mM 5ASA",
      Row %in% c("B", "D") & Col > 6  ~ "DMSO control",
      (Row == "E") ~ "No DMSO",
      Row == "F" ~ "Media only" # Prevents NA values
    ),
    
    # Create ONE label for the group of 6
    Group_Label = case_when(
      Strain == "Media Blank" ~ "Media Blank",
      TRUE ~ paste0(Strain, " + ", Concentration)
    )
  ) %>%
  # Ensure the groups stay in the exact physical plate order row-by-row
  mutate(Group_Label = fct_inorder(Group_Label))

# 3. Plot the 96 Wells
ninesix_well_3 <- ggplot(mar_926_plotting, aes(x = Time_in_minutes, y = OD600)) +
  geom_line(color = "black", linewidth = 0.5) +
  
  # This applies the styling to Group_Label and hides the Well label
  facet_nested_wrap(
    ~ Group_Label + Well, 
    ncol = 12,
    strip = strip_nested(
      text_x = list(
        element_text(face = "bold", size = 8),          # 1. Top layer (Group_Label)
        element_blank()                                 # 2. Bottom layer (Well) - Hides text
      ),
      background_x = list(
        element_rect(fill = "gray90", color = "black"), # 1. Top layer (Group_Label)
        element_blank()                                 # 2. Bottom layer (Well) - Hides background
      ),
      by_layer_x = TRUE 
    )
  ) +
  
  theme_minimal() +
  
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    
    # THE FIX: Shrink the empty gaps between plots so the panels grow
    panel.spacing.x = unit(0.2, "lines"), # Reduces horizontal space between columns
    panel.spacing.y = unit(0.3, "lines"), # Reduces vertical space between rows
    
    axis.title.x = element_text(margin = margin(t = 15), face = "bold"),
    axis.title.y = element_text(margin = margin(r = 15), face = "bold")
  )+
  
  labs(
    x = "Time (Minutes)",
    y = "OD 600"
  )


ggsave(
  filename = "Mar_926_well.tiff", 
  plot = ninesix_well_3, 
  width = 18, 
  height = 15, 
  units = "in", 
  dpi = 300,        # Standard for high-resolution printing
  compression = "lzw"
)



#=========================
#Plot Avg Growth Curves 
#=========================

mar_926bv_curve_plot <- ggplot(
  mar_926_summary %>% filter(Strain == "B. ovatus"), 
  aes(x = Time_in_hours, y = Mean_OD, color = Concentration_5ASA, fill = Concentration_5ASA)
) +
  
  # Error ribbons (Standard Deviation)
  geom_ribbon(aes(ymin = Mean_OD - SD_OD, ymax = Mean_OD + SD_OD), alpha = 0.2, color = NA) +
  
  # Average OD lines
  geom_line(linewidth = 1) +
  
  theme_minimal() +
  
  # Apply your custom colors to the lines and ribbons
  scale_color_manual(values = my_custom_colors) +
  scale_fill_manual(values = my_custom_colors) +
  
  labs(
    x = "Time (Hours)",
    y = "Average OD 600",
    color = "Treatment",
    fill = "Treatment"
  ) +
  
  # Keeps the gray "B. ovatus" header box at the top
  facet_wrap(~ Strain) +
  
  theme(
    strip.text = element_text(size = 25, face = "bold"),
    strip.background = element_rect(fill = "gray95", color = "black"), 
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5), 
    legend.position = "left",
    axis.title.x = element_text(margin = margin(t = 20), face = "bold"),
    axis.title.y = element_text(margin = margin(r = 20), face = "bold"),
    legend.title = element_text(size = 25, face = "bold"),
    legend.text = element_text(size = 20),
    legend.key.size = unit(1, "cm")
  )

print(mar_926bv_curve_plot)

ggsave(
  filename = "BOV_growth.tiff", 
  plot = mar_926bv_curve_plot, 
  width = 18, 
  height = 15, 
  units = "in", 
  dpi = 300,        # Standard for high-resolution printing
  compression = "lzw"
)



mar_926sw_curve_plot <- ggplot(
  mar_926_summary %>% filter(Strain == "S. wadsworthensis"), 
  aes(x = Time_in_hours, y = Mean_OD, color = Concentration_5ASA, fill = Concentration_5ASA)
) +
  
  # Error ribbons (Standard Deviation)
  geom_ribbon(aes(ymin = Mean_OD - SD_OD, ymax = Mean_OD + SD_OD), alpha = 0.2, color = NA) +
  
  # Average OD lines
  geom_line(linewidth = 1) +
  
  theme_minimal() +
  
  # Apply your custom colors to the lines and ribbons
  scale_color_manual(values = my_custom_colors) +
  scale_fill_manual(values = my_custom_colors) +
  
  labs(
    x = "Time (Hours)",
    y = "Average OD 600",
    color = "Treatment",
    fill = "Treatment"
  ) +
  
  # Keeps the gray "B. ovatus" header box at the top
  facet_wrap(~ Strain) +
  
  theme(
    strip.text = element_text(size = 25, face = "bold"),
    strip.background = element_rect(fill = "gray95", color = "black"), 
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5), 
    legend.position = "left",
    axis.title.x = element_text(margin = margin(t = 20), face = "bold"),
    axis.title.y = element_text(margin = margin(r = 20), face = "bold"),
    legend.title = element_text(size = 25, face = "bold"),
    legend.text = element_text(size = 20),
    legend.key.size = unit(1, "cm")
  )

print(mar_926sw_curve_plot)

ggsave(
  filename = "SWA_growth.tiff", 
  plot = mar_926sw_curve_plot, 
  width = 18, 
  height = 15, 
  units = "in", 
  dpi = 300,        # Standard for high-resolution printing
  compression = "lzw"
)


mar_926_summary %>% filter(Strain == "S. wadsworthensis")
mar_926_SW_5ASA %>% 
  filter(Concentration_5ASA %in% c("No DMSO"))

mar_926sw_curve_plot <- ggplot(mar_926_SW_5ASA, 
  aes(x = Time_in_hours, y = Mean_OD, color = Concentration_5ASA, fill = Concentration_5ASA)
) +
  
  # Error ribbons (Standard Deviation)
  geom_ribbon(aes(ymin = Mean_OD - SD_OD, ymax = Mean_OD + SD_OD), alpha = 0.2, color = NA) +
  
  # Average OD lines
  geom_line(linewidth = 1) +
  
  theme_minimal() +
  
  # Apply your custom colors to the lines and ribbons
  scale_color_manual(values = my_custom_colors) +
  scale_fill_manual(values = my_custom_colors) +
  
  labs(
    x = "Time (Hours)",
    y = "Average OD 600",
    color = "Treatment",
    fill = "Treatment"
  ) +
  
  # Keeps the gray "B. ovatus" header box at the top
  facet_wrap(~ Strain) +
  
  theme(
    strip.text = element_text(size = 25, face = "bold"),
    strip.background = element_rect(fill = "gray95", color = "black"), 
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5), 
    legend.position = "left",
    axis.title.x = element_text(margin = margin(t = 20), face = "bold"),
    axis.title.y = element_text(margin = margin(r = 20), face = "bold"),
    legend.title = element_text(size = 25, face = "bold"),
    legend.text = element_text(size = 20),
    legend.key.size = unit(1, "cm")
  )

print(mar_926sw_curve_plot)

ggsave(
  filename = "SWA_growth.tiff", 
  plot = mar_926sw_curve_plot, 
  width = 18, 
  height = 15, 
  units = "in", 
  dpi = 300,        # Standard for high-resolution printing
  compression = "lzw"
)






#======================================
#March 11 experiment plotting LF and KP and KA
#======================================

# 1.Bring in text file 
file_path <- "C:/Users/singh/OneDrive - University of North Carolina at Chapel Hill/Bhatt Lab Research/Pathogenic Bacteria + 5ASA Growth Data/20260311_LF82_KP_KA.txt"

# 2. Read the file as raw lines to find boundaries
# Using encoding = "latin1" handles the degree symbol safely
all_lines <- readLines(file_path, encoding = "latin1", warn = FALSE)

# 3. Find the exact row indices for the data block
# The header row starts with "Time" and contains well names
start_row <- grep("Time\tT", all_lines)[1]
# The kinetic data ends where the "Results" section begins
end_row <- grep("Results", all_lines)[1]

# 4. Extract only the lines belonging to the data table
# We stop at end_row - 1 to avoid the "Results" header
data_subset <- all_lines[start_row:(end_row - 1)]

# 5. Parse this subset into a data frame
# check.names = FALSE prevents A1 becoming X1
mar_1126_df <- read.delim(text = data_subset, sep = "\t", check.names = FALSE)

# 6. Clean and Pivot
mar_1126_clean <- mar_1126_df %>%
  as_tibble() %>%
  # Rename the degree-symbol column by its position (Column 2) to "Temp"
  rename(Temp = 2) %>%
  # Select only Time and the Well columns (skipping Temp if you don't need it)
  select(Time, A1:H12) %>%
  # Transform to long format
  pivot_longer(
    cols = -Time, 
    names_to = "Well", 
    values_to = "OD600"
  ) %>%
  # Force values to numeric (removes any accidental text rows)
  mutate(OD600 = as.numeric(OD600)) %>%
  filter(!is.na(OD600))

mar_1126_plotting <- mar_1126_clean %>%
  mutate(
    # hms() parses the "H:MM:SS" format 
    # as.numeric(..., "minutes") converts the duration to total minutes (including decimals for seconds)
    Time_in_minutes = as.numeric(hms(Time), "minutes")
  )


# 1. Calculate Averages and SDs for the March Data
mar_1126_summary <- mar_1126_plotting %>%
  # Identify Row and Column to group replicates
  mutate(
    Row_Letter = str_extract(Well, "[A-Za-z]+"),
    Column_Number = as.numeric(str_extract(Well, "\\d+")),
    
    # THE FIX: Apply the correct grouping geometry based on the specific row!
    Replicate_Group = case_when(
      Row_Letter %in% c("A", "B", "C", "D", "E", "F") & Column_Number <= 6 ~ paste0(Row_Letter, "01-06"),
      Row_Letter %in% c("A", "B", "C", "D", "E", "F") & Column_Number > 6  ~ paste0(Row_Letter, "07-12"),
      Row_Letter == "G" & Column_Number <= 4 ~ "G01-04",
      Row_Letter == "G" & Column_Number >= 5 & Column_Number <= 8 ~ "G05-08",
      Row_Letter == "G" & Column_Number >= 9 ~ "G09-12",
      Row_Letter == "H" ~ "H01-12",
      TRUE ~ "Unknown"
    )
  ) %>%
  # Group by Time and the dynamic Replicate Group
  group_by(Time_in_minutes, Replicate_Group) %>%
  summarise(
    Mean_OD = mean(OD600, na.rm = TRUE),
    SD_OD = sd(OD600, na.rm = TRUE),
    .groups = "drop"
  )

# 2. Map Strains and 5-ASA Concentrations & Convert Time
mar_1126_summary <- mar_1126_summary %>%
  mutate(
    # Mapping Bacterial Strains
    Strain = case_when(
      str_detect(Replicate_Group, "^A|^B") ~ "LF82",
      str_detect(Replicate_Group, "^C|^D") ~ "K. pneumoniae",
      str_detect(Replicate_Group, "^E|^F") ~ "K. aerogenes",
      Replicate_Group == "G01-04" ~ "LF82",
      Replicate_Group == "G05-08" ~ "K. pneumoniae",
      Replicate_Group == "G09-12" ~ "K. aerogenes",
      Replicate_Group == "H01-12" ~ "Media only", # Fixed capitalization to match the filter
      TRUE ~ "Unknown"
    ),
    
    # Mapping Concentrations
    Concentration_5ASA = case_when(
      Replicate_Group %in% c("A01-06", "C01-06", "E01-06") ~ "10 mM 5ASA",
      Replicate_Group %in% c("A07-12", "C07-12", "E07-12") ~ "5 mM 5ASA",
      Replicate_Group %in% c("B01-06", "D01-06", "F01-06") ~ "2.5 mM 5ASA",
      Replicate_Group %in% c("B07-12", "D07-12", "F07-12") ~ "DMSO control",
      Replicate_Group %in% c("G01-04", "G05-08", "G09-12") ~ "No DMSO", # Fixed to match the new 4-well splits
      Replicate_Group == "H01-12" ~ "Media only",
      TRUE ~ "Unknown"
    ),
    
    # Convert minutes to hours for plotting
    Time_in_hours = Time_in_minutes / 60
  ) %>%
  # Order concentrations for consistent plotting
  mutate(
    Concentration_5ASA = factor(
      Concentration_5ASA, 
      levels = c("10 mM 5ASA", "5 mM 5ASA", "2.5 mM 5ASA", "DMSO control", "No DMSO", "Media only")
    )
  ) %>%
  # Filter out media blanks for the final analysis
  filter(Strain != "Media only" & Strain != "Unknown")





mar_1126bv_curve_plot <- ggplot(mar_1126_summary, 
  aes(x = Time_in_hours, y = Mean_OD, color = Concentration_5ASA, fill = Concentration_5ASA)
) +
  
  # Error ribbons (Standard Deviation)
  geom_ribbon(aes(ymin = Mean_OD - SD_OD, ymax = Mean_OD + SD_OD), alpha = 0.2, color = NA) +
  
  # Average OD lines
  geom_line(linewidth = 1) +
  
  theme_minimal() +
  
  # Apply your custom colors to the lines and ribbons
  scale_color_manual(values = my_custom_colors) +
  scale_fill_manual(values = my_custom_colors) +
  
  labs(
    x = "Time (Hours)",
    y = "Average OD 600",
    color = "Treatment",
    fill = "Treatment"
  ) +
  
  
  facet_wrap(~ Strain) +
  
  theme(
    strip.text = element_text(size = 25, face = "bold"),
    strip.background = element_rect(fill = "gray95", color = "black"), 
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5), 
    legend.position = "left",
    axis.title.x = element_text(margin = margin(t = 20), face = "bold"),
    axis.title.y = element_text(margin = margin(r = 20), face = "bold"),
    legend.title = element_text(size = 25, face = "bold"),
    legend.text = element_text(size = 20),
    legend.key.size = unit(1, "cm")
  )

print(mar_1126bv_curve_plot)

ggsave(
  filename = "LF82_Kp_Ka_exp2_growth.tiff", 
  plot = mar_1126bv_curve_plot, 
  width = 18, 
  height = 6, 
  units = "in", 
  dpi = 300,        # Standard for high-resolution printing
  compression = "lzw"
)
