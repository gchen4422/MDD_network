library(png)
library(grid)
library(gridExtra)
library(ggplot2)
library(cowplot)
library(stringr)



# Create CSV file names corresponding to the PNG files
csv_files <- gsub("\\.png$", ".csv", mixer_file_mapping$mixer_file)

# Initialize list to store all CSV data
all_csv_data <- list()

# Read each CSV file and add metadata
for(i in 1:length(csv_files)) {
  csv_path <- file.path(mixer_results_dir, csv_files[i])
  
  if(file.exists(csv_path)) {
    # Read the CSV file
    csv_data <- fread(csv_path)
    
    # Add metadata columns
    csv_data$pair_id <- i
    csv_data$trait_1 <- mixer_file_mapping$row[i]
    csv_data$trait_2 <- mixer_file_mapping$col[i]
    csv_data$analysis_type <- ifelse(mixer_file_mapping$value[i] == 0, 
                                   "Zero_Correlation", "Significant_Pleiotropy")
    csv_data$mixer_file <- mixer_file_mapping$mixer_file[i]
    
    # Store in list
    all_csv_data[[i]] <- csv_data
    
    cat(sprintf("Loaded CSV %d: %s vs %s\n", i, 
                mixer_file_mapping$row[i], mixer_file_mapping$col[i]))
  } else {
    cat(sprintf("Warning: CSV file not found: %s\n", csv_path))
  }
}

# Combine all data into one data frame
if(length(all_csv_data) > 0) {
  combined_csv <- rbindlist(all_csv_data, fill = TRUE)
  
  # Reorder columns to put metadata first
  metadata_cols <- c("pair_id", "trait_1", "trait_2", "analysis_type", "mixer_file")
  other_cols <- setdiff(names(combined_csv), metadata_cols)
  combined_csv <- combined_csv[, c(metadata_cols, other_cols), with = FALSE]
  combined_csv <- combined_csv %>% select(-c(analysis_type, mixer_file, trait1, trait2))

  combined_csv = combined_csv %>% select(-c())
  # Save combined CSV
  fwrite(combined_csv, "mixer_results_combined_23pairs.csv")
  
  cat(sprintf("\nCombined CSV saved: mixer_results_combined_23pairs.csv\n"))
  cat(sprintf("Total rows: %d\n", nrow(combined_csv)))
  cat(sprintf("Columns: %s\n", paste(names(combined_csv), collapse = ", ")))
  
  # Create summary statistics
  summary_stats <- combined_csv[, .(
    n_pairs = .N,
    mean_h2_trait1 = mean(get(names(combined_csv)[grepl("h2.*trait1|pi1", names(combined_csv))][1]), na.rm = TRUE),
    mean_h2_trait2 = mean(get(names(combined_csv)[grepl("h2.*trait2|pi2", names(combined_csv))][1]), na.rm = TRUE)
  ), by = .(analysis_type)]
  
  print("Summary by analysis type:")
  print(summary_stats)
  
} else {
  cat("No CSV files found to combine.\n")
}













all_23_pairs <- data.frame(
  row = c("Anxiety disorder", "BMI", "Chronic airway obstruction", "Major depressive disorder", "Sleep apnea",
          "BMI", "Chronic airway obstruction", "Sleep apnea", "Headache", "Sleep apnea",
          "Alcoholism", "Bipolar", "Headache", "Alcoholism", "Bipolar",
          "Alcoholism", "BMI", "Chronic airway obstruction", "Essential hypertension", "Type 2 diabetes",
          "Alcoholism", "Bipolar", "Headache"),
  col = c("Alcoholism", "Alcoholism", "Alcoholism", "Alcoholism", "Alcoholism",
          "Bipolar", "Bipolar", "BMI", "Chronic airway obstruction", "Chronic airway obstruction",
          "Essential hypertension", "Essential hypertension", "Essential hypertension", "Hyperlipidemia", "Hyperlipidemia",
          "Irritable Bowel Syndrome", "Irritable Bowel Syndrome", "Irritable Bowel Syndrome", "Irritable Bowel Syndrome", "Irritable Bowel Syndrome",
          "Type 2 diabetes", "Type 2 diabetes", "Type 2 diabetes"),
  value = c("Yes", "Yes", "Yes", "Yes", "Yes",
            "Yes", "Yes", "Yes", "Yes", "Yes",
            "0", "0", "0", "0", "0",
            "0", "0", "0", "0", "0",
            "0", "0", "0"),
  pair_id = c(14, 15, 16, 18, 17,
              19, 20, 21, 22, 23,
              4, 5, 6, 7, 8,
              9, 10, 11, 13, 12,
              1, 2, 3)
)


# Mixer plot
# Define the mapping of your 23 pairs to MiXeR result files
mixer_file_mapping <- data.frame(
  pair_id = 1:23,
  row = all_23_pairs$row,
  col = all_23_pairs$col,
  value = all_23_pairs$value,
  mixer_file = c(
    # Zero correlation pairs (1-13)
    "T2D_format_noMHC_vs_alcoholism_format_eaf_noMHC.fit.png",
    "T2D_format_noMHC_vs_bipolar_format_eaf_noMHC.fit.png", 
    "T2D_format_noMHC_vs_headache_format_eaf_noMHC.fit.png",
    "Essential_hypertension_format_noMHC_vs_alcoholism_format_eaf_noMHC.fit.png",
    "Essential_hypertension_format_noMHC_vs_bipolar_format_eaf_noMHC.fit.png",
    "Essential_hypertension_format_noMHC_vs_headache_format_eaf_noMHC.fit.png",
    "Hyperlipidemia_format_noMHC_vs_alcoholism_format_eaf_noMHC.fit.png",
    "Hyperlipidemia_format_noMHC_vs_bipolar_format_eaf_noMHC.fit.png",
    "IBS_format_noMHC_vs_alcoholism_format_eaf_noMHC.fit.png",
    "IBS_format_noMHC_vs_bmi_format_eaf_noMHC.fit.png",
    "IBS_format_noMHC_vs_chronic_airway_obstruction_format_eaf_noMHC.fit.png",
    "IBS_format_noMHC_vs_T2D_format_eaf_noMHC.fit.png",
    "IBS_format_noMHC_vs_Essential_hypertension_format_eaf_noMHC.fit.png",
    
    # Significant pairs (14-23)
    "alcoholism_format_noMHC_vs_anxiety_noMHC.fit.png",
    "alcoholism_format_noMHC_vs_bmi_noMHC.fit.png",
    "alcoholism_format_noMHC_vs_chronic_airway_obstruction_noMHC.fit.png",
    "alcoholism_format_noMHC_vs_sleepapno_noMHC.fit.png",
    "alcoholism_format_noMHC_vs_depression_pgc_format_eaf_noMHC.png",
    "bipolar_format_noMHC_vs_bmi_format_noMHC.fit.png",
    "bipolar_format_noMHC_vs_chronic_airway_obstruction_format_noMHC.fit.png",
    "bmi_format_noMHC_vs_sleepapno_format_noMHC.fit.png",
    "chronic_airway_obstruction_format_noMHC_vs_headache_format_noMHC.fit.png",
    "chronic_airway_obstruction_format_noMHC_vs_sleepapno_format_noMHC.fit.png"
  )
)

# Set the path to your MiXeR results directory
mixer_results_dir <- "../Mixer/results_biv/results/"

# Function to read and prepare each PNG as a ggplot
read_png_as_ggplot <- function(file_path, title) {
  if(file.exists(file_path)) {
    img <- readPNG(file_path)
    g <- rasterGrob(img, interpolate = TRUE)
    
    ggplot() +
      annotation_custom(g, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
      labs(title = title) +
      theme_void() +
      theme(
        plot.title = element_text(size = 8, hjust = 0.5),
        plot.margin = margin(5, 5, 5, 5)
      )
  } else {
    # Create placeholder if file doesn't exist
    ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = "File not found", size = 3) +
      labs(title = title) +
      theme_void() +
      theme(plot.title = element_text(size = 8, hjust = 0.5))
  }
}
# Create list to store all plots
plot_list <- list()

# Create short titles for each pair
for(i in 1:nrow(mixer_file_mapping)) {
  file_path <- file.path(mixer_results_dir, mixer_file_mapping$mixer_file[i])
  
  # Create short title
  trait1 <-  mixer_file_mapping$row[i]
  trait2 <-  mixer_file_mapping$col[i]

  trait1 <- ifelse(trait1 == "Alcoholism", "Alcohol-related disorders", trait1)
  trait2 <- ifelse(trait2 == "Alcoholism", "Alcohol-related disorders", trait2)
  
  # Truncate long trait names
  #trait1 <- ifelse(nchar(trait1) > 15, paste0(substr(trait1, 1, 12), "..."), trait1)
  #trait2 <- ifelse(nchar(trait2) > 15, paste0(substr(trait2, 1, 12), "..."), trait2)
  
  title <- paste0(i, ". ", trait1, " vs\n", trait2)
  
  # Add annotation for analysis type
  #analysis_type <- ifelse(mixer_file_mapping$value[i] == 0, 
  #                       " (Zero rG)", " (Significant)")
  #title <- paste0(title, analysis_type)
  
  plot_list[[i]] <- read_png_as_ggplot(file_path, title)
}


plot_list_margined <- lapply(plot_list, function(p) {
  p + theme(
    plot.margin = inner_margin,
    plot.background = element_rect(fill = NA, colour = "grey85", linewidth = 0.2)
  )
})


# Create the combined plot with optimal layout and reduced spacing
combined_plot <- plot_grid(
  plotlist = plot_list_margined,
  ncol = 4,
  nrow = 6,
  labels = NULL,
  align = "hv",
  axis = "tb",
  hjust = 0,
  vjust = 1
)

# Add main title and save
final_plot <- plot_grid(
  ggplot() + 
    labs(title = "MiXeR Results: 23 Trait Pairs Analysis") +
    theme_void() +
    theme(plot.title = element_text(size = 16, hjust = 0.5, face = "bold")),
  combined_plot,
  ncol = 1,
  rel_heights = c(0.05, 0.95)
)

# Save high-resolution figure
ggsave(
  filename = "mixer_results_combined_23pairs.png",
  plot = final_plot,
  width = 20, 
  height = 20, 
  units = "in",
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = "mixer_results_combined_23pairs.pdf",
  plot = final_plot,
  width = 20, 
  height = 20, 
  units = "in",
  dpi = 300
)
