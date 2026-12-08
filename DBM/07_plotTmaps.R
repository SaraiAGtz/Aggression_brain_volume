#  DBM - invivo

#rm(list=ls())
# packages´ ---------------------------------------------------------------

library(tidyverse)
library(RMINC)
library(dplyr)
library(parallel)
library(lmerTest)
library(lme4)
library(magrittr)
library(janitor)
library(ggpubr)
library(effects)
library(grid)
library(MRIcrotome)

args <- commandArgs()
path <- args[6]

alpha_arg <- if (length(args) >= 7) args[7] else "none"
alpha <- if (tolower(alpha_arg) == "none") NA_real_ else as.numeric(alpha_arg)

valid_alpha <- c(0.01, 0.05, 0.1, 0.15, 0.2)
if (!is.na(alpha) && !alpha %in% valid_alpha) {
  stop("Invalid alpha. Use one of: 0.01, 0.05, 0.1, 0.15, 0.2, or 'none'.")
}

smooth <- args[8]
structures_names <- args[9]

# directories -------------------------------------------------------------
atlas=paste0(path,"/atlas/SIGMA_InVivo_Anatomical_Brain_Atlas.mnc")
anatVol=mincArray(mincGetVolume(paste0(path,"/atlas/template_model_to_final_target_brain.mnc")))
setwd(paste0(path,"/dbm/smooth_",smooth))
Models_file <- paste0(path,"/../data/Models.txt") %>% read.table(header = TRUE, sep = " ", quote = "\"") %>% as_tibble()

# Load data ---------------------------------------------------------------

rdata_files <- list.files(pattern = "\\.RData$")

for (rdata_file in rdata_files) {
  load(rdata_file)
}

# Detect how many Mod# or Model# exist in the workspace
mod_count <- sum(ls() %>% str_detect("^Mod\\d+$"))
which_model <- ls(pattern = "Model") %>% str_remove("Model")

# Check if Mod1 exists in the workspace
if (!exists("Mod1")) {
  for (i in which_model) {
    assign(paste0("Mod",i), get(paste0("Model",i)))
  }
}

# Check if the directory exists
if (!dir.exists(paste0(path, "/dbm/smooth_", smooth, "/fig_tmaps/"))) {
  dir.create(paste0(path, "/dbm/smooth_", smooth, "/fig_tmaps/"), recursive = TRUE)
}

# Needed inputs -----------------------------------------------------------

All_models <- ls(pattern = "^Mod\\d+$") %>%
  str_extract("\\d+") %>%
  as.numeric() %>%
  sort() %>%
  paste0("Mod", .)

Sex_name="Sexmale"

pos_linear_1 = "#ff7300"
pos_linear_2 = "#ffee00"
neg_linear_1 = "#422aa0"
neg_linear_2 = "#eee0ff"

pos_poly1_1 = "#ff7300"
pos_poly1_2 = "#ffee00"
neg_poly1_1 = "#422aa0"
neg_poly1_2 = "#eee0ff"

pos_poly2_1 = "#ff7300"
pos_poly2_2 = "#ffee00"
neg_poly2_1 = "#422aa0"
neg_poly2_2 = "#eee0ff"

# Functions --------------------------------------------------------------

generate_colormaps <- function(tFDR, tmax, pos_color, neg_color) {
  pospal <- colorRampPalette(pos_color, alpha = TRUE)(255)
  negpal <- colorRampPalette(neg_color, alpha = TRUE)(255)

  breakpointpos <- pospal[round(tFDR / tmax * 255) - 1]
  breakpointneg <- negpal[round(tFDR / tmax * 255) - 1]

  pospalalpha <- colorRampPalette(c(paste0(pos_color[1], "00"), breakpointpos), alpha = TRUE)(round(tFDR / tmax * 255) - 1)
  negpalalpha <- colorRampPalette(c(paste0(neg_color[1], "00"), breakpointneg), alpha = TRUE)(round(tFDR / tmax * 255) - 1)

  combinedpospal <- c(pospalalpha, pospal[round(tFDR / tmax * 255):length(pospal)])
  combinednegpal <- c(negpalalpha, negpal[round(tFDR / tmax * 255):length(negpal)])

  list(pos = combinedpospal, neg = combinednegpal)
}

# Function to create single ROI plots
# Function to create single ROI plots
create_single_roi_plots <- function(Mod, contrast_name, matching_peaks, anatVol, anatVol_min, anatVol_max, tmax, colormaps, stats, output_dir, filename_suffix = NULL) {
  single_dir <- paste0(output_dir, "/single")
  dir.create(single_dir, recursive = TRUE, showWarnings = FALSE)

  suffix_txt <- if (!is.null(filename_suffix) && nzchar(filename_suffix)) paste0("-", filename_suffix) else ""

  for (roi in 1:nrow(matching_peaks)) {
    roi_name <- matching_peaks$label_clean[roi]
   # png(paste0(single_dir, "/", Mod, "-", roi_name, suffix_txt, ".png"),
    #    height = 3, width = 3, units = "in", res = 300, bg = "transparent")
    # Extraer coordenadas x, y, z (redondeadas a 2 decimales para nombres de archivo limpios)
    x_c <- round(matching_peaks$x[roi], 2)
    y_c <- round(matching_peaks$y[roi], 2)
    z_c <- round(matching_peaks$z[roi], 2)
    coord_txt <- paste0("_coord[", x_c, "_", y_c, "_", z_c, "]")

    # Crear el nombre del archivo incluyendo el ROI y las coordenadas
    png(paste0(single_dir, "/", Mod, "-", roi_name, coord_txt, suffix_txt, ".png"),
        height = 3, width = 3, units = "in", res = 300, bg = "transparent")

    sliceSeries(nrow = 1, ncol = 1, begin = round(matching_peaks$d2[roi]), end = round(matching_peaks$d2[roi])) %>%
      anatomy(anatVol, low = anatVol_min + 0.5, high = anatVol_max-2) %>% #modify if is too gray or too white
      overlay(stats, low = 0, high = tmax, symmetric = TRUE, col = colormaps$pos, rCol = colormaps$neg) %>%
      draw()
    dev.off()
  }
}

# Function to create single ROI plots with contours
create_single_roi_plots_with_contours <- function(Mod, contrast_name, matching_peaks, anatVol, anatVol_min, anatVol_max, tmax, colormaps, stats, tFDR05, tFDR10, output_dir, filename_suffix = NULL) {
  contours_dir <- paste0(output_dir, "/single")
  dir.create(contours_dir, recursive = TRUE, showWarnings = FALSE)

  suffix_txt <- if (!is.null(filename_suffix) && nzchar(filename_suffix)) paste0("-", filename_suffix) else ""

  for (roi in 1:nrow(matching_peaks)) {
    roi_name <- matching_peaks$label_clean[roi]
    # Extraer coordenadas x, y, z (redondeadas a 2 decimales para nombres de archivo limpios)
    x_c <- round(matching_peaks$x[roi], 2)
    y_c <- round(matching_peaks$y[roi], 2)
    z_c <- round(matching_peaks$z[roi], 2)
    coord_txt <- paste0("_coord[", x_c, "_", y_c, "_", z_c, "]")

    # Crear el nombre del archivo incluyendo el ROI y las coordenadas
    png(paste0(contours_dir, "/", Mod, "-", roi_name, coord_txt, suffix_txt, ".png"),
        height = 3, width = 3, units = "in", res = 300, bg = "transparent")

    #png(paste0(contours_dir, "/", Mod, "-", roi_name, suffix_txt, ".png"),
     #   height = 3, width = 3, units = "in", res = 300, bg = "transparent")

    sliceSeries(nrow = 1, ncol = 1, begin = round(matching_peaks$d2[roi]), end = round(matching_peaks$d2[roi])) %>%
      anatomy(anatVol, low = anatVol_min + 0.5, high = anatVol_max-2) %>%
      overlay(stats, low = 0, high = tmax, symmetric = TRUE, col = colormaps$pos, rCol = colormaps$neg) %>%
     contours(abs(stats),
               levels = c(tFDR05, tFDR10),
               col = c("yellow","black"),
               lwd = c(1.2, 1.1),
               lty = c(3,1)) %>%
      draw()
    dev.off()
  }
}

# Function to create three-axis slice plots
create_three_axis_plots <- function(Mod, contrast_name, anatVol, anatVol_min, anatVol_max, tmax, colormaps, stats, output_dir, contour_level = NA_real_, filename_suffix = NULL) {
  multiple_dir <- paste0(output_dir, "/multiple")
  dir.create(multiple_dir, recursive = TRUE, showWarnings = FALSE)

  suffix_txt <- if (!is.null(filename_suffix) && nzchar(filename_suffix)) paste0("-", filename_suffix) else ""

  png(paste0(multiple_dir, "/", Mod, "-", contrast_name, "-csa", suffix_txt, ".png"),
      height = 15, width = 12, units = "in", res = 300, bg = "transparent")

  plot_obj <- sliceSeries(ncol = 9, nrow = 3, begin = round(dim(anatVol)[2] * 0.75), end = round(dim(anatVol)[2] * 0.15), dimension = 2) %>%
    anatomy(anatVol, low = anatVol_min + 0.5, high = anatVol_max-2) %>%
    overlay(stats, low = 0, high = tmax, symmetric = TRUE, col = colormaps$pos, rCol = colormaps$neg)

  if (!is.na(contour_level)) {
    plot_obj <- plot_obj %>%
      contours(abs(stats), levels = contour_level, col = "black", lwd = 0.7)
  }

  plot_obj <- plot_obj %>%
    sliceSeries(ncol = 6, begin = round(dim(anatVol)[1] * 0.2), end = round(dim(anatVol)[1] * 0.75), dimension = 1) %>%
    anatomy(anatVol, low = anatVol_min + 0.5, high = anatVol_max-2) %>%
    overlay(stats, low = 0, high = tmax, symmetric = TRUE, col = colormaps$pos, rCol = colormaps$neg)

  if (!is.na(contour_level)) {
    plot_obj <- plot_obj %>%
      contours(abs(stats), levels = contour_level, col = "black", lwd = 0.7)
  }

  plot_obj <- plot_obj %>%
    sliceSeries(ncol = 10, begin = round(dim(anatVol)[3] * 0.3), end = round(dim(anatVol)[3] * 0.75), dimension = 3) %>%
    anatomy(anatVol, low = anatVol_min + 0.5, high = anatVol_max-2) %>%
    overlay(stats, low = 0, high = tmax, symmetric = TRUE, col = colormaps$pos, rCol = colormaps$neg)

  if (!is.na(contour_level)) {
    plot_obj <- plot_obj %>%
      contours(abs(stats), levels = contour_level, col = "black", lwd = 0.7)
  }

  plot_obj %>% draw(layout = "row")
  dev.off()
}

#plot_threshold_maps <- function(Mod, contrast_name, matching_peaks, anatVol, anatVol_min, anatVol_max, tmax, pos_color, neg_color, stats, threshold_value, threshold_alpha, threshold_label, output_dir, selected_alpha = NA_real_) {
 # if (is.na(threshold_value)) {
  #  return(invisible(NULL))
  #}
 plot_threshold_maps <- function(Mod, contrast_name, matching_peaks, anatVol, anatVol_min, anatVol_max, tmax, pos_color, neg_color, stats, threshold_value, tFDR05_val, tFDR10_val, threshold_alpha, threshold_label, output_dir, selected_alpha = NA_real_) {

  if (is.na(threshold_value)) {
    return(invisible(NULL))
  }

  print(paste0("Creating plots with ", threshold_label, " = ", threshold_value))
  colormaps <- generate_colormaps(threshold_value, tmax, pos_color, neg_color)
  use_contours <- !is.na(selected_alpha) && isTRUE(all.equal(selected_alpha, threshold_alpha))

  if (use_contours) {
    create_single_roi_plots_with_contours(
      Mod = Mod,
      contrast_name = contrast_name,
      matching_peaks = matching_peaks,
      anatVol = anatVol,
      anatVol_min = anatVol_min,
      anatVol_max = anatVol_max,
      tmax = tmax,
      colormaps = colormaps,
      stats = stats,
      tFDR05 = tFDR05_val,
      tFDR10 = tFDR10_val,
      output_dir = output_dir,
      filename_suffix = threshold_label
    )
  } else {
    create_single_roi_plots(
      Mod = Mod,
      contrast_name = contrast_name,
      matching_peaks = matching_peaks,
      anatVol = anatVol,
      anatVol_min = anatVol_min-0.5,
      anatVol_max = anatVol_max,
      tmax = tmax,
      colormaps = colormaps,
      stats = stats,
      output_dir = output_dir,
      filename_suffix = threshold_label
    )
  }

  create_three_axis_plots(
    Mod = Mod,
    contrast_name = contrast_name,
    anatVol = anatVol,
    anatVol_min = anatVol_min-0.5,
    anatVol_max = anatVol_max,
    tmax = tmax,
    colormaps = colormaps,
    stats = stats,
    output_dir = output_dir,
    contour_level = if (use_contours) threshold_value else NA_real_,
    filename_suffix = threshold_label
  )
}

# Function to extract peaks from CSV files in model directory
extract_peaks_from_model_dir <- function(peaks_dir) {
  peaks_files <- list.files(path = peaks_dir, pattern = "\\.csv$", full.names = TRUE)

  # Exclude summary files
  peaks_files <- peaks_files[!grepl("peaks_summary|jacobians_extracted", peaks_files)]

  if (length(peaks_files) == 0) {
    return(NULL)
  }

  all_peaks <- map_df(peaks_files, ~ {
    read_csv(.x, show_col_types = FALSE) %>%
      mutate(csv_file = basename(.x) %>% str_remove("\\.csv$"))
  })

  return(all_peaks)
}

# Plot Tmaps --------------------------------------------------------------

print(paste0("Selected alpha for contours: ", ifelse(is.na(alpha), "none", alpha)))

for (i in 1:nrow(Models_file)) {

  print("---------------------------------------------------")
  print(paste0("Running model ", i, " of ", nrow(Models_file), " with formula: ", Models_file$Model[i]))

  column_group_subgroup <- Models_file$Model[i] %>% grepl("Group", .) %>% ifelse("Group", "Subgroup")

  # Data loading and filtering logic
  if (Models_file$Group[i] == "none" && Models_file$Subgroup[i] == "none" && Models_file$Sex[i] == "none") {
    Jdata <- read_csv(paste0(path,"/dbm/data/DBM_dataset_",smooth,".csv")) %>%
      mutate(across(where(is.character) & !all_of("Subject"), ~ as.factor(tolower(.)))) %>%
      mutate(Group = if ("Group" %in% names(.)) factor(tolower(Group)) %>% relevel(ref = "ctrl") else "none") %>%
      mutate(Subgroup = if ("Subgroup" %in% names(.)) factor(tolower(Subgroup)) %>% relevel(ref = "ctrl") else "none") %>%
      mutate(Sex = if ("Sex" %in% names(.)) factor(tolower(Sex)) %>% relevel(ref = "female") else "none")
  } else if (Models_file$Group[i] != "none" && Models_file$Subgroup[i] == "none" && Models_file$Sex[i] == "none") {
    filtering <- str_split(Models_file$Group[i], ",")[[1]]
    Jdata <- read_csv(paste0(path,"/dbm/data/DBM_dataset_",smooth,".csv")) %>%
      filter(Group %in% filtering[1:length(filtering)]) %>%
      mutate(across(where(is.character) & !all_of("Subject"), ~ as.factor(tolower(.)))) %>%
      mutate(Group = if ("Group" %in% names(.)) {
        group_levels <- unique(tolower(Group))
        if (tolower(filtering[[1]]) %in% group_levels) {
          factor(tolower(Group)) %>% relevel(ref = tolower(filtering[[1]]))
        } else {
          factor(tolower(Group))
        }
      } else "none") %>%
      mutate(Subgroup = if ("Subgroup" %in% names(.)) {
        subgroup_levels <- unique(tolower(Subgroup))
        if (tolower(filtering[[1]]) %in% subgroup_levels) {
          factor(tolower(Subgroup)) %>% relevel(ref = tolower(filtering[[1]]))
        } else {
          factor(tolower(Subgroup))
        }
      } else "none") %>%
      mutate(Sex = if ("Sex" %in% names(.)) factor(tolower(Sex)) %>% relevel(ref = "female") else "none")
  } else if (Models_file$Group[i] == "none" && Models_file$Subgroup[i] != "none" && Models_file$Sex[i] == "none") {
    filtering <- str_split(Models_file$Subgroup[i], ",")[[1]]
    Jdata <- read_csv(paste0(path,"/dbm/data/DBM_dataset_",smooth,".csv")) %>%
      filter(Subgroup %in% filtering[1:length(filtering)]) %>%
      mutate(across(where(is.character) & !all_of("Subject"), ~ as.factor(tolower(.)))) %>%
      mutate(Group = if ("Group" %in% names(.)) {
        group_levels <- unique(tolower(Group))
        if ("ctrl" %in% group_levels) {
          factor(tolower(Group)) %>% relevel(ref = "ctrl")
        } else {
          factor(tolower(Group))
        }
      } else "none") %>%
      mutate(Subgroup = if ("Subgroup" %in% names(.)) {
        subgroup_levels <- unique(tolower(Subgroup))
        if (tolower(filtering[[1]]) %in% subgroup_levels) {
          factor(tolower(Subgroup)) %>% relevel(ref = tolower(filtering[[1]]))
        } else {
          factor(tolower(Subgroup))
        }
      } else "none") %>%
      mutate(Sex = if ("Sex" %in% names(.)) factor(tolower(Sex)) %>% relevel(ref = "female") else "none")
  } else if (Models_file$Group[i] == "none" && Models_file$Subgroup[i] == "none" && Models_file$Sex[i] != "none") {
    filtering <- str_split(Models_file$Sex[i], ",")[[1]]
    Jdata <- read_csv(paste0(path,"/dbm/data/DBM_dataset_",smooth,".csv")) %>%
      filter(Sex %in% filtering[1:length(filtering)]) %>%
      mutate(across(where(is.character) & !all_of("Subject"), ~ as.factor(tolower(.)))) %>%
      mutate(Group = if ("Group" %in% names(.)) {
        group_levels <- unique(tolower(Group))
        if ("ctrl" %in% group_levels) {
          factor(tolower(Group)) %>% relevel(ref = "ctrl")
        } else {
          factor(tolower(Group))
        }
      } else "none") %>%
      mutate(Subgroup = if ("Subgroup" %in% names(.)) {
        subgroup_levels <- unique(tolower(Subgroup))
        if ("ctrl" %in% subgroup_levels) {
          factor(tolower(Subgroup)) %>% relevel(ref = "ctrl")
        } else {
          factor(tolower(Subgroup))
        }
      } else "none") %>%
      mutate(Sex = if ("Sex" %in% names(.)) {
        sex_levels <- unique(tolower(Sex))
        if (tolower(filtering[[1]]) %in% sex_levels) {
          factor(tolower(Sex)) %>% relevel(ref = tolower(filtering[[1]]))
        } else {
          factor(tolower(Sex))
        }
      } else "none")
  } else if (Models_file$Group[i] != "none" && Models_file$Subgroup[i] != "none" && Models_file$Sex[i] == "none") {
    filtering_group <- str_split(Models_file$Group[i], ",")[[1]]
    filtering_subgroup <- str_split(Models_file$Subgroup[i], ",")[[1]]
    Jdata <- read_csv(paste0(path,"/dbm/data/DBM_dataset_",smooth,".csv")) %>%
      filter(Group %in% filtering_group[1:length(filtering_group)] &
        Subgroup %in% filtering_subgroup[1:length(filtering_subgroup)]) %>%
      mutate(across(where(is.character) & !all_of("Subject"), ~ as.factor(tolower(.)))) %>%
      mutate(Group = if ("Group" %in% names(.)) {
        group_levels <- unique(tolower(Group))
        if (tolower(filtering_group[[1]]) %in% group_levels) {
          factor(tolower(Group)) %>% relevel(ref = tolower(filtering_group[[1]]))
        } else {
          factor(tolower(Group))
        }
      } else "none") %>%
      mutate(Subgroup = if ("Subgroup" %in% names(.)) {
        subgroup_levels <- unique(tolower(Subgroup))
        if (tolower(filtering_subgroup[[1]]) %in% subgroup_levels) {
          factor(tolower(Subgroup)) %>% relevel(ref = tolower(filtering_subgroup[[1]]))
        } else {
          factor(tolower(Subgroup))
        }
      } else "none") %>%
      mutate(Sex = if ("Sex" %in% names(.)) factor(tolower(Sex)) %>% relevel(ref = "female") else "none")
  } else if (Models_file$Group[i] != "none" && Models_file$Subgroup[i] == "none" && Models_file$Sex[i] != "none") {
    filtering_sex <- str_split(Models_file$Sex[i], ",")[[1]]
    filtering_group <- str_split(Models_file$Group[i], ",")[[1]]
    Jdata <- read_csv(paste0(path,"/dbm/data/DBM_dataset_",smooth,".csv")) %>%
      filter(Group %in% filtering_group[1:length(filtering_group)] &
        Sex %in% filtering_sex[1:length(filtering_sex)]) %>%
      mutate(across(where(is.character) & !all_of("Subject"), ~ as.factor(tolower(.)))) %>%
      mutate(Group = if ("Group" %in% names(.)) {
        group_levels <- unique(tolower(Group))
        if (tolower(filtering_group[[1]]) %in% group_levels) {
          factor(tolower(Group)) %>% relevel(ref = tolower(filtering_group[[1]]))
        } else {
          factor(tolower(Group))
        }
      } else "none") %>%
      mutate(Subgroup = if ("Subgroup" %in% names(.)) {
        subgroup_levels <- unique(tolower(Subgroup))
        if ("ctrl" %in% subgroup_levels) {
          factor(tolower(Subgroup)) %>% relevel(ref = "ctrl")
        } else {
          factor(tolower(Subgroup))
        }
      } else "none") %>%
      mutate(Sex = if ("Sex" %in% names(.)) {
        sex_levels <- unique(tolower(Sex))
        if (tolower(filtering_sex[[1]]) %in% sex_levels) {
          factor(tolower(Sex)) %>% relevel(ref = tolower(filtering_sex[[1]]))
        } else {
          factor(tolower(Sex))
        }
      } else "none")
  } else if (Models_file$Group[i] == "none" && Models_file$Subgroup[i] != "none" && Models_file$Sex[i] != "none") {
    filtering_subgroup <- str_split(Models_file$Subgroup[i], ",")[[1]]
    filtering_sex <- str_split(Models_file$Sex[i], ",")[[1]]
    Jdata <- read_csv(paste0(path,"/dbm/data/DBM_dataset_",smooth,".csv")) %>%
      filter(Subgroup %in% filtering_subgroup[1:length(filtering_subgroup)] &
        Sex %in% filtering_sex[1:length(filtering_sex)]) %>%
      mutate(across(where(is.character) & !all_of("Subject"), ~ as.factor(tolower(.)))) %>%
      mutate(Group = if ("Group" %in% names(.)) {
        group_levels <- unique(tolower(Group))
        if ("ctrl" %in% group_levels) {
          factor(tolower(Group)) %>% relevel(ref = "ctrl")
        } else {
          factor(tolower(Group))
        }
      } else "none") %>%
      mutate(Subgroup = if ("Subgroup" %in% names(.)) {
        subgroup_levels <- unique(tolower(Subgroup))
        if (tolower(filtering_subgroup[[1]]) %in% subgroup_levels) {
          factor(tolower(Subgroup)) %>% relevel(ref = tolower(filtering_subgroup[[1]]))
        } else {
          factor(tolower(Subgroup))
        }
      } else "none") %>%
      mutate(Sex = if ("Sex" %in% names(.)) {
        sex_levels <- unique(tolower(Sex))
        if (tolower(filtering_sex[[1]]) %in% sex_levels) {
          factor(tolower(Sex)) %>% relevel(ref = tolower(filtering_sex[[1]]))
        } else {
          factor(tolower(Sex))
        }
      } else "none")
  } else if (Models_file$Group[i] != "none" && Models_file$Subgroup[i] != "none" && Models_file$Sex[i] != "none") {
    filtering_group <- str_split(Models_file$Group[i], ",")[[1]]
    filtering_subgroup <- str_split(Models_file$Subgroup[i], ",")[[1]]
    filtering_sex <- str_split(Models_file$Sex[i], ",")[[1]]
    Jdata <- read_csv(paste0(path,"/dbm/data/DBM_dataset_",smooth,".csv")) %>%
      filter(Group %in% filtering_group[1:length(filtering_group)] &
        Subgroup %in% filtering_subgroup[1:length(filtering_subgroup)] &
        Sex %in% filtering_sex[1:length(filtering_sex)]) %>%
      mutate(across(where(is.character) & !all_of("Subject"), ~ as.factor(tolower(.)))) %>%
      mutate(Group = if ("Group" %in% names(.)) {
        group_levels <- unique(tolower(Group))
        if (tolower(filtering_group[[1]]) %in% group_levels) {
          factor(tolower(Group)) %>% relevel(ref = tolower(filtering_group[[1]]))
        } else {
          factor(tolower(Group))
        }
      } else "none") %>%
      mutate(Subgroup = if ("Subgroup" %in% names(.)) {
        subgroup_levels <- unique(tolower(Subgroup))
        if (tolower(filtering_subgroup[[1]]) %in% subgroup_levels) {
          factor(tolower(Subgroup)) %>% relevel(ref = tolower(filtering_subgroup[[1]]))
        } else {
          factor(tolower(Subgroup))
        }
      } else "none") %>%
      mutate(Sex = if ("Sex" %in% names(.)) {
        sex_levels <- unique(tolower(Sex))
        if (tolower(filtering_sex[[1]]) %in% sex_levels) {
          factor(tolower(Sex)) %>% relevel(ref = tolower(filtering_sex[[1]]))
        } else {
          factor(tolower(Sex))
        }
      } else "none")
  } else {
    print("Error in filtering criteria. Check the Models.txt file.")
  }

  column_group <- column_group_subgroup
  Mods <- All_models[i] %>% discard(is.na)

  # Load thresholds from saved CSV files
  Allthresholds <- Mods %>%
    map(~ paste0("fdr",.x)) %>%
    map(~ attr(get(.x), "thresholds")) %>%
    set_names(Mods)

  # Filter out NULL thresholds
  Allthresholds <- Allthresholds[!sapply(Allthresholds, is.null)]

  if (length(Allthresholds) == 0) {
    print(paste0("No threshold files found for model iteration ", i, ". Skipping..."))
    next
  }

  AlldimThr <- Allthresholds %>% map(~ dimnames(.x)[[2]][] )

  print(paste0("Column group: ", column_group))
  print("---------------------------------------------------")
  print("---------------------------------------------------")

  # Process each model
  for (Mod in Mods) {

    print(paste0("Processing model: ", Mod))

    # Create model-specific output directory
    mod_output_dir <- paste0(path, "/dbm/smooth_", smooth, "/fig_tmaps/", Mod)
    dir.create(mod_output_dir, recursive = TRUE, showWarnings = FALSE)

    # Load peaks from model directory
    peaks_dir <- paste0(path, "/dbm/smooth_", smooth, "/Peaks/", Mod)
    all_peaks <- extract_peaks_from_model_dir(peaks_dir)

    if (is.null(all_peaks) || nrow(all_peaks) == 0) {
      print(paste0("No peaks found for ", Mod, ". Skipping..."))
      next
    }

    # Add clean label column for directory names
    all_peaks <- all_peaks %>%
      mutate(label_clean = label %>% make_clean_names())

    # Get thresholds for this model
    thresholds <- Allthresholds[[Mod]]
    dimThr <- dimnames(thresholds)[[2]]

    # Debug: print available threshold columns
    print(paste0("Available threshold columns for ", Mod, ":"))
    print(dimThr)

    # Process each threshold column that has values
    for (threshold_col in dimThr) {

      # Skip if column is empty or label column
      if (threshold_col == "" || !str_detect(threshold_col, "^tvalue-")) {
        next
      }

      contrast_name <- threshold_col %>% make_clean_names()

      print(paste0("Processing threshold column: ", threshold_col, " (contrast: ", contrast_name, ")"))

      # Find matching peaks CSV file
      # The CSV filename should match the contrast name
      matching_peaks <- all_peaks %>% filter(csv_file == contrast_name) %>%
        mutate(label_clean=label %>% make_clean_names())

      if (nrow(matching_peaks) == 0) {
        print(paste0("No peaks found for contrast: ", contrast_name, ". Skipping..."))
        next
      }

      print(paste0("Found ", nrow(matching_peaks), " peaks for contrast: ", contrast_name))

      # Create contrast-specific subdirectory
      contrast_output_dir <- paste0(mod_output_dir, "/", contrast_name)
      dir.create(contrast_output_dir, recursive = TRUE, showWarnings = FALSE)

      # Extract threshold values
      thresholds_vals <- thresholds[, threshold_col]
      tFDR01L <- thresholds_vals["0.01"] %>% as.numeric() %>% round(2)
      tFDR05L <- thresholds_vals["0.05"] %>% as.numeric() %>% round(2)
      tFDR1L <- thresholds_vals["0.1"] %>% as.numeric() %>% round(2)
      tFDR15L <- thresholds_vals["0.15"] %>% as.numeric() %>% round(2)
      tFDR2L <- thresholds_vals["0.2"] %>% as.numeric() %>% round(2)

      # Get stats for this contrast
      stats <- mincArray(get(Mod), threshold_col)
      tmax <- max(abs(matching_peaks$value), na.rm = TRUE)
      anatVol_min <- min(anatVol)
      anatVol_max <- max(anatVol)

      print(paste("tFDR values:", "tFDR01L =", tFDR01L, ", tFDR05L =", tFDR05L,
                  ", tFDR1L =", tFDR1L, ", tFDR15L =", tFDR15L, ", tFDR2L =", tFDR2L))
      print(paste("tmax =", tmax))

      # Determine if polynomial and set colors
      is_contrast_poly <- str_detect(threshold_col, "poly")

      print(paste0("The model is poly?: ",is_contrast_poly))
      if (is_contrast_poly) {
        # Extract poly degree from column name
        poly_degree <- str_extract(threshold_col, "\\)\\s*(\\d+)") %>%
          str_extract("\\d+") %>%
          as.numeric()
        print(paste0("poly degree: ",poly_degree))
        if (poly_degree == 1) {
          pos_color <- c(pos_poly1_1, pos_poly1_2)
          neg_color <- c(neg_poly1_1, neg_poly1_2)
        } else {
          pos_color <- c(pos_poly2_1, pos_poly2_2)
          neg_color <- c(neg_poly2_1, neg_poly2_2)
        }
      } else {
        pos_color <- c(pos_linear_1, pos_linear_2)
        neg_color <- c(neg_linear_1, neg_linear_2)
      }

      print("--------------------------------------------------------------------------")

      # Standard plot without contours
      print("Creating plots with t-value = 4 for standard")
      colormaps <- generate_colormaps(4, tmax, pos_color, neg_color)
      create_single_roi_plots(
        Mod = Mod,
        contrast_name = contrast_name,
        matching_peaks = matching_peaks,
        anatVol = anatVol,
        anatVol_min = anatVol_min,
        anatVol_max = anatVol_max,
        tmax = tmax,
        colormaps = colormaps,
        stats = stats,
        output_dir = contrast_output_dir,
        filename_suffix = "t4_standard"
      )
      create_three_axis_plots(
        Mod = Mod,
        contrast_name = contrast_name,
        anatVol = anatVol,
        anatVol_min = anatVol_min,
        anatVol_max = anatVol_max,
        tmax = tmax,
        colormaps = colormaps,
        stats = stats,
        output_dir = contrast_output_dir,
        contour_level = NA_real_,
        filename_suffix = "t4_standard"
      )

       # Export only the threshold selected by alpha
      if (!is.na(alpha)) {
        selected_threshold <- switch(
          as.character(alpha),
          "0.01" = list(value = tFDR01L, label = "tFDR01L", alpha = 0.01),
          "0.05" = list(value = tFDR05L, label = "tFDR05L", alpha = 0.05),
          "0.1"  = list(value = tFDR1L,  label = "tFDR1L",  alpha = 0.1),
          "0.15" = list(value = tFDR15L, label = "tFDR15L", alpha = 0.15),
          "0.2"  = list(value = tFDR2L,  label = "tFDR2L",  alpha = 0.2),
          NULL
        )

        if (!is.null(selected_threshold) && !is.na(selected_threshold$value)) {
          plot_threshold_maps(
            Mod = Mod,
            contrast_name = contrast_name,
            matching_peaks = matching_peaks,
            anatVol = anatVol,
            anatVol_min = anatVol_min,
            anatVol_max = anatVol_max,
            tmax = tmax,
            pos_color = pos_color,
            neg_color = neg_color,
            stats = stats,
            threshold_value = selected_threshold$value,
            #tFDR05_val = tFDR05L,
            #tFDR10_val = tFDR1L,
            tFDR05_val = tFDR15L,  #aquí modifica el contorno según los modelos
            tFDR10_val = tFDR2L,
            threshold_alpha = selected_threshold$alpha,
            threshold_label = selected_threshold$label,
            output_dir = contrast_output_dir,
            selected_alpha = alpha
          )
        } else {
          print(paste0("Selected alpha ", alpha, " has no valid threshold for contrast: ", contrast_name))
        }
      } else {
        print("No alpha selected. Only t4_standard plot will be exported.")
      }

      print(paste0("Finished processing contrast: ", contrast_name))
    }
  }
}

print("T-map plotting complete!")
print(paste0("Results saved in ~/fig_tmaps/ organized by model and contrast (e.g., ~/fig_tmaps/Mod1/Intercept/, ~/fig_tmaps/Mod1/Age/, etc.)"))
