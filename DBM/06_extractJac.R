# filepath: /scratch/jrasgado/neuropsytox_utils/code/smri/06_extractJac.R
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

args <- commandArgs()
path <- args[6]
smooth <- args[7]
fdr_alpha <- args[8]
structures_names <- args[9]

# Set up parallel cluster
n_cores <- 60
cl <- makeCluster(n_cores)
clusterEvalQ(cl, {
  library(RMINC)
  library(dplyr)
  library(stringr)
  library(janitor)
})

# directories -------------------------------------------------------------

atlas <- paste0(path,"/atlas/SIGMA_InVivo_Anatomical_Brain_Atlas.mnc")
setwd(paste0(path,"/dbm/smooth_",smooth,"/"))
Models_file <- paste0(path,"/../data/Models.txt") %>%
  read.table(header = TRUE, sep = " ", quote = "\"") %>%
  as_tibble()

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

All_models <- ls(pattern = "^Mod\\d+$") %>%
  str_extract("\\d+") %>%
  as.numeric() %>%
  sort() %>%
  paste0("Mod", .)

# Functions ---------------------------------------------------------------

# Helper function to extract significant columns from tvalue matrix
extract_significant_columns <- function(tvalue_matrix, column_pattern, fdr_threshold) {
  col_names <- dimnames(tvalue_matrix)[[2]]
  matching_cols <- col_names[str_detect(col_names, column_pattern)]

  # Filter out NA values
  matching_cols <- matching_cols[!is.na(tvalue_matrix[fdr_threshold, matching_cols])]

  return(matching_cols)
}

# Helper function to create peaks and organize by model
extract_and_save_peaks <- function(model_obj, column_name, threshold, atlas,
                                   structures_names, mod_name, output_dir) {
  tryCatch({
    peaks <- mincFindPeaks(model_obj, column = column_name, direction = "both",
                          threshold = threshold, minDistance = 3)
    if (!is.null(peaks) && nrow(peaks) > 0) {
      peaks <- mincLabelPeaks(peaks, atlas, defs = structures_names)
      return(peaks)
    }
    return(NULL)
  }, error = function(e) {
    message("Error extracting peaks for ", column_name, " in ", mod_name, ": ", e)
    return(NULL)
  })
}

# Running the peaks voxel extraction ------------------------------------

allmod_peaks <- list()
all_jacobian_data <- list()  # Store jacobian data by model

for (i in 1:nrow(Models_file)) {

  print("---------------------------------------------------")
  print(paste0("Running model ", i, " of ", nrow(Models_file), " with formula: ", Models_file$Model[i]))

  column_group_subgroup <- Models_file$Model[i] %>%
    grepl("Group", .) %>%
    ifelse("Group", "Subgroup")

  # Build filtering conditions
  filter_group    <- if ("Group"    %in% names(Models_file) && Models_file$Group[i]    != "none") str_split(Models_file$Group[i],    ",")[[1]] else NULL
  filter_subgroup <- if ("Subgroup" %in% names(Models_file) && Models_file$Subgroup[i] != "none") str_split(Models_file$Subgroup[i], ",")[[1]] else NULL
  filter_sex      <- if ("Sex"      %in% names(Models_file) && Models_file$Sex[i]      != "none") str_split(Models_file$Sex[i],      ",")[[1]] else NULL
  filter_session  <- if ("Session"  %in% names(Models_file) && Models_file$Session[i]  != "none") str_split(Models_file$Session[i],  ",")[[1]] else NULL

  Jdata <- read_csv(paste0(path,"/dbm/data/DBM_dataset_",smooth,".csv")) %>%
    mutate(across(where(is.character) & !all_of("Subject"), ~ as.character(.)))

  if (!is.null(filter_group))    Jdata <- Jdata %>% filter(Group    %in% filter_group)
  if (!is.null(filter_subgroup)) Jdata <- Jdata %>% filter(Subgroup %in% filter_subgroup)
  if (!is.null(filter_sex))      Jdata <- Jdata %>% filter(tolower(Sex)     %in% tolower(filter_sex))
  if (!is.null(filter_session))  Jdata <- Jdata %>% filter(tolower(Session) %in% tolower(filter_session))

  Jdata <- Jdata %>%
    mutate(across(where(is.character) & !all_of("Subject"), ~ as.factor(tolower(.)))) %>%
    mutate(Group = if ("Group" %in% names(.)) {
      grp_lvls <- unique(tolower(Group))
      ref <- if (!is.null(filter_group) && tolower(filter_group[[1]]) %in% grp_lvls) tolower(filter_group[[1]]) else if ("ctrl" %in% grp_lvls) "ctrl" else grp_lvls[1]
      factor(tolower(Group)) %>% relevel(ref = ref)
    } else "none") %>%
    mutate(Subgroup = if ("Subgroup" %in% names(.)) {
      sub_lvls <- unique(tolower(Subgroup))
      ref <- if (!is.null(filter_subgroup) && tolower(filter_subgroup[[1]]) %in% sub_lvls) tolower(filter_subgroup[[1]]) else if ("ctrl" %in% sub_lvls) "ctrl" else sub_lvls[1]
      factor(tolower(Subgroup)) %>% relevel(ref = ref)
    } else "none") %>%
    mutate(Sex = if ("Sex" %in% names(.)) {
      sex_lvls <- unique(tolower(Sex))
      ref <- if (!is.null(filter_sex) && tolower(filter_sex[[1]]) %in% sex_lvls) tolower(filter_sex[[1]]) else if ("female" %in% sex_lvls) "female" else sex_lvls[1]
      factor(tolower(Sex)) %>% relevel(ref = ref)
    } else "none") %>%
    mutate(Session = if ("Session" %in% names(.)) {
      ses_lvls <- unique(tolower(Session))
      ref <- if (!is.null(filter_session) && tolower(filter_session[[1]]) %in% ses_lvls) tolower(filter_session[[1]]) else ses_lvls[1]
      factor(tolower(Session)) %>% relevel(ref = ref)
    } else "none")

  column_group <- column_group_subgroup
  Groups <- unique(Jdata[[column_group]])

  Mods <- All_models[i] %>% discard(is.na)

  Allthresholds <- Mods %>%
    map(~ paste0("fdr",.x)) %>%
    map(~ attr(get(.x), "thresholds")) %>%
    set_names(Mods)

  dimThr <- Allthresholds %>% map(~ dimnames(.x)[[2]][])

  # Check for polynomial Age terms and identify if Age or Session is present
  is_poly <- any(dimThr %>% map_lgl(~ any(str_detect(.x, "poly\\(Age, 2\\)"))))
  is_age_or_session <- dimThr %>%
    map(~ if (any(str_detect(tail(.x, 1), "Age"))) "Age"
        else if (any(str_detect(tail(.x, 1), "Session"))) "Session"
        else NA_character_)

  print(paste0("Column group: ", column_group))
  print(paste0("Groups: ", paste(Groups, collapse = ", ")))

  # Get the t-value and find peaks by model -----------------------------------

  model_peaks_list <- list()  # Store peaks for this iteration organized by model


  for (mod_name in Mods) {

# =================================================================
    # agregué este bloque para que salte los modelos ya hechos y continue
    jac_file_check <- file.path("Peaks", mod_name, "jacobians_extracted.csv")
    if (file.exists(jac_file_check)) {
        print(paste0("El ", mod_name, " ya tiene los jacobianos extraídos. Saltando..."))
        next
    }
    # =================================================================

    print(paste0("Processing model: ", mod_name))

    intercept_file <- file.path("Peaks", mod_name, "tvalue_intercept.csv")
    if (file.exists(intercept_file)) {
      print(paste0("Skipping ", mod_name, " (found ", intercept_file, ")"))
      next
    }

    mod_thresholds <- Allthresholds[[mod_name]]
    col_names <- dimnames(mod_thresholds)[[2]]

    # Extract ALL tvalue columns (from Intercept to the last column)
    all_tvalue_cols <- col_names[str_detect(col_names, "^tvalue-")]

    # Filter out NA values in the threshold row
    significant_cols <- all_tvalue_cols[!is.na(mod_thresholds[fdr_alpha, all_tvalue_cols])]

    if (length(significant_cols) == 0) {
      print(paste0("No significant columns found in ", mod_name))
      model_peaks_list[[mod_name]] <- list()
      next
    }

    # Parallel peak extraction
    print(paste0("Extracting peaks for ", length(significant_cols), " columns"))

    # Export necessary objects to cluster
    clusterExport(cl, c("mod_name", "atlas", "structures_names", "mod_thresholds", "fdr_alpha"),
                  envir = environment())
    clusterExport(cl, mod_name, envir = .GlobalEnv)

    # Parallel execution
    peaks_results <- parLapply(cl, significant_cols, function(col) {
      threshold_val <- mod_thresholds[fdr_alpha, col]

      # Skip if threshold is NA
      if (is.na(threshold_val)) {
        return(list(col_clean = janitor::make_clean_names(col), peaks = NULL))
      }

      col_clean <- janitor::make_clean_names(col)

      peaks <- tryCatch({
        mincFindPeaks(get(mod_name), column = col, direction = "both",
                     threshold = threshold_val, minDistance = 3)
      }, error = function(e) {
        message("Error finding peaks for ", col, ": ", e)
        return(NULL)
      })

      if (!is.null(peaks) && nrow(peaks) > 0) {
        peaks <- mincLabelPeaks(peaks, atlas, defs = structures_names)
        return(list(col_clean = col_clean, peaks = peaks))
      }

      return(list(col_clean = col_clean, peaks = NULL))
    })

    # Organize results
    model_peaks_list[[mod_name]] <- list()
    for (result in peaks_results) {
      if (!is.null(result$peaks)) {
        model_peaks_list[[mod_name]][[result$col_clean]] <- result$peaks
      }
    }
  }

  # Save peaks organized by model
  if (length(model_peaks_list) > 0 && any(lengths(model_peaks_list) > 0)) {

    for (mod_name in names(model_peaks_list)) {

      if (length(model_peaks_list[[mod_name]]) == 0) {
        print(paste0("No peaks found for ", mod_name, ", skipping save"))
        next
      }

      # Create model-specific directory
      mod_dir <- file.path("Peaks", mod_name)
      dir.create(mod_dir, recursive = TRUE, showWarnings = FALSE)

      # Save peaks for each column
      for (col_clean in names(model_peaks_list[[mod_name]])) {
        peaks_df <- model_peaks_list[[mod_name]][[col_clean]]

        output_file <- file.path(mod_dir, paste0(col_clean, ".csv"))

        if (file.exists(output_file)) {
          print(paste0("Skipping existing file: ", output_file))
          next
        }

        tryCatch({
          write_csv(peaks_df, output_file)
          print(paste0("Saved peaks to ", output_file))
        }, error = function(e) {
          message("Error writing peaks for ", col_clean, ": ", e)
        })
      }

      # Extract jacobians for this model's peaks
      all_peaks_this_mod <- model_peaks_list[[mod_name]] %>%
        map_df(~ .x %>% mutate(label_clean = label %>% make_clean_names()),
               .id = "column_name")

      if (nrow(all_peaks_this_mod) > 0) {
        Jdata_jacobians <- Jdata

        for (o in seq(1:nrow(all_peaks_this_mod))) {
          roi_name <- paste0(all_peaks_this_mod$label_clean[o], "_",
                            all_peaks_this_mod$column_name[o])

          Jdata_jacobians[[roi_name]] <- tryCatch({
            mincGetWorldVoxel(Jdata$Subject,
                            all_peaks_this_mod$x[o],
                            all_peaks_this_mod$y[o],
                            all_peaks_this_mod$z[o])
          }, error = function(e) {
            message("Error extracting jacobian for ", roi_name, ": ", e)
            return(NA_real_)
          })
        }

        # Save jacobians by model
        jac_dir <- file.path("Peaks", mod_name)
        dir.create(jac_dir, recursive = TRUE, showWarnings = FALSE)

        jac_file <- file.path(jac_dir, "jacobians_extracted.csv")
        peaks_file <- file.path(jac_dir, "peaks_summary.csv")

        if (!file.exists(jac_file)) {
          tryCatch({
            write_csv(Jdata_jacobians, jac_file)
            print(paste0("Saved jacobians for ", mod_name))
          }, error = function(e) {
            message("Error writing jacobian files for ", mod_name, ": ", e)
          })
        } else {
          print(paste0("Skipping existing file: ", jac_file))
        }

        if (!file.exists(peaks_file)) {
          tryCatch({
            write_csv(all_peaks_this_mod, peaks_file)
          }, error = function(e) {
            message("Error writing peaks summary for ", mod_name, ": ", e)
          })
        } else {
          print(paste0("Skipping existing file: ", peaks_file))
        }

        all_jacobian_data[[mod_name]] <- Jdata_jacobians
      }
    }

  } else {
    print("No peaks found for any models in this iteration")
  }

  # Save thresholds (always, even if no significant columns)
  dir.create("Peaks/thresholds", recursive = TRUE, showWarnings = FALSE)

  Allthresholds %>% iwalk(~ tryCatch({
    write_csv(as.data.frame(.x),
             file = paste0("Peaks/thresholds/", .y, ".csv"))
  }, error = function(e) {
    message("Error writing thresholds for ", .y, ": ", e)
  }))

}  # end of for loop

# Clean up cluster
stopCluster(cl)

print("Peak extraction and jacobian extraction complete!")
print(paste0("Results saved in ~/Peaks/ organized by model (e.g., ~/Peaks/Mod1/, ~/Peaks/Mod2/, etc.)"))
