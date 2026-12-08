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
library(svglite)

args <- commandArgs()
path <- args[6]
smooth <- args[7]

# directories -------------------------------------------------------------
setwd(paste0(path,"/dbm/smooth_",smooth))
Models_file <- paste0(path,"/../data/Models.txt") %>% read.table(header = TRUE, sep = " ", quote = "\"") %>% as_tibble()

# Load data ---------------------------------------------------------------

rdata_files <- list.files(pattern = "\\.RData$")

for (rdata_file in rdata_files) {
  load(rdata_file)
}

# Detect how many Mod# or Model# exist in the workspace
mod_count <- sum(ls() %>% str_detect("^Mod\\d+$"))
which_model <- ls(pattern = "Mod") %>% str_remove("Model")

# Check if Mod1 exists in the workspace
if (!exists("Mod1")) {
  for (i in which_model) {
    assign(paste0("Mod",i), get(paste0("Model",i)))
  }
}

# Check if the directory exists
if (!dir.exists(paste0(path, "/dbm/smooth_", smooth, "/Trayectories"))) {
  dir.create(paste0(path, "/dbm/smooth_", smooth, "/Trayectories"), recursive = TRUE)
}

# Needed inputs -----------------------------------------------------------

All_models <- ls(pattern = "^Mod\\d+$") %>%
  str_extract("\\d+") %>%
  as.numeric() %>%
  sort() %>%
  paste0("Mod", .)

# Setting up the data -----------------------------------------------------
theme_settings <- theme(text = element_text(size=20),
                        axis.text.x = element_text(size=15))

# Read colors from colors_config.R file
source(paste0(path,"/../data/colors_config.R"))
pal <- ls(patter="pal_") %>% mget(inherits = TRUE) %>% unlist()

# Validate colors are valid hex
if (!all(grepl("^#[0-9A-Fa-f]{6}$", pal))) {
  stop("Invalid hex color format in colors_config.R")
}

# Check if any model contains poly
has_poly <- any(grepl("poly\\(Age", Models_file$Model, ignore.case = TRUE))

# Helper function to create a single trajectory plot ----------------------

create_trajectory_plot <- function(Jdata, ROI_col, mod_formula, roi_label, column2plot, palette_colors, use_poly = FALSE) {

  tryCatch({
    fit_model <- lmer(as.formula(paste0("`", ROI_col, "`~", mod_formula)), data = Jdata)

    # Determine temporal variable (Age or Session)
    has_age <- grepl("Age", mod_formula, ignore.case = TRUE)
    has_session <- grepl("Session", mod_formula, ignore.case = TRUE)

    if (has_session) {
      # For Session-based models
      temporal_var <- "Session"
      temporal_seq <- sort(unique(Jdata$Session))
    } else if (has_age) {
      # For Age-based models
      temporal_var <- "Age"
      temporal_seq <- seq(min(Jdata$Age, na.rm = TRUE), max(Jdata$Age, na.rm = TRUE), 1)
    } else {
      # Fallback
      temporal_var <- "Age"
      temporal_seq <- seq(min(Jdata$Age, na.rm = TRUE), max(Jdata$Age, na.rm = TRUE), 1)
    }

    # Determine effect terms based on column2plot
    effect_terms <- if (grepl("_sex$", column2plot, ignore.case = TRUE)) {
      main_vars <- str_split(column2plot, "_sex")[[1]][1]
      c(main_vars, "Sex", temporal_var)
    } else {
      c(column2plot, temporal_var)
    }

    # Create xlevels list dynamically
    xlevels_list <- list()
    xlevels_list[[temporal_var]] <- temporal_seq

    eff_data <- as_tibble(Effect(effect_terms,
                                  fit_model,
                                  xlevels = xlevels_list))

    # Create combined grouping column if needed
    if (grepl("_sex$", column2plot, ignore.case = TRUE)) {
      main_var <- str_split(column2plot, "_sex")[[1]][1]
      eff_data <- eff_data %>%
        mutate(!!column2plot := paste(.data[[main_var]], Sex, sep = "_"))
    }

    # Ensure the grouping column exists and is a factor
    eff_data <- eff_data %>%
      mutate(!!column2plot := factor(.data[[column2plot]]))

    # Rename temporal column to match the ggscatter call
    eff_data <- eff_data %>%
      rename(!!temporal_var := !!sym(temporal_var))

    p <- ggplot(Jdata, aes(x = .data[[temporal_var]], y = .data[[ROI_col]], color = .data[[column2plot]])) +
      geom_point(size = 2, alpha = 0.6) +
      geom_line(aes(group = RID), alpha = 0.11) +
      geom_line(data = eff_data, aes(y = fit, group = .data[[column2plot]]), size = 1.2, alpha = 0.8) +
      #geom_ribbon(data = eff_data, aes(y = fit, ymin = lower, ymax = upper, fill = .data[[column2plot]], group = .data[[column2plot]]),
            #alpha = 0.1, color = NA) +
      scale_color_manual(values = palette_colors) +
      scale_fill_manual(values = palette_colors) +
      labs(title = roi_label,
         x = if (temporal_var == "Session") "Session" else "Age (Post-Natal day)",
         y = "Local volume") +
      theme_classic() +
      theme(text = element_text(size = 20),
        axis.text.x = element_text(size = 15),
        plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        legend.position = "bottom")

    return(p)

  }, error = function(e) {
    warning(paste("Error creating plot for ROI", ROI_col, ":", e$message))
    return(NULL)
  })
}

# Main loop per Mod -------------------------------------------------------

for (i in 1:nrow(Models_file)) {

  Mod <- All_models[i]
  mod_formula <- Models_file$Model[i]
  mod_linear <- gsub("poly\\(Age\\s*,\\s*\\d+\\)", "Age", mod_formula)
  is_poly <- grepl("poly\\(Age", mod_formula, ignore.case = TRUE)

  print("---------------------------------------------------")
  print(paste0("Processing ", Mod, " (", i, "/", nrow(Models_file), ")"))
  print(paste0("Formula: ", mod_formula))

  # Load jacobians_extracted.csv for this Mod
  jac_file <- paste0(path, "/dbm/smooth_", smooth, "/Peaks/", Mod, "/jacobians_extracted.csv")

  if (!file.exists(jac_file)) {
    warning(paste0("jacobians_extracted.csv not found for ", Mod, ": ", jac_file, ". Skipping..."))
    next
  }

  # Load ROIs peaks for this Mod
  roi_files <- list.files(paste0(path, "/dbm/smooth_", smooth, "/Peaks/", Mod),
                           pattern = "\\.csv$", full.names = TRUE)
  roi_files <- roi_files[!grepl("jacobians_extracted|peaks_summary", roi_files)]

  if (length(roi_files) == 0) {
    warning(paste0("No ROI peak CSV files found for ", Mod, ". Skipping..."))
    next
  }

  ROIs_mod <- map_df(roi_files, ~ read_csv(.x, show_col_types = FALSE) %>%
                       mutate(contrast_file = basename(.x) %>% str_remove("\\.csv$")))

  # Load jacobians data
  Jdata <- read_csv(jac_file, show_col_types = FALSE) %>% drop_na()

  Jdata <- Jdata %>%
    mutate(across(where(is.character), as.factor)) %>%
    mutate(Group = relevel(Group, ref = "saline"))

  if ("Sex" %in% colnames(Jdata)) {
    Jdata <- Jdata %>%
      mutate(Group_sex = paste(Group, Sex, sep = "_"))
  }

  if (all(c("Sex", "Subgroup") %in% colnames(Jdata))) {
    Jdata <- Jdata %>%
      mutate(Subgroup_sex = paste(Subgroup, Sex, sep = "_"))
  }

  # Identify ROI columns - columns containing jacobian values per ROI
  # These are columns matching label names or numeric ROI columns
  roi_cols <- names(Jdata)[grepl("^(LMod|Mod|PMod|pMod|lMod)", names(Jdata))]

  # If no prefixed columns, try to detect ROI columns by exclusion of known metadata cols
  if (length(roi_cols) == 0) {
    meta_cols <- c("RID", "Age", "Group", "Subgroup", "Sex", "Group_sex", "Subgroup_sex",
                   "session", "Session", "timepoint", "Timepoint")
    roi_cols <- names(Jdata)[!names(Jdata) %in% meta_cols]
  }

  print(paste0("Found ", length(roi_cols), " ROI columns and ", nrow(ROIs_mod), " peak ROIs"))

  # Create base output directory for this Mod
  mod_tray_dir <- paste0(path, "/dbm/smooth_", smooth, "/Trayectories/", Mod)

  # ---- Loop over contrast files (tvalue columns) ----

  # Get unique contrast files from ROIs_mod
  contrast_files <- unique(ROIs_mod$contrast_file)

  print(paste0("Found ", length(contrast_files), " contrast files: ", paste(contrast_files, collapse = ", ")))

  for (contrast_name in contrast_files) {

    print(paste0("Processing contrast: ", contrast_name))

    # Filter ROIs for this contrast
    contrast_rois <- ROIs_mod %>% filter(contrast_file == contrast_name)

    if (nrow(contrast_rois) == 0) {
      print(paste0("No ROIs found for contrast: ", contrast_name, ". Skipping..."))
      next
    }

    # Create contrast-specific base directory
    contrast_dir <- paste0(mod_tray_dir, "/", contrast_name)
    dir.create(contrast_dir, recursive = TRUE, showWarnings = FALSE)

    # ---- Plot by column2plot type ----

    plot_configs <- list()

    # Group - Linear
    plot_configs[["Linear/Group"]] <- list(
      column2plot = "Group",
      palette = pal_group,
      mod_formula = mod_linear,
      check_col = NULL,
      check_formula = NULL
    )

    # Group - Poly
    if (is_poly) {
      plot_configs[["Poly/Group"]] <- list(
        column2plot = "Group",
        palette = pal_group,
        mod_formula = mod_formula,
        check_col = NULL,
        check_formula = NULL
      )
    }

    # Group_Sex - Linear
    if ("Sex" %in% colnames(Jdata) && grepl("Sex", mod_linear)) {
      plot_configs[["Linear/Group_Sex"]] <- list(
        column2plot = "Group_sex",
        palette = pal_groupsex,
        mod_formula = mod_linear,
        check_col = "Sex",
        check_formula = "Sex"
      )
    }

    # Group_Sex - Poly
    if (is_poly && "Sex" %in% colnames(Jdata) && grepl("Sex", mod_formula)) {
      plot_configs[["Poly/Group_Sex"]] <- list(
        column2plot = "Group_sex",
        palette = pal_groupsex,
        mod_formula = mod_formula,
        check_col = "Sex",
        check_formula = "Sex"
      )
    }

    # Subgroup - Linear
    if ("Subgroup" %in% colnames(Jdata) && grepl("Subgroup", mod_linear)) {
      plot_configs[["Linear/Subgroup"]] <- list(
        column2plot = "Subgroup",
        palette = pal_subgroup,
        mod_formula = mod_linear,
        check_col = "Subgroup",
        check_formula = "Subgroup"
      )
    }

    # Subgroup - Poly
    if (is_poly && "Subgroup" %in% colnames(Jdata) && grepl("Subgroup", mod_formula)) {
      plot_configs[["Poly/Subgroup"]] <- list(
        column2plot = "Subgroup",
        palette = pal_subgroup,
        mod_formula = mod_formula,
        check_col = "Subgroup",
        check_formula = "Subgroup"
      )
    }

    # Subgroup_Sex - Linear
    if (all(c("Subgroup", "Sex") %in% colnames(Jdata)) &&
        grepl("Subgroup", mod_linear) && grepl("Sex", mod_linear)) {
      plot_configs[["Linear/Subgroup_Sex"]] <- list(
        column2plot = "Subgroup_sex",
        palette = pal_subgroupsex,
        mod_formula = mod_linear,
        check_col = c("Subgroup", "Sex"),
        check_formula = c("Subgroup", "Sex")
      )
    }

    # Subgroup_Sex - Poly
    if (is_poly && all(c("Subgroup", "Sex") %in% colnames(Jdata)) &&
        grepl("Subgroup", mod_formula) && grepl("Sex", mod_formula)) {
      plot_configs[["Poly/Subgroup_Sex"]] <- list(
        column2plot = "Subgroup_sex",
        palette = pal_subgroupsex,
        mod_formula = mod_formula,
        check_col = c("Subgroup", "Sex"),
        check_formula = c("Subgroup", "Sex")
      )
    }

    # Loop over plot configurations
    for (config_name in names(plot_configs)) {
      cfg <- plot_configs[[config_name]]

      # Check required columns exist in data
      if (!is.null(cfg$check_col) && !all(cfg$check_col %in% colnames(Jdata))) {
        next
      }

      # Create output directory under contrast folder
      out_dir <- paste0(contrast_dir, "/", config_name)
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

      plots_list <- list()

      for (j in seq_len(nrow(contrast_rois))) {
        roi_label <- contrast_rois$label[j]
        # Extraer las coordenadas para este pico
        coord_x <- round(contrast_rois$x[j], 2)
        coord_y <- round(contrast_rois$y[j], 2)
        coord_z <- round(contrast_rois$z[j], 2)

        # Crear el sufijo de texto con las coordenadas
        coord_str <- paste0(coord_x, "_", coord_y, "_", coord_z)

        # Agregar el sufijo al nombre del archivo
        roi_label_clean <- paste0(make_clean_names(roi_label), "_", coord_str)

       # roi_label_clean <- roi_label %>% make_clean_names()

        # Match ROI column in Jdata by index position
        if (j <= length(roi_cols)) {
          ROI_col <- roi_cols[j]
        } else {
          warning(paste0("No column found for ROI index ", j, " in ", Mod, ". Skipping..."))
          next
        }

        if (!ROI_col %in% names(Jdata)) {
          warning(paste0("Column ", ROI_col, " not in Jdata. Skipping..."))
          next
        }

        #plot_title <- gsub('_left', '', roi_label)
        # 4. Modificamos también la variable plot_title para que incluya la coordenada en la gráfica
        plot_title <- paste0(gsub('_left', '', roi_label), " (", coord_x, ", ", coord_y, ", ", coord_z, ")")

        p <- create_trajectory_plot(
          Jdata = Jdata,
          ROI_col = ROI_col,
          mod_formula = cfg$mod_formula,
          roi_label = plot_title,
          column2plot = cfg$column2plot,
          palette_colors = cfg$palette
        )

        if (!is.null(p)) {
          plot_key <- roi_label_clean
          plots_list[[plot_key]] <- p
        }
      }

      # Save plots
      if (length(plots_list) > 0) {
        print(paste0("Saving ", length(plots_list), " plots to ", out_dir))
        walk2(names(plots_list), plots_list, ~ {
          ggsave(filename = paste0(out_dir, "/", .x, ".svg"),
                 plot = .y, dpi = 300, width = 5.5, height = 4.5)
        })
      }
    }
  }

  # Creating table of peaks for this Mod ----------------------------------

  tryCatch({
    ROI_table <- ROIs_mod %>%
      mutate(
        ROIs = gsub('_left', '', label %>%
                      str_split(pattern = " ", n = 2) %>%
                      reduce(rbind) %>% .[, 2]),
        Hemisphere = label %>%
          str_split(pattern = " ", n = 2) %>%
          reduce(rbind) %>% .[, 1],
        T_statistic = value,
        Coordinates = str_c(round(x, 2), ',', round(y, 2), ',', round(z, 2)),
        Effect = case_when(value > 0 ~ "Increase", TRUE ~ "Decrease"),
        Model = str_to_lower(contrast_file),
        Type = case_when(grepl("lmod", Model) ~ "Linear",
                         grepl("pmod", Model) ~ "Poly",
                         TRUE ~ "Linear")
      ) %>%
      select(Model, Type, ROIs, Hemisphere, Coordinates, Effect, T_statistic)

    write_csv(ROIs_mod, paste0(mod_tray_dir, "/ROIs.csv"))
    write_csv(ROI_table, paste0(mod_tray_dir, "/ROI_table.csv"))
    print(paste0("Saved ROI tables to ", mod_tray_dir))

  }, error = function(e) {
    warning(paste0("Error creating ROI table for ", Mod, ": ", e$message))
  })

  print(paste0("Finished ", Mod))
}

print("Trajectory plotting complete!")
print(paste0("Results saved in ~/Trayectories/ organized by model, contrast, and grouping type"))
