#  DBM - invivo

#rm(list=ls())
# packages´ ---------------------------------------------------------------

library(tidyverse)
library(RMINC)
library(dplyr)
library(parallel)
library(lmerTest)
library(lme4)

# directories -------------------------------------------------------------
args <- commandArgs()
path <- args[6]
smooth <- args[7]
mask <- args[8]

# Anatomical mask
#mask=paste0(path,"/output/secondlevel/final-target/final_target_mask.mnc") # modify in case you want to use a different mask
setwd(paste0(path,"/dbm"))
dir.create("data", recursive = T)
dir.create(paste0(path,"/dbm/smooth_",smooth,"/tmaps/"), recursive = T)
file.copy(from=paste0(path,"/dbm/data/DBM_dataset.csv"),to=paste0(path,"/dbm/data/DBM_dataset_",smooth,".csv"),overwrite=T)
Models_file <- paste0(path,"/../data/Models.txt") %>% read.table(header = TRUE, sep = " ", quote = "\"") %>% as_tibble()

# Modelling ------------------------------------------------

print(Models_file)

for (i in 1:nrow(Models_file)) {

    if (file.exists(paste0(path,"/dbm/smooth_",smooth,"/","DBM_Mod", i, ".RData"))) {
        next
    }

    # Build filtering conditions
    filter_group    <- if ("Group"    %in% names(Models_file) && Models_file$Group[i]    != "none") str_split(Models_file$Group[i],    ",")[[1]] else NULL
    filter_subgroup <- if ("Subgroup" %in% names(Models_file) && Models_file$Subgroup[i] != "none") str_split(Models_file$Subgroup[i], ",")[[1]] else NULL
    filter_sex      <- if ("Sex"      %in% names(Models_file) && Models_file$Sex[i]      != "none") str_split(Models_file$Sex[i],      ",")[[1]] else NULL
    filter_session  <- if ("Session"  %in% names(Models_file) && Models_file$Session[i]  != "none") str_split(Models_file$Session[i],  ",")[[1]] else NULL

    Jdata <- read_csv(paste0(path,"/dbm/data/DBM_dataset_",smooth,".csv")) %>%
        mutate(across(where(is.character) & !all_of("Subject"), ~ as.character(.)))

    if (!is.null(filter_group))    Jdata <- Jdata %>% filter(Group   %in% filter_group)
    if (!is.null(filter_subgroup)) Jdata <- Jdata %>% filter(Subgroup %in% filter_subgroup)
    if (!is.null(filter_sex))      Jdata <- Jdata %>% filter(tolower(Sex) %in% tolower(filter_sex))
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

    assign(paste0("Jdata", i), Jdata)

    print(paste0("Running model ", i, " of ", nrow(Models_file), " with formula: ", Models_file$Model[i]))
    print(Jdata)

    # Define the model formula
    model_formula <- as.formula(paste0("Subject ~ ",Models_file$Model[i]))

    if (grepl("\\(1\\|", Models_file$Model[i])) {
        model <- mincLmer(eval(model_formula),
                          data = Jdata,
                          mask = mask,
                          parallel = c("local", 50),
                          REML = TRUE)
        assign(paste0("Mod", i), model)
        fdr <- mincFDR(mincLmerEstimateDF(model = model), mask = mask)
        assign(paste0("fdrMod", i), fdr)
    } else {
        model <- mincLm(eval(model_formula),
                        data = Jdata,
                        mask = mask,
                        parallel = c("local", 50))
        assign(paste0("Mod", i), model)
        fdr <- mincFDR(model, mask = mask)
        assign(paste0("fdrMod", i), fdr)
    }

    # Save the model and fdr
    save(list = c(paste0("Jdata", i), paste0("Mod", i), paste0("fdrMod", i)), file = paste0(path,"/dbm/smooth_",smooth,"/","DBM_Mod", i, ".RData"))

    All_columns <- dimnames(attr(get(paste0("fdrMod", i)), "thresholds"))[[2]][]

    # Save the t-value maps
    for (j in 1:length(All_columns)) {
        mincWriteVolume(model,
                        paste0(path,"/dbm/smooth_",smooth,"/tmaps/","M", i,"_", gsub(" ","",gsub(":", "_", All_columns[j])), ".mnc"),
                        column = All_columns[j], clobber = TRUE)
    }

}
