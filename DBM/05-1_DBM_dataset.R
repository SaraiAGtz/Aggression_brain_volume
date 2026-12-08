# Load libraries
library(tidyverse)

# Settings
smooth <- "4vox" # smoothing parameter by default
args <- commandArgs()
path <- args[6]
setwd(path)

# Joining the jacobian files with the RID dataset
full_path <- list.files(path = paste0(path,"/jacobians/output/secondlevel/resampled-dbm/jacobian/relative/final-target/smooth/"),
    pattern=paste0("_",smooth,".nii.gz"), recursive=T, full.names=T) %>% as_tibble() %>%
    mutate(value = str_replace(value, ".nii.gz", ".mnc"))

detect_files <- full_path %>% mutate(file = value %>% basename(),
  RID = file %>% str_split(pattern="_") %>% map(~ .x %>% .[1]) %>% reduce(rbind),
  Session = file %>% str_split(pattern="_") %>% map(~ .x %>% .[2]) %>% reduce(rbind), .before=1 ) %>%
  rename("Subject" = "value") %>% select(-(file))

RID <- read_csv(paste0(path, "/data/RID.csv"))

DBM_dataset <- left_join(detect_files,RID,by=c("RID","Session")) %>%
    mutate_all(as.character) %>%
    mutate_all(~ ifelse(is.na(.), "", .)) %>%
    mutate_all(~ gsub(",", "", .))

write_csv(DBM_dataset, paste0(path, "/jacobians/dbm/data/DBM_dataset.csv"), col_names = TRUE)
