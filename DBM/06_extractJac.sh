#!/bin/bash
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=192
#SBATCH --account=rrg-mchakrav-ab

module load cobralab

### Usage example: sbatch neuropsytox_utils/code/smri/06_extractJac.sh <<project folder>> <<alpha>> <<sigma, dsur or custom>> [smooth value, default: 4vox]
### This script extracts the Jacobian images for the specified project and smoothness level.

if [ -z "$1" ] || [ -z "$2" ] || [ -z "$3" ]; then
    echo "Usage: $0 <project folder> <template> <alpha> [smooth value, default: 4vox]"
    exit 1
fi

project=$1
template=$2
alpha=${3:-"0.05"}  # Default alpha value is 0.05 if not provided
smooth=${4:-"4vox"}  # Default smooth value is 4vox if not provided
neuropsytox_utils=/scratch/${USER}/neuropsytox_utils
bids=/scratch/${USER}/${project}/Bids
path=/scratch/${USER}/${project}/analysis/smri/DBM
jacobians=${path}/jacobians
path_dbm=${jacobians}/dbm
input=${path_dbm}/data

if [ "$template" == "sigma" ]; then
    atlas_model="${neuropsytox_utils}/Atlas/SIGMA/SIGMA_Wistar_Rat_Brain_TemplatesAndAtlases_Version1.2.1/SIGMA_Rat_Brain_Templates/SIGMA_InVivo_Template_Sharpened.nii.gz"
    atlas_mask="${neuropsytox_utils}/Atlas/SIGMA/SIGMA_Wistar_Rat_Brain_TemplatesAndAtlases_Version1.2.1/SIGMA_Rat_Brain_Templates/SIGMA_InVivo_Template_Sharpened_mask.nii.gz"
    structures_names="${neuropsytox_utils}/Atlas/SIGMA/SIGMA_Wistar_Rat_Brain_TemplatesAndAtlases_Version1.2.1/SIGMA_Rat_Brain_Atlases/SIGMA_Anatomical_Atlas/InVivo_Atlas/SIGMA_InVivo_Anatomical_Brain_Atlas_ListOfStructures2.csv"
elif [ "$template" == "dsur" ]; then
    atlas_model="${neuropsytox_utils}/Atlas/DSUR_2016/DSURQE_Rat_Brain_Template/DSURQE_Rat_Brain_Template.nii.gz"
    atlas_mask="${neuropsytox_utils}/Atlas/DSUR_2016/DSURQE_Rat_Brain_Template/DSURQE_Rat_Brain_Template_mask.nii.gz"
    structures_names="${neuropsytox_utils}/Atlas/DSUR_2016/DSUR_40micron_R_mapping_version2.csv"
elif [ "$template" == "custom" ]; then
    atlas_model=${neuropsytox_utils}/Atlas/Custom/custom_template.mnc
    atlas_mask=${neuropsytox_utils}/Atlas/Custom/custom_mask.mnc
    structures_names=${neuropsytox_utils}/Atlas/Custom/custom_structures.csv
else
    echo "Invalid template option. Use 'sigma', 'dsur', or 'custom'."
    exit 1
fi

cd ${path}

Rscript /scratch/aguilars/neuropsytox_utils_edit/code/smri/06_extractJac.R ${jacobians} ${smooth} ${alpha} ${structures_names} --save
