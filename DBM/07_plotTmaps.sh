#!/bin/bash
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=30
#SBATCH --account=rrg-mchakrav-ab

module load cobralab
### Usage example: sbatch neuropsytox_utils/code/smri/07_plotTmaps.sh <<project folder>> <<sigma, dsur or custom>> <<alpha>> [smooth value, default: 4vox]
### This script plots T-maps for the specified project and smoothness level.

if [ -z "$1" ] || [ -z "$2" ]; then
    echo "Usage: $0 <project folder> <template> <<alpha>> [smooth value, default: 4vox]"
    exit 1
fi

project=${1%/}
template=$2
alpha=${3}
smooth=${4:-"4vox"}  # Default smooth value is 4vox if not provided
neuropsytox_utils=/scratch/${USER}/neuropsytox_utils
bids=/scratch/${USER}/${project}/Bids
path=/scratch/${USER}/${project}/analysis/smri/DBM
jacobians=${path}/jacobians
path_dbm=${jacobians}/dbm
input=${path_dbm}/data
template_model=${jacobians}/output/secondlevel/final/average/template_sharpen_shapeupdate.nii.gz
template_mask=${jacobians}/output/secondlevel/final/average/mask_shapeupdate.nii.gz

if [ "$template" == "sigma" ]; then
    structures_names="${neuropsytox_utils}/Atlas/SIGMA/SIGMA_Wistar_Rat_Brain_TemplatesAndAtlases_Version1.2.1/SIGMA_Rat_Brain_Atlases/SIGMA_Anatomical_Atlas/InVivo_Atlas/SIGMA_InVivo_Anatomical_Brain_Atlas_ListOfStructures2.csv"
elif [ "$template" == "dsur" ]; then
    structures_names="${neuropsytox_utils}/Atlas/DSUR_2016/DSUR_40micron_R_mapping_version2.csv"
elif [ "$template" == "custom" ]; then
    structures_names=${neuropsytox_utils}/Atlas/Custom/custom_structures.csv
else
    echo "Invalid template option. Use 'sigma', 'dsur', or 'custom'."
    exit 1
fi

cd $path

if [ ! -f ${jacobians}/atlas/SIGMA_InVivo_Brain_Template_Masked.mnc ]; then
    nii2mnc ${jacobians}/atlas/SIGMA_InVivo_Brain_Template_Masked.nii ${jacobians}/atlas/SIGMA_InVivo_Brain_Template_Masked.mnc
else
    echo "SIGMA_InVivo_Brain_Template_Masked already in mnc"
fi

if [ ! -f ${jacobians}/output/secondlevel/final/average/template_sharpen_shapeupdate_brain.mnc ]; then
    fslmaths ${jacobians}/output/secondlevel/final/average/template_sharpen_shapeupdate.nii.gz \
        -mul ${jacobians}/output/secondlevel/final/average/mask_shapeupdate.nii.gz  ${jacobians}/output/secondlevel/final/average/template_sharpen_shapeupdate_brain.nii.gz
    nii2mnc ${jacobians}/output/secondlevel/final/average/template_sharpen_shapeupdate_brain.nii.gz ${jacobians}/output/secondlevel/final/average/template_sharpen_shapeupdate_brain.mnc
else
    echo "SIGMA_InVivo_Brain_Template_Masked already in mnc"
fi

if [[ ${template_model} == *.nii.gz ]]; then
  template_model_ext="nii.gz"
elif [[ ${template_model} == *.nii ]]; then
  template_model_ext="nii"
else
  echo "Unsupported template_model format. Please use .nii.gz or .nii files."
  exit 1
fi

# Register template_sharpen_shapeupdate (moving) to final_target (fixed) with LINEAR ONLY
final_target_mask=${jacobians}/output/secondlevel/final-target/final_target_mask.nii.gz
final_target_model=${jacobians}/output/secondlevel/final-target/final_target.nii.gz

registered_template_model=${jacobians}/atlas/template_model_to_final_target.${template_model_ext}
registered_template_mask=${jacobians}/atlas/template_mask_to_final_target.${template_model_ext}
registered_template_model_brain=${jacobians}/atlas/template_model_to_final_target_brain.${template_model_ext}
tx_prefix=${jacobians}/atlas/template_to_final_target_

if [ ! -f "${registered_template_model}" ]; then
  echo "Registering template model to final-target space (Rigid+Affine+SyN)"

  antsRegistration \
    --dimensionality 3 \
    --float 0 \
    --output ["${tx_prefix}","${tx_prefix}Warped.nii.gz"] \
    --interpolation Linear \
    --winsorize-image-intensities [0.005,0.995] \
    --use-histogram-matching 1 \
    --initial-moving-transform ["${final_target_model}","${template_model}",1] \
    --transform Rigid[0.1] \
    --metric MI["${final_target_model}","${template_model}",1,32,Regular,0.25] \
    --convergence [1000x500x250x0,1e-6,10] \
    --shrink-factors 8x4x2x1 \
    --smoothing-sigmas 3x2x1x0vox \
    --transform Affine[0.1] \
    --metric MI["${final_target_model}","${template_model}",1,32,Regular,0.25] \
    --convergence [1000x500x250x0,1e-6,10] \
    --shrink-factors 8x4x2x1 \
    --smoothing-sigmas 3x2x1x0vox \
    --transform SyN[0.1,3,0] \
    --metric CC["${final_target_model}","${template_model}",1,4] \
    --convergence [100x70x50x20,1e-6,10] \
    --shrink-factors 8x4x2x1 \
    --smoothing-sigmas 3x2x1x0vox

  antsApplyTransforms -d 3 \
    -i "${template_model}" \
    -r "${final_target_model}" \
    -t "${tx_prefix}1Warp.nii.gz" \
    -t "${tx_prefix}0GenericAffine.mat" \
    -o "${registered_template_model}" \
    -n Linear

  antsApplyTransforms -d 3 \
    -i "${template_mask}" \
    -r "${final_target_model}" \
    -t "${tx_prefix}1Warp.nii.gz" \
    -t "${tx_prefix}0GenericAffine.mat" \
    -o "${registered_template_mask}" \
    -n NearestNeighbor

  nii2mnc "${registered_template_model}" "${registered_template_model%.${template_model_ext}}.mnc"
else
  echo "Registered template model already exists"
fi

if [ ! -f "${registered_template_model_brain}" ]; then
  fslmaths "${registered_template_model}" -mul "${registered_template_mask}" "${registered_template_model_brain}"
  nii2mnc "${registered_template_model_brain}" "${registered_template_model_brain%.${template_model_ext}}.mnc"
else
  echo "Registered template model brain already exists"
fi

#Rscript ${neuropsytox_utils}/code/smri/07_plotTmaps.R ${jacobians} ${alpha} ${smooth} ${structures_names} --save # ses-t3 is the session name for the third timepoint compared to the first timepoint
Rscript /scratch/aguilars/neuropsytox_utils_edit/code/smri/07_plotTmaps.R ${jacobians} ${alpha} ${smooth} ${structures_names} --save #cambié el path path
