#!/bin/bash
#SBATCH --time=15:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=192
#SBATCH --account=rrg-mchakrav-ab

module load cobralab

## Usage example: sbatch neuropsytox_utils/code/smri/05_RMINC.sh <<project folder>> <<sigma, dsur or custom>> [smooth value, default: 4vox] [optional mask path, default: final_target_mask.mnc]
## Usage example for rats: sbatch neuropsytox_utils/code/smri/05_RMINC.sh sudmexmor sigma [smooth value] [optional mask path]
## Usage example for mice: sbatch neuropsytox_utils/code/smri/05_RMINC.sh sudmexmor dsur [smooth value] [optional mask path]
## This script runs the DBM analysis for the specified project and template.

RED='\e[31m'
GREEN='\e[32m'
CYAN='\e[36m'
BOLD='\e[1m'
RESET='\e[0m'

if [ -z "$1" ] || [ -z "$2" ]; then
    echo -e "${GREEN}${BOLD}Usage:${RESET} ${CYAN} $0 <project folder> <template (sigma, dsur, custom)> ${RESET} [smooth value, default: 4vox] [optional mask path, default: final_target_mask.mnc]"
    echo -e "${GREEN}${BOLD}Description:${RESET} This script runs the DBM analysis for the specified project and template. It checks for the existence of necessary files, converts formats if needed, and executes the R script to perform the analysis."
    echo -e "Usage example for rats: ${CYAN} sbatch $0 sudmexmor sigma [smooth value] [optional mask path] ${RESET}"
    echo -e "Usage example for mice: ${CYAN} sbatch $0 sudmexmor dsur [smooth value] [optional mask path] ${RESET}"
    echo -e "${GREEN}${BOLD}Note:${RESET} The smooth value can be specified as 'none' for no smoothing or as a string like '4vox' for 4 voxels of smoothing. If no smooth value is provided, it defaults to '4vox'. The optional mask path allows you to specify a different mask than the default one used in the R script (the mask must be in the same space as the template)."
    echo -e "${GREEN}${BOLD}Example command:${RESET} ${CYAN} sbatch $0 sudmexmor sigma 4vox /path/to/custom_mask.mnc ${RESET}"
    exit 1
fi

project=${1%/}
template=$2
smooth=${3:-"4vox"}  # Default smooth value is 4vox if not provided
neuropsytox_utils=/scratch/${USER}/neuropsytox_utils
bids=/scratch/${USER}/${project}/Bids
path=/scratch/${USER}/${project}/analysis/smri/DBM
jacobians=${path}/jacobians
path_dbm=${jacobians}/dbm
input=${path_dbm}/data
preproc=${path_dbm}/preproc
template_model=${jacobians}/output/secondlevel/final/average/template_sharpen_shapeupdate.nii.gz
template_mask=${jacobians}/output/secondlevel/final/average/mask_shapeupdate.nii.gz

mkdir -p ${path_dbm}
mkdir -p ${input}

if [ "$template" == "sigma" ]; then
  code_preprocess=${neuropsytox_utils}/code/smri/resources/rat-preprocessing-${version}.sh
  atlas_model=${neuropsytox_utils}/Atlas/SIGMA/SIGMA_Wistar_Rat_Brain_TemplatesAndAtlases_Version1.2.1/SIGMA_Rat_Anatomical_Imaging/SIGMA_Rat_Anatomical_InVivo_Template/SIGMA_InVivo_Brain_Template.nii
  atlas_masked=${neuropsytox_utils}/Atlas/SIGMA/SIGMA_Wistar_Rat_Brain_TemplatesAndAtlases_Version1.2.1/SIGMA_Rat_Anatomical_Imaging/SIGMA_Rat_Anatomical_InVivo_Template/SIGMA_InVivo_Brain_Template_Masked.nii
  atlas_mask=${neuropsytox_utils}/Atlas/SIGMA/SIGMA_Wistar_Rat_Brain_TemplatesAndAtlases_Version1.2.1/SIGMA_Rat_Anatomical_Imaging/SIGMA_Rat_Anatomical_InVivo_Template/SIGMA_InVivo_Brain_Mask.nii
  atlas_label=${neuropsytox_utils}/Atlas/SIGMA/SIGMA_Wistar_Rat_Brain_TemplatesAndAtlases_Version1.2.1/SIGMA_Rat_Brain_Atlases/SIGMA_Anatomical_Atlas/InVivo_Atlas/SIGMA_InVivo_Anatomical_Brain_Atlas.nii
elif [ "$template" == "dsur" ]; then
  code_preprocess=${neuropsytox_utils}/code/smri/resources/mouse-preprocessing-${version}.sh
  atlas_model=${neuropsytox_utils}/Atlas/DSUR_2016/DSUR_40micron_average.mnc
  atlas_masked=${neuropsytox_utils}/Atlas/DSUR_2016/DSUR_40micron_average_masked.mnc
  atlas_mask=${neuropsytox_utils}/Atlas/DSUR_2016/DSUR_40micron_mask_version2.mnc
  atlas_label=${neuropsytox_utils}/Atlas/DSUR_2016/DSUR_40micron_labels_version2.mnc
elif [ "$template" == "custom" ]; then
  code_preprocess=${neuropsytox_utils}/code/smri/resources/mouse-preprocessing-${version}.sh
  atlas_model=${neuropsytox_utils}/Atlas/Custom/custom_template.mnc
  atlas_masked=${neuropsytox_utils}/Atlas/Custom/custom_template_masked.mnc
  atlas_mask=${neuropsytox_utils}/Atlas/Custom/custom_mask.mnc
  atlas_label=${neuropsytox_utils}/Atlas/Custom/custom_labels.mnc
  if [ ! -f ${modelfile} ] || [ ! -f ${modelmask} ]; then
    echo "Custom template files not found. Please ensure they exist at the specified paths."
    exit 1
  fi
else
  echo "Invalid template specified. Use 'sigma', 'dsur', or 'custom'."
  exit 1
fi

cd ${path_dbm}

# Check if the template and mask files exist and convert them to MINC format
if [ ! -f ${template_model%.nii.gz}.mnc ]; then
  nii2mnc ${template_model} ${template_model%.nii.gz}.mnc
else
  echo "template already in minc"
fi

if [ ! -f ${template_mask%.nii.gz}.mnc ]; then
  nii2mnc ${template_mask} ${template_mask%.nii.gz}.mnc
else
  echo "template mask already in minc"
fi

for atlas_file in atlas_model atlas_masked atlas_mask atlas_label; do
  file_path=${!atlas_file}
  mkdir -p ${jacobians}/atlas
  target_file=${jacobians}/atlas/$(basename ${file_path})

  if [ -f "$target_file" ]; then
    echo "File $target_file already exists, skipping processing."
    eval $atlas_file=$target_file
    continue
  fi

  oblique_status=$(3dinfo -is_oblique "$file_path")
  if [ "$oblique_status" -eq 1 ]; then
    echo "Deobliquing file: $file_path"
    temp_file="${file_path%.nii.gz}_deoblique.nii.gz"
    3dWarp -deoblique -prefix ${temp_file} ${file_path}
    # Check if the file is in RAS orientation
    orientation=$(3dinfo -orient ${temp_file})
    if [ "$orientation" != "RAS" ]; then
      echo "Reorienting to RAS"
      reoriented_file="${file_path%.nii}_RAS.nii"
      3dresample -orient RAS -prefix ${reoriented_file} -inset ${temp_file}
      eval $atlas_file=$target_file
      mv ${reoriented_file} ${target_file}
    else
      echo "File is already in RAS orientation, copying to $jacobians folder"
      eval $atlas_file=$target_file
      mv ${temp_file} ${target_file}
    fi
    rm -f ${temp_file}
  else
    echo "File is not oblique, copying to $jacobians folder"
    eval $atlas_file=$target_file
    cp ${file_path} ${target_file}
  fi
done

# Check if the atlas files exist and convert them to the appropriate format
if [[ ${atlas_model} == *.nii.gz || ${atlas_model} == *.nii ]]; then
  if [ ! -f ${atlas_model%.*}.mnc ]; then
    echo "Converting atlas_model from NIfTI to MINC format"
    nii2mnc ${atlas_model} ${atlas_model%.*}.mnc
  else
    echo "atlas_model already in MINC format"
  fi
elif [[ ${atlas_model} == *.mnc ]]; then
  if [ ! -f ${atlas_model%.mnc}.nii.gz ]; then
    echo "Converting atlas_model from MINC to NIfTI format"
    mnc2nii -nii ${atlas_model} ${atlas_model%.mnc}.nii.gz
  else
    echo "atlas_model already in NIfTI format"
  fi
else
  echo "Unsupported atlas_model format. Please use .nii.gz or .mnc files."
  exit 1
fi

if [[ ${atlas_mask} == *.nii.gz  || ${atlas_mask} == *.nii ]]; then
  if [ ! -f ${atlas_mask%.*}.mnc ]; then
    echo "Converting atlas_mask from NIfTI to MINC format"
    nii2mnc ${atlas_mask} ${atlas_mask%.*}.mnc
  else
    echo "atlas_mask already in MINC format"
  fi
elif [[ ${atlas_mask} == *.mnc ]]; then
  if [ ! -f ${atlas_mask%.mnc}.nii.gz ]; then
    echo "Converting atlas_mask from MINC to NIfTI format"
    mnc2nii -nii ${atlas_mask} ${atlas_mask%.mnc}.nii.gz
  else
    echo "atlas_mask already in NIfTI format"
  fi
else
  echo "Unsupported atlas_mask format. Please use .nii.gz or .mnc files."
  exit 1
fi

if [[ ${atlas_label} == *.nii.gz  || ${atlas_label} == *.nii ]]; then
  if [ ! -f ${atlas_label%.*}.mnc ]; then
    echo "Converting atlas_label from NIfTI to MINC format"
    nii2mnc ${atlas_label} ${atlas_label%.*}.mnc
  else
    echo "atlas_label already in MINC format"
  fi
elif [[ ${atlas_label} == *.mnc ]]; then
  if [ ! -f ${atlas_label%.mnc}.nii.gz ]; then
    echo "Converting atlas_label from MINC to NIfTI format"
    mnc2nii -nii ${atlas_label} ${atlas_label%.mnc}.nii.gz
  else
    echo "atlas_label already in NIfTI format"
  fi
else
  echo "Unsupported atlas_label format. Please use .nii.gz or .mnc files."
  exit 1
fi

if [ ! -f ${atlas_masked} ]; then
  echo "atlas_masked does not exist, creating it using fslmaths"
  output=${atlas_masked%.*}.nii.gz
  fslmaths ${atlas_model%.*}.nii.gz -mul ${atlas_mask%.*}.nii.gz ${output}
  nii2mnc ${output} ${output%.nii.gz}.mnc
else
  echo "atlas_masked already exists"
fi

if [[ ${atlas_model} == *.nii.gz ]]; then
  atlas_model_ext="nii.gz"
elif [[ ${atlas_model} == *.nii ]]; then
  atlas_model_ext="nii"
elif [[ ${atlas_model} == *.mnc ]]; then
  atlas_model_ext="mnc"
else
  echo "Unsupported atlas_model format. Please use .nii.gz, .nii, or .mnc files."
  exit 1
fi

if [[ ${atlas_model} == *.mnc ]]; then
  atlas_model=${atlas_model%.*}.nii.gz
fi

echo $"atlas_model: ${atlas_model}"
echo $"atlas_mask: ${atlas_mask}"
echo $"atlas_label: ${atlas_label}"

# Convert the final-target and mask to mnc
final_target_mnc=${jacobians}/output/secondlevel/final-target/final_target.mnc
final_target_mask_mnc=${jacobians}/output/secondlevel/final-target/final_target_mask.mnc
if [ ! -f ${final_target_mnc} ]; then
  echo "Converting final-target to MINC format"
  nii2mnc ${jacobians}/output/secondlevel/final-target/final_target.nii.gz ${final_target_mnc}
else
  echo "final-target already in MINC format"
fi

if [ ! -f ${final_target_mask_mnc} ]; then
  echo "Converting final-target mask to MINC format"
  nii2mnc ${jacobians}/output/secondlevel/final-target/final_target_mask.nii.gz ${final_target_mask_mnc}
else
  echo "final-target mask already in MINC format"
fi

if [[ ${template_model} == *.nii.gz ]]; then
  template_model_ext="nii.gz"
elif [[ ${template_model} == *.nii ]]; then
  template_model_ext="nii"
else
  echo "Unsupported template_model format. Please use .nii.gz or .nii files."
  exit 1
fi

# Create the DBM_dataset.csv file
if [ ! -f ${input}/DBM_dataset.csv ]; then
  echo "DBM_dataset.csv does not exist, running the script to generate it"
  Rscript ${neuropsytox_utils}/code/smri/05-1_DBM_dataset.R ${path} --save
else
  echo "DBM_dataset.csv already exists"
fi

# Convert to minc
if [ ${smooth} == "none" ]; then
  echo "running conversion without smoothing"
  mkdir -p ${path_dbm}/smooth_${smooth}

  sed 's/\/smooth//g; s/_fwhm_4vox//g' ${input}/DBM_dataset.csv >> ${input}/DBM_dataset_${smooth}.csv
  for i in ${jacobians}/output/secondlevel/resampled-dbm/jacobian/relative/final-target/sub*.nii.gz ; do
    id=$(basename ${i} .nii.gz)
    dir_path=$(dirname ${i})

    if [ ! -f ${dir_path}/${id}.mnc ]; then
    echo "converting nifti files to minc"
    nii2mnc ${i} ${dir_path}/${id}.mnc
    else
    echo " ${id} already in minc"
    fi

  done

else if [ ${smooth} == "4vox" ]; then

  echo "running conversion with ${smooth} of smoothing"
  mkdir -p ${path_dbm}/smooth_${smooth}
  sed "s/4vox/$smooth/g" ${input}/DBM_dataset.csv >> ${path_dbm}/data/DBM_dataset_${smooth}.csv
  for i in ${jacobians}/output/secondlevel/resampled-dbm/jacobian/relative/final-target/smooth/sub*${smooth}.nii.gz ; do

    id=$(basename ${i} .nii.gz)
    dir_path=$(dirname ${i})

    if [ ! -f ${dir_path}/${id}.mnc ]; then
      echo "converting nifti files to minc"
      nii2mnc ${i} ${dir_path}/${id}.mnc
    else
      echo " ${id} already in minc"
    fi

  done

else

  echo "running conversion with ${smooth} of smoothing"
  mkdir -p ${path_dbm}/smooth_${smooth}
  sed "s/4vox/$smooth/g" ${input}/DBM_dataset.csv >> ${path_dbm}/data/DBM_dataset_${smooth}.csv
  for i in ${jacobians}/output/secondlevel/resampled-dbm/jacobian/relative/final-target/smooth/sub*${smooth}.nii.gz ; do

    id=$(basename ${i} .nii.gz)
    dir_path=$(dirname ${i})

    if [ ! -f ${dir_path}/${id}.mnc ]; then
      echo "converting nifti files to minc"
      nii2mnc ${i} ${dir_path}/${id}.mnc
    else
      echo " ${id} already in minc"
    fi

  done

  fi
fi

# Run the DBM analysis
echo "----------Running the R script to perform the DBM analysis----------"
echo "Remember to set the mask path in the R script if you want to use a different mask than the default one (final_target_mask.mnc)"
mask_path_default=${jacobians}/output/secondlevel/final-target/final_target_mask.mnc
mask_path=${4:-$mask_path_default}

echo "Using mask path: ${mask_path}"
# Check if the input mask file exists
if [ ! -f ${mask_path} ]; then
  echo -e "${RED}Error: The specified mask file ${mask_path} does not exist. Please provide a valid mask file.${RESET}"
  exit 1
fi

mask_path_default_niigz=${mask_path_default_nii%.mnc}.nii.gz
final_target_mask=${jacobians}/output/secondlevel/final-target/final_target_mask.nii.gz
final_target_model=${jacobians}/output/secondlevel/final-target/final_target.nii.gz
mkdir -p ${jacobians}/atlas
registered_template_mask=${jacobians}/atlas/input_mask_to_final_target.nii.gz
tx_prefix=${jacobians}/atlas/input_mask_to_final_target_

# if $mask_path is different than $mask_path_default, run this block to check if the specified mask is in the same space as the template, if not apply transformations to bring it to the same space. The transformed mask will be saved as ${registered_template_mask} and used for the R script. If the specified mask is already in the same space as the template, it will be used directly for the R script.
if [ "$mask_path" != "$mask_path_default" ]; then
  echo "A different mask file has been specified. Checking if it is in the same space as the template."

  if [ -f ${registered_template_mask} ]; then
    echo "The registered template mask already exists. Skipping registration."
  else
    echo "The registered template mask does not exist. Checking if the specified mask is in the same space as the template."
    antsRegistration \
      --dimensionality 3 \
      --float 0 \
      --output ["${tx_prefix}","${tx_prefix}Warped.nii.gz"] \
      --interpolation Linear \
      --winsorize-image-intensities [0.005,0.995] \
      --use-histogram-matching 1 \
      --initial-moving-transform ["${final_target_model}","${mask_path}",1] \
      --transform Rigid[0.1] \
      --metric MI["${final_target_model}","${mask_path}",1,32,Regular,0.25] \
      --convergence [1000x500x250x0,1e-6,10] \
      --shrink-factors 8x4x2x1 \
      --smoothing-sigmas 3x2x1x0vox \
      --transform Affine[0.1] \
      --metric MI["${final_target_model}","${mask_path}",1,32,Regular,0.25] \
      --convergence [1000x500x250x0,1e-6,10] \
      --shrink-factors 8x4x2x1 \
      --smoothing-sigmas 3x2x1x0vox \
      --transform SyN[0.1,3,0] \
      --metric CC["${final_target_model}","${mask_path}",1,4] \
      --convergence [100x70x50x20,1e-6,10] \
      --shrink-factors 8x4x2x1 \
      --smoothing-sigmas 3x2x1x0vox

    antsApplyTransforms -d 3 \
      -i "${mask_path}" \
      -r "${final_target_model}" \
      -t "${tx_prefix}1Warp.nii.gz" \
      -t "${tx_prefix}0GenericAffine.mat" \
      -o "${registered_template_mask}" \
      -n NearestNeighbor
  fi

else
  echo "Using the default mask file: ${mask_path_default}"
  mask_path=${mask_path_default}
fi


# Check if the model t-maps already exist, if not run the R script to generate them and convert to nii.gz format
# if [ -z "$(ls -A ${path_dbm}/smooth_${smooth}/tmaps/*.nii.gz 2>/dev/null)" ]; then
  echo "Running the R script as mnc files do not exist"
  Rscript ${neuropsytox_utils}/code/smri/05_RMINC.R ${jacobians} ${smooth} ${mask_path} --save
  for i in $(ls -d ${path_dbm}/smooth_${smooth}/tmaps/*mnc); do
    models=$(basename $i .mnc)
    if [ ! -f ${path_dbm}/smooth_${smooth}/tmaps/${models}.nii.gz ]; then
      mnc2nii -nii ${path_dbm}/smooth_${smooth}/tmaps/${models}.mnc ${path_dbm}/smooth_${smooth}/tmaps/${models}.nii.gz
    else
      echo "${path_dbm}/smooth_${smooth}/tmaps/${models}.nii.gz already exists, skipping conversion."
    fi
  done
# else
#   echo "Model t-maps files already exist, skipping script"
# fi

# chmod 777 -R ${path_dbm}
