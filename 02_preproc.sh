#!/bin/bash
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=40
#SBATCH --account=rrg-mchakrav-ab

module load cobralab
module load itk
module load mrtrix

## Usage example: sbatch neuropsytox_utils/code/smri/02_preproc.sh <<project folder>> <<sigma, dsur or custom>> sub-<<ID>> [version (optional, default: v7 for sigma, v8 for dsur/custom)]
# Usage example for rats: sbatch neuropsytox_utils/code/smri/02_preproc.sh sudmexmor sigma sub-42 v6 # To run N4
# Usage example for all rats: sbatch neuropsytox_utils/code/smri/02_preproc.sh sudmexmor sigma sub-* #
# v7 is the default version, if want to run another preprocessing version, specify it as the third argument #
# You can run this script in a for loop for specific subjects:
# for i in 001 002 003 004; do sbatch neuropsytox_utils/code/smri/02_preproc.sh <<project folder>> sigma sub-${i}; done
# for i in $(ls -d sudmexmor/Bids/sub-*); do sbatch neuropsytox_utils/code/smri/02_preproc.sh sudmexmor sigma $(basename ${i}); done

# Usage example for mice: sbatch neuropsytox_utils/code/smri/02_preproc.sh sudmexmor dsur sub-42 # To run v8
# Usage example for all mice: sbatch neuropsytox_utils/code/smri/02_preproc.sh sudmexmor dsur sub-* #
# Usage example for custom template: sbatch neuropsytox_utils/code/smri/02_preproc.sh sudmexmor custom sub-42 v? #
# v8 is the default version, if want to run another preprocessing version, specify it as the third argument #
# You can run this script in a for loop for specific subjects:
# for i in 001 002 003 004; do sbatch neuropsytox_utils/code/smri/02_preproc.sh <<project folder>> dsur sub-${i}; done
# for i in $(ls -d sudmexmor/Bids/sub-*); do sbatch neuropsytox_utils/code/smri/02_preproc.sh sudmexmor dsur $(basename ${i}); done

RED='\e[31m'
GREEN='\e[32m'
CYAN='\e[36m'
BOLD='\e[1m'
RESET='\e[0m'

if [ -z "$1" ] || [ -z "$2" ]; then
  echo -e "${RED}${BOLD}Usage:${RESET} ${CYAN} sbatch $0 <project_name> <sigma, dsur or custom> <subject_id>${RESET} [version (optional, default: v7 for sigma, v8 for dsur/custom)]\n"
  echo -e "Usage example for rats: ${CYAN} sbatch $0 sudmexmor sigma sub-42 v6${RESET} # To run N4"
  echo -e "Usage example for all rats: ${CYAN} sbatch $0 sudmexmor sigma sub-*${RESET} #"
  echo -e "v7 is the default version, if want to run another preprocessing version, specify it as the third argument"
  echo -e "You can run this script in a for loop for specific subjects: ${CYAN} \nfor i in 001 002 003 004; do sbatch $0 <<project folder>> sigma sub-\${i}; done${RESET}"
  echo -e "for i in \$(ls -d sudmexmor/Bids/sub-*); do sbatch $0 sudmexmor sigma \$(basename \${i}); done"
  echo -e ""
  echo -e "Usage example for mice: ${CYAN} sbatch $0 sudmexmor dsur sub-42${RESET} # To run v8"
  echo -e "Usage example for all mice: ${CYAN} sbatch $0 sudmexmor dsur sub-*${RESET} #"
  echo -e "Usage example for custom template: ${CYAN} sbatch $0 sudmexmor custom sub-42 v?${RESET} #"
  echo -e "v8 is the default version, if want to run another preprocessing version, specify it as the third argument"
  echo -e "You can run this script in a for loop for specific subjects: ${CYAN} \nfor i in 001 002 003 004; do sbatch $0 <<project folder>> dsur sub-\${i}; done\n${RESET}"
  exit 1
fi

project=${1%/}
template=$2
sub=$3
neuropsytox_utils_jalil=/scratch/jrasgado/neuropsytox_utils
neuropsytox_utils=/scratch/${USER}/neuropsytox_utils
bids=/scratch/${USER}/${project}/Bids
path=/scratch/${USER}/${project}/analysis/smri/DBM
input=${path}/data
preproc=${path}/preproc
container=/scratch/jrasgado/neuropsytox_utils/containers/rabies.sif

if [ "$template" == "sigma" ]; then
  version=${4:-"v7"}
  code_preprocess=${neuropsytox_utils}/code/smri/resources/rat-preprocessing-${version}.sh
  modelfile=${neuropsytox_utils}/Atlas/SIGMA/SIGMA_Wistar_Rat_Brain_TemplatesAndAtlases_Version1.2.1/SIGMA_Rat_Anatomical_Imaging/SIGMA_Rat_Anatomical_InVivo_Template/SIGMA_InVivo_Brain_Template.mnc
  modelmask=${neuropsytox_utils}/Atlas/SIGMA/SIGMA_Wistar_Rat_Brain_TemplatesAndAtlases_Version1.2.1/SIGMA_Rat_Anatomical_Imaging/SIGMA_Rat_Anatomical_InVivo_Template/SIGMA_InVivo_Brain_Mask.mnc
elif [ "$template" == "dsur" ]; then
  version=${4:-"v8"}
  code_preprocess=${neuropsytox_utils}/code/smri/resources/mouse-preprocessing-${version}.sh
  modelfile=${QUARANTINE_PATH}/resources/DSUR_2016/DSUR_40micron_average.mnc
  modelmask=${QUARANTINE_PATH}/resources/DSUR_2016/DSUR_40micron_mask_version2.mnc
elif [ "$template" == "custom" ]; then
  version=${4:-"v8"}
  code_preprocess=${neuropsytox_utils}/code/smri/resources/rat-preprocessing-${version}.sh
  modelfile=${neuropsytox_utils}/Atlas/Custom/custom_template.mnc
  modelmask=${neuropsytox_utils}/Atlas/Custom/custom_mask.mnc
  if [ ! -f ${modelfile} ] || [ ! -f ${modelmask} ]; then
    echo "Custom template files not found. Please ensure they exist at the specified paths."
    exit 1
  fi
else
  echo "Invalid template specified. Use 'sigma', 'dsur', or 'custom'."
  exit 1
fi

mkdir -p ${path}/logs
# Generate a log file of each step performed here
echo "Command executed: $0 $@" >> ${path}/logs/preproc.log
# Redirect all output to the log file
exec > >(tee -a ${path}/logs/preproc.log) 2>&1

# Check if the subject variable is empty
if [ -z "$sub" ]; then
    echo "No subject directories found."
    exit 1
fi

# Preprocessing rat data

for i in $(ls -d ${input}/${sub}); do

    ses=$(find ${i}/ -maxdepth 1 -type d -name "ses-T*" | sed 's|.*/||' | sort -u)
    id=$(basename $i)

    echo ${ses}

    if [ -z "$ses" ]; then
        echo "No session directories found for subject $(basename $i)"
        continue
    fi

    for ses in ${ses}; do
      echo "preprocessing data for subject ${id} ${ses}"
      mkdir -p ${preproc}/${id}/${ses}/anat/
      if [ ! -f ${preproc}/${id}/${ses}/anat/${id}_${ses}_pp_lsq6.nii.gz ]; then

        bash ${code_preprocess} \
          ${preproc}/${id}/${ses}/anat/average.mnc \
          ${preproc}/${id}/${ses}/anat/${id}_${ses}_pp.mnc \
          ${modelfile} \
          ${modelmask}

        mnc2nii -nii ${preproc}/${id}/${ses}/anat/${id}_${ses}_pp.mnc \
         ${preproc}/${id}/${ses}/anat/${id}_${ses}_pp.nii.gz

        mnc2nii -nii ${preproc}/${id}/${ses}/anat/${id}_${ses}_pp_mask.mnc \
          ${preproc}/${id}/${ses}/anat/${id}_${ses}_pp_mask.nii.gz

        mnc2nii -nii ${preproc}/${id}/${ses}/anat/${id}_${ses}_pp_lsq6.mnc \
          ${preproc}/${id}/${ses}/anat/${id}_${ses}_pp_lsq6.nii.gz

        mnc2nii -nii ${preproc}/${id}/${ses}/anat/${id}_${ses}_pp_lsq6_mask.mnc \
          ${preproc}/${id}/${ses}/anat/${id}_${ses}_pp_lsq6_mask.nii.gz

        mincpik -scale 20 -t ${preproc}/${id}/${ses}/anat/${id}_${ses}_pp_lsq6.mnc \
          ${preproc}/${id}/${ses}/anat/${id}_${ses}_pp_lsq6.jpg
      else
        echo "File ${preproc}/${id}/${ses}/anat/${id}_${ses}_pp_lsq6.nii.gz already exists. Skipping."
      fi
    done

done

# chmod -R 777 ${preproc}/
