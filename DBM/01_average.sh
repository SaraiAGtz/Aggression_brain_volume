#!/bin/bash
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=80
#SBATCH --account=rrg-mchakrav-ab

module load cobralab

## Usage example: sbatch neuropsytox_utils/code/smri/01_average.sh <<project folder>> sub-ID [<suffix>, default: run-02_T2w]
# This script averages the T2w images for each subject and session.
# Usage example for rats: sbatch neuropsytox_utils/code/smri/01_average.sh sudmexmor sub-42
# Usage example for mice: sbatch neuropsytox_utils/code/smri/01_average.sh sudmexmor sub-42
# You can run this script for specific subjects:
# for i in 001 002 003 004; do sbatch neuropsytox_utils/code/smri/01_average.sh <<project folder>> sub-${i} run-02_T2w; done
# for i in $(ls -d sudmexmor/Bids/sub-*); do sbatch neuropsytox_utils/code/smri/01_average.sh sudmexmor $(basename ${i}) T2w; done

RED='\e[31m'
GREEN='\e[32m'
CYAN='\e[36m'
BOLD='\e[1m'
RESET='\e[0m'

if [ -z "$1" ] || [ -z "$2" ]; then
  echo -e "${RED}${BOLD}Usage:${RESET} ${CYAN} sbatch $0 <project_name> <subject_id>${RESET} [<suffix>, default: run-02_T2w]"
  echo -e "Usage example for rats: ${CYAN} sbatch $0 sudmexmor sub-42${RESET}"
  echo -e "Usage example for mice: ${CYAN} sbatch $0 sudmexmor sub-42${RESET}"
  echo -e "Usage example for all subjects: ${CYAN} sbatch $0 sudmexmor sub-* T2w${RESET}"
  echo -e "You can run this script for specific subjects: ${CYAN} \nfor i in 001 002 003 004; do sbatch $0 <<project folder>> sub-\${i} run-02_T2w; done\n${RESET}"
  echo -e "for i in \$(ls -d sudmexmor/Bids/sub-*); do sbatch $0 sudmexmor \$(basename \${i}) T2w; done"
  exit 1
fi

project=${1%/}
sub=$2
suffix=${3:-run-02_T2w}  # Default suffix is run-02_T2w if not provided
neuropsytox_utils=/scratch/${USER}/neuropsytox_utils
bids=/scratch/${USER}/${project}/Bids
path=/scratch/${USER}/${project}/analysis/smri/DBM
input=${path}/data
preproc=${path}/preproc
mkdir -p ${preproc}
mkdir -p ${path}/logs

# Generate a log file of each step performed here
echo "Command executed: $0 $@" >> ${path}/logs/average.log
# Redirect all output to the log file
exec > >(tee -a ${path}/logs/average.log) 2>&1

# Check if the subject variable is empty
if [ -z "$sub" ]; then
  echo "No subject directories found."
  exit 1
fi

# Averaging rat data

for i in $(ls -d ${input}/${sub}); do

  echo "------------------------------"
  ses=$(find ${i}/ -maxdepth 1 -type d -name "ses-T*" | sed 's|.*/||' | sort -u)
  id=$(basename $i)

  if [ -z "$ses" ]; then
    echo "No session directories found for subject $(basename $i)"
    continue
  fi

  for ses in ${ses}; do

    if [ ! -d "${preproc}/${id}/${ses}/anat/average.nii.gz" ]; then
      echo "Averaging data for subject ${id} ${ses}"
    else
      echo "File ${preproc}/${id}/${ses}/anat/average.nii.gz already exists. Skipping analysis."
      continue
    fi

    mkdir -p ${preproc}/${id}/${ses}/anat/

    dim4=$(fslinfo ${path}/data/${id}/${ses}/anat/${id}_${ses}_${suffix}.nii.gz | awk '/dim4/ {print $2}' | head -n 1)

    if [ "$dim4" == 1 ]; then
      echo "The input have only one volume, copying it as average.nii.gz."
      cp ${path}/data/${id}/${ses}/anat/${id}_${ses}_${suffix}.nii.gz ${preproc}/${id}/${ses}/anat/average.nii.gz
    elif [ "$dim4" == 2 ]; then
      echo "The input has 2 volumes, proceeding with averaging."
    else
      echo "Bad input: The input has ${dim4} volumes, expected 1 or 2. Exiting."
    fi

    if [ ! -f ${preproc}/${id}/${ses}/anat/average.nii.gz ]; then
      bash ${neuropsytox_utils}/code/smri/resources/invivo-average.sh ${preproc} ${path} ${id} ${ses} ${suffix}
      echo "average.nii.gz created for ${id} ${ses}."

      echo "------------------------------------------"
    else
      echo "average.nii.gz already exists for ${id} ${ses}, skipping."
    fi

  done

  # chmod -R 777 ${preproc}/

done
