#!/bin/bash
#SBATCH --time=07:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=80
#SBATCH --account=rrg-mchakrav-ab

module load cobralab

## Usage example: sbatch neuropsytox_utils/code/smri/01-5_AIDAqc.sh <<project folder>>
## Usage example: sbatch neuropsytox_utils/code/smri/01-5_AIDAqc.sh sudmexmor
## This script runs AIDAqc for the specified project.

RED='\e[31m'
GREEN='\e[32m'
CYAN='\e[36m'
BOLD='\e[1m'
RESET='\e[0m'

if [ -z "$1" ]; then
    echo -e "${RED}${BOLD}Usage:${RESET} ${CYAN} sbatch $0 <<project folder>> ${RESET}"
    echo -e "Usage example: ${CYAN} sbatch $0 sudmexmor ${RESET}"
    echo -e "This script runs AIDAqc for the specified project."
    exit 1
fi

project=${1%/}
neuropsytox_utils_jalil=/scratch/jrasgado/neuropsytox_utils
neuropsytox_utils=/scratch/${USER}/neuropsytox_utils
bids=/scratch/${USER}/${project}/Bids
path=/scratch/${USER}/${project}/analysis/smri/DBM
input=${path}/data
qc_output=${path}/data/qc
AIDA_container=${neuropsytox_utils}/containers/aidaqc.sif

# Check if the AIDA container exists, if not, create it
if [ ! -f "${AIDA_container}" ]; then
  echo "AIDA container does not exist. Creating container..."
  mkdir -p ${neuropsytox_utils}/containers
  cd ${neuropsytox_utils}/containers
  # Download the repository
  git clone https://github.com/Aswendt-Lab/AIDAqc.git
  cd AIDAqc
  # Create a new apptainer container
  singularity build ${AIDA_container} apptainer.def
  cd ..
  rm -rf AIDAqc

else
  echo "Using existing AIDA container: ${AIDA_container}"
fi

if [ ! -d "${qc_output}" ]; then
  echo "QC output directory does not exist. Running analysis..."
  singularity exec -B /scratch:/scratch ${AIDA_container} \
    ParsingData.py \
      -i ${input} \
      -o ${qc_output} \
      -f nifti
else
  echo "QC output directory already exists. Skipping analysis."
fi
