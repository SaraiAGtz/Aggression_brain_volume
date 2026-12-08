#!/bin/bash
#SBATCH --time=03:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=30
#SBATCH --account=rrg-mchakrav-ab

## Usage example: bash neuropsytox_utils/code/smri/00_data_arrange.sh <<project folder>> <subject_id>
# This script arranges the data for each subject and session.
# Usage example for rats: bash neuropsytox_utils/code/smri/00_data_arrange.sh sudmexmor sub-42
# Usage example for mice: bash neuropsytox_utils/code/smri/00_data_arrange.sh sudmexmor sub-42
# Usage example for all subjects: bash neuropsytox_utils/code/smri/00_data_arrange.sh sudmexmor sub-*
# You can run this script for specific subjects:
# for i in 001 002 003 004; do bash neuropsytox_utils/code/smri/00_data_arrange.sh <<project folder>> sub-${i}; done

RED='\e[31m'
GREEN='\e[32m'
CYAN='\e[36m'
BOLD='\e[1m'
RESET='\e[0m'

if [ -z "$1" ] || [ -z "$2" ]; then
    echo -e "${RED}${BOLD}Usage:${RESET} ${CYAN} bash $0 <project_name> <subject_id>${RESET}\n"
    echo -e "Usage example for rats: ${CYAN} bash $0 sudmexmor sub-42${RESET}"
    echo -e "Usage example for mice: ${CYAN} bash $0 sudmexmor sub-42${RESET}"
    echo -e "Usage example for all subjects: ${CYAN} bash $0 sudmexmor sub-*${RESET}"
    echo -e "You can run this script for specific subjects: ${CYAN} \nfor i in 001 002 003 004; do bash $0 <<project folder>> sub-\${i}; done\n${RESET}"
    exit 1
fi

project=${1%/}
sub=$2
bids=/scratch/${USER}/${project}/Bids
path=/scratch/${USER}/${project}/analysis/smri/DBM
input=${path}/data
mkdir -p ${input}
mkdir -p ${path}/logs

# Generate a log file of each step performed here
echo "Command executed: $0 $@" >> ${path}/logs/data_arrangement.log

# Redirect all output to the log file
exec > >(tee -a ${path}/logs/data_arrangement.log) 2>&1

# Check if the subject variable is empty
if [ -z "$sub" ]; then
    echo "No subject directories found."
    exit 1
fi

for i in ${bids}/${sub}; do

    echo "------------------------------"
    ses=$(find ${i} -maxdepth 1 -type d -name "ses-T*" | sed 's|.*/||')

    if [ -z "$ses" ]; then
        echo "No session directories found for subject $(basename $i)"
        continue
    fi

    session_count=0
    for ses in ${ses}; do
      echo "arranging data for subject $(basename $i) ${ses}"
      mkdir -p ${input}/$(basename $i)/${ses}/anat/
      cp -r ${i}/${ses}/anat/* ${input}/$(basename $i)/${ses}/anat/
      session_count=$((session_count + 1))
    done

    # Remove the empty subject directory
    if [ -d ${input} ] && [ -z "$(ls -A ${input})" ]; then
        rm -d ${input}
    fi

    chmod -R 777 ${input}/

    echo "Subject $(basename $i) has ${session_count} sessions arranged at $(date)."
done
