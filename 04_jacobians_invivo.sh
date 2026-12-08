#!/bin/bash

module load cobralab
#module unload ants/2.6.1
#module load ants/2.6.2

export QBATCH_PPJ=192
export QBATCH_NODES=1
export QBATCH_SYSTEM="slurm"
export QBATCH_CHUNKSIZE=32

## Usage example: bash neuropsytox_utils/code/smri/04_jacobians_invivo.sh <<project folder>> <<smooth value>> [template, default: sigma, smooth value, default: 1mm]
# Usage example for rats: bash neuropsytox_utils/code/smri/04_jacobians_invivo.sh sudmexmor 1mm
# This script runs the jacobian creation processing for the specified project.

RED='\e[31m'
GREEN='\e[32m'
CYAN='\e[36m'
BOLD='\e[1m'
RESET='\e[0m'

if [ -z "$1" ]; then
    echo -e "This script runs the jacobian creation processing for the specified project."
    echo -e "${RED}${BOLD}Usage:${RESET} ${CYAN} bash $0 <<project folder>> <<smooth value>> ${RESET}"
    echo -e "Usage example: ${CYAN} bash $0 sudmexmor 1mm ${RESET}"
    exit 1
fi

project=${1%/}
smooth=${2:-"1mm"}  # Default smooth value is 1mm if not provided
neuropsytox_utils=/scratch/${USER}/neuropsytox_utils
bids=/scratch/${USER}/${project}/Bids
path=/scratch/${USER}/${project}/analysis/smri/DBM
input=${path}/data
preproc=${path}/preproc
jacobians=${path}/jacobians

# Check for updates in the repository
if [ -d "${neuropsytox_utils}/code/smri/optimized_antsMultivariateTemplateConstruction" ]; then
    cd ${neuropsytox_utils}/code/smri/optimized_antsMultivariateTemplateConstruction
    git fetch origin
    if [[ $(git status -uno | grep "branch is up to date") ]]; then
        echo "No updates found in the repository."
    else
        echo "Updates found in the repository. Removing the local copy."
        cd ${neuropsytox_utils}/code/smri
        # rm -rf optimized_antsMultivariateTemplateConstruction #Uncomment when upload it to github
        if [ ! -d "${neuropsytox_utils}/code/smri/optimized_antsMultivariateTemplateConstruction" ]; then
            git clone https://github.com/CoBrALab/optimized_antsMultivariateTemplateConstruction ${neuropsytox_utils}/code/smri/optimized_antsMultivariateTemplateConstruction
        fi
        echo "Cloned the latest version of optimized_antsMultivariateTemplateConstruction."
    fi
    cd -
else
    echo "Repository does not exist locally. Cloning it now."
    git clone https://github.com/CoBrALab/optimized_antsMultivariateTemplateConstruction ${neuropsytox_utils}/code/smri/optimized_antsMultivariateTemplateConstruction
    echo "Cloned the repository successfully."
fi

if [ -f ${input}/input_jacobians.txt ]; then
    session_count=$(awk -F',' '{print NF}' ${input}/input_jacobians.txt | sort -nu | tail -n 1)
    if [ "$session_count" -gt 1 ]; then
        echo "The input_jacobians.csv file contains multiple sessions."
        code_modelbuild=${neuropsytox_utils}/code/smri/optimized_antsMultivariateTemplateConstruction/twolevel_dbm.sh

        echo "--------------------------------------------"
        echo "Running jacobians calculations with the following parameters:"
        echo "Input txt file: ${input}/input_jacobians.txt"
        echo "Smoothing: 4vox,${smooth}"
        echo "Output directory: ${jacobians}"
        echo "Using script: ${code_modelbuild}"
        echo "--------------------------------------------"

        cd ${jacobians}

        # ${code_modelbuild} --jacobian-smooth 4vox,${smooth} ${input}/input_jacobians.txt \
        #  --target-space unbiased --walltime 00:16:00
        ${code_modelbuild} --jacobian-smooth 4vox,${smooth} ${input}/input_jacobians.txt \
         --target-space final-target --walltime 00:16:00

    else
        echo "The input_jacobians.csv file contains only one session."
        code_modelbuild=${neuropsytox_utils}/code/smri/optimized_antsMultivariateTemplateConstruction/dbm.sh

        echo "--------------------------------------------"
        echo "Running jacobians calculations with the following parameters:"
        echo "Input txt file: ${input}/input_jacobians.txt"
        echo "Smoothing: 4vox,${smooth}"
        echo "Output directory: ${jacobians}"
        echo "Using script: ${code_modelbuild}"
        echo "--------------------------------------------"

        cd ${jacobians}

        ${code_modelbuild} --jacobian-smooth 4vox,${smooth} ${input}/input_jacobians.txt --target-space final-target


    fi
fi

# chmod -R 777 ${jacobians}
