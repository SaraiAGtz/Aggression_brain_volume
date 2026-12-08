#!/bin/bash
#SBATCH --time=10:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=192
#SBATCH --account=rrg-mchakrav-ab

module load cobralab
### Usage example: sbatch neuropsytox_utils/code/smri/08_plotTrayectories.sh <<project folder>> [smooth value, default: 4vox]
### This script plots trayectories for the specified project and smoothness level.

if [ -z "$1" ]; then
    echo "Usage: $0 <project folder> [smooth value, default: 4vox]"
    exit 1
fi

project=${1%/}
smooth=${2:-"4vox"}  # Default smooth value is 4vox if not provided
neuropsytox_utils=/scratch/${USER}/neuropsytox_utils
bids=/scratch/${USER}/${project}/Bids
path=/scratch/${USER}/${project}/analysis/smri/DBM
jacobians=${path}/jacobians
path_dbm=${jacobians}/dbm
input=${path}/data
preproc=${path}/preproc

cd ${path}

# Rscript ${neuropsytox_utils}/code/smri/08_plotTrayectories.R ${jacobians} ${smooth} --save  #cambié esta línea para correr mi relevel ref

Rscript /scratch/aguilars/neuropsytox_utils_edit/code/smri/08_plotTrayectories.R ${jacobians} ${smooth} --save
