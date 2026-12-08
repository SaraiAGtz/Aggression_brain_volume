#!/bin/bash

module load cobralab
module load afni

export QBATCH_PPJ=192
export QBATCH_NODES=1
export QBATCH_SYSTEM="slurm"
export QBATCH_CHUNKSIZE=32

## Usage example: bash neuropsytox_utils/code/smri/03_modelbuild.sh <<project folder>> <<sigma, dsur or custom>> [default: sigma]
## This script builds a model for the Jacobian images of the specified project.

RED='\e[31m'
GREEN='\e[32m'
CYAN='\e[36m'
BOLD='\e[1m'
RESET='\e[0m'

if [ -z "$1" ]; then
    echo -e "${RED}${BOLD}Usage:${RESET} ${CYAN} bash $0 <<project folder>> <<sigma, dsur or custom>> ${RESET}"
    echo -e "Usage example: ${CYAN} bash $0 sudmexmor sigma ${RESET}"
    echo -e "This script builds a model for the Jacobian images of the specified project."
    exit 1
fi

project=${1%/}  # Remove trailing slash if present
template=${2:-"sigma"}  # Default template is sigma if not provided
neuropsytox_utils=/scratch/${USER}/neuropsytox_utils
bids=/scratch/${USER}/${project}/Bids
path=/scratch/${USER}/${project}/analysis/smri/DBM
input=${path}/data
preproc=${path}/preproc
jacobians=${path}/jacobians
mkdir -p ${jacobians}

container=${neuropsytox_utils}/containers/afni.sif
if [ ! -f "$container" ]; then
    echo "AFNI container not found. Downloading and building with Apptainer..."
    mkdir -p "$(dirname "$container")"
    apptainer build "$container" docker://afni/afni_make_build:latest

fi

if [ "$template" == "sigma" ]; then
  modelfile=${neuropsytox_utils}/Atlas/SIGMA/SIGMA_Wistar_Rat_Brain_TemplatesAndAtlases_Version1.2.1/SIGMA_Rat_Anatomical_Imaging/SIGMA_Rat_Anatomical_InVivo_Template/SIGMA_InVivo_Brain_Template.nii
  modelmask=${neuropsytox_utils}/Atlas/SIGMA/SIGMA_Wistar_Rat_Brain_TemplatesAndAtlases_Version1.2.1/SIGMA_Rat_Anatomical_Imaging/SIGMA_Rat_Anatomical_InVivo_Template/SIGMA_InVivo_Brain_Mask.nii
elif [ "$template" == "dsur" ]; then
  modelfile=${QUARANTINE_PATH}/resources/DSUR_2016/DSUR_40micron_average.nii
  modelmask=${QUARANTINE_PATH}/resources/DSUR_2016/DSUR_40micron_mask_version2.nii
elif [ "$template" == "custom" ]; then
  modelfile=${neuropsytox_utils}/Atlas/Custom/custom_template.nii
  modelmask=${neuropsytox_utils}/Atlas/Custom/custom_mask.nii
  if [ ! -f ${modelfile} ] || [ ! -f ${modelmask} ]; then
    echo "Custom template files not found. Please ensure they exist at the specified paths."
    exit 1
  fi
else
  echo "Invalid template specified. Use 'sigma', 'dsur', or 'custom'."
  exit 1
fi

# Generate a log file of each step performed here
echo "Command executed: $0 $@" >> ${path}/logs/modelbuild.log
# Redirect all output to the log file
exec > >(tee -a ${path}/logs/modelbuild.log) 2>&1

# Check for updates in the repository
if [ -d "${neuropsytox_utils}/code/smri/optimized_antsMultivariateTemplateConstruction" ]; then
    cd ${neuropsytox_utils}/code/smri/optimized_antsMultivariateTemplateConstruction
    git fetch origin
    if [[ $(git status -uno | grep "branch is up to date") ]]; then
        echo "No updates found in the repository."
    else
        echo "Updates found in the repository. Removing the local copy."
        cd ${neuropsytox_utils}/code/smri
        rm -rf optimized_antsMultivariateTemplateConstruction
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

# Make sure all inputs are deoblique by using 3dWarp -oblique2card from AFNI (container)
# also be sure that all inputs are in RAS orientation by using 3dinfo -orient
find ${preproc} -name "*_pp_lsq6.nii.gz" | while read file; do
    oblique_status=$(3dinfo -is_oblique "$file")
    echo "oblique_status: $oblique_status"
    if [ "$oblique_status" -eq 1 ]; then
        echo "Deobliquing file: $file"
        temp_file="${file%.nii.gz}_deoblique.nii.gz"
        # 3dWarp -oblique2card -prefix "$temp_file" "$file"
        cp $file $temp_file
        3drefit -overwrite -deoblique "$temp_file"
        # Use 3dinfo -orient to check if orientation is in RAS, if not, orient it to RAS
        orientation=$(3dinfo -orient "$temp_file")
        echo "Current orientation of $temp_file: $orientation"
        if [ "$orientation" != "RAS" ]; then
            echo "Reorienting $temp_file to RAS"
            reoriented_file="${temp_file%.nii.gz}_RAS.nii.gz"
            3dresample -orient RAS -prefix "$reoriented_file" -input "$temp_file"
            # 3dcopy "$reoriented_file" "${reoriented_file%.nii.gz}_copy.nii.gz"
            # 3drefit -orient RAS "${reoriented_file}"
            mv "$reoriented_file" "$temp_file"
        else
            echo "$temp_file is already in RAS orientation."
        fi
        mv "$file" "${file%.nii.gz}_original_backup.nii.gz"
        mv "$temp_file" "$file"
    else
        echo "The file $file is not oblique. Skipping."
    fi
done

# Make sure all inputs masks are deoblique by using 3dWarp -oblique2card from AFNI (container)
# also be sure that all inputs mask are in RAS orientation by using 3dinfo -orient
find ${preproc} -name "*_pp_lsq6_mask.nii.gz" | while read file; do
    oblique_status=$(3dinfo -is_oblique "$file")
    echo "oblique_status: $oblique_status"
    if [ "$oblique_status" -eq 1 ]; then
        echo "Deobliquing mask file: $file"
        temp_file="${file%.nii.gz}_deoblique.nii.gz"
        # 3dWarp -oblique2card -prefix "$temp_file" "$file"
        cp $file $temp_file
        3drefit -overwrite -deoblique "$temp_file"
        # Use 3dinfo -orient to check if orientation is in RAS, if not, orient it to RAS
        orientation=$(3dinfo -orient "$temp_file")
        echo "Current orientation of $temp_file: $orientation"
        if [ "$orientation" != "RAS" ]; then
            echo "Reorienting $temp_file to RAS"
            reoriented_file="${temp_file%.nii.gz}_RAS.nii.gz"
            3dresample -orient RAS -prefix "$reoriented_file" -input "$temp_file"
            # 3dcopy "$reoriented_file" "${reoriented_file%.nii.gz}_copy.nii.gz"
            # 3drefit -orient RAS "${reoriented_file}"
            mv "$reoriented_file" "$temp_file"
        else
            echo "$temp_file is already in RAS orientation."
        fi
        mv "$file" "${file%.nii.gz}_original_backup.nii.gz"
        mv "$temp_file" "$file"
    else
        echo "The file $file is not oblique. Skipping."
    fi
done

# Be sure that modelfile and modelmask are in RAS orientation, make a copy of both and save it into jacobians folder
modelfile_ras=${jacobians}/$(basename ${modelfile%.nii}_RAS.nii)
modelmask_ras=${jacobians}/$(basename ${modelmask%.nii}_RAS.nii)
cp ${modelfile} ${modelfile_ras}
cp ${modelmask} ${modelmask_ras}
# Check orientation of modelfile
orientation=$(3dinfo -orient "$modelfile_ras")
echo "Current orientation of $modelfile_ras: $orientation"
if [ "$orientation" != "RAS" ]; then
    echo "Reorienting $modelfile_ras to RAS"
    reoriented_file="${modelfile_ras%.nii}_reoriented.nii"
    3dresample -orient RAS -prefix "$reoriented_file" -input "$modelfile_ras"
    mv "$reoriented_file" "$modelfile_ras"
else
    echo "$modelfile_ras is already in RAS orientation."
fi
# Check orientation of modelmask
orientation=$(3dinfo -orient "$modelmask_ras")
echo "Current orientation of $modelmask_ras: $orientation"
if [ "$orientation" != "RAS" ]; then
    echo "Reorienting $modelmask_ras to RAS"
    reoriented_file="${modelmask_ras%.nii}_reoriented.nii"
    3dresample -orient RAS -prefix "$reoriented_file" -input "$modelmask_ras"
    mv "$reoriented_file" "$modelmask_ras"
else
    echo "$modelmask_ras is already in RAS orientation."
fi

# Create input_jacobians.txt file for model building
if [ ! -f ${input}/input_jacobians.txt ]; then
    find ${preproc} -name "*_pp_lsq6.nii.gz" | awk -F'/' '
    {
        split($0, arr, "/");
        sub("sub-", "", arr[length(arr)-3]);
        sub("ses-", "", arr[length(arr)-2]);
        session[arr[length(arr)-3]] = (session[arr[length(arr)-3]] ? session[arr[length(arr)-3]] "," : "") $0;
        }
        END {
        n = asorti(session, sorted_session);
        for (i = 1; i <= n; i++) {
            split(session[sorted_session[i]], files, ",");
            asort(files);
            line = "";
            for (j in files) {
                line = line (j == 1 ? "" : ",") files[j];
            }
            if (line != "") print line;
        }
    }' > ${input}/input_jacobians.txt
fi

# Create input_jacobians_mask.txt file for model building
if [ ! -f ${input}/input_jacobians_mask.txt ]; then
    find ${preproc} -name "*_pp_lsq6_mask.nii.gz" | awk -F'/' '
    {
        split($0, arr, "/");
        sub("sub-", "", arr[length(arr)-3]);
        sub("ses-", "", arr[length(arr)-2]);
        session[arr[length(arr)-3]] = (session[arr[length(arr)-3]] ? session[arr[length(arr)-3]] "," : "") $0;
        }
        END {
        n = asorti(session, sorted_session);
        for (i = 1; i <= n; i++) {
            split(session[sorted_session[i]], files, ",");
            asort(files);
            line = "";
            for (j in files) {
                line = line (j == 1 ? "" : ",") files[j];
            }
            if (line != "") print line;
        }
    }' > ${input}/input_jacobians_mask.txt
fi

cd ${jacobians}

if [ -f ${input}/input_jacobians.txt ]; then
    session_count=$(awk -F',' '{print NF}' ${input}/input_jacobians.txt | sort -nu | tail -n 1)
    if [ "$session_count" -gt 1 ]; then
        echo "The input_jacobians.txt file contains multiple sessions."
        code_modelbuild=${neuropsytox_utils}/code/smri/optimized_antsMultivariateTemplateConstruction/twolevel_modelbuild.sh

        echo "--------------------------------------------"
        echo "Running model building script: ${code_modelbuild}"
        echo "--------------------------------------------"

        ${code_modelbuild} ${input}/input_jacobians.txt \
            --masks ${input}/input_jacobians_mask.txt \
            --secondlevel-final-target ${modelfile} \
            --secondlevel-final-target-mask ${modelmask}

    else
        echo "The input_jacobians.txt file contains only one session."
        code_modelbuild=${neuropsytox_utils}/code/smri/optimized_antsMultivariateTemplateConstruction/modelbuild.sh

        echo "--------------------------------------------"
        echo "Running model building script: ${code_modelbuild}"
        echo "--------------------------------------------"

        ${code_modelbuild} ${input}/input_jacobians.txt \
            --masks ${input}/input_jacobians_mask.txt \
            --final-target ${modelfile} \
            --final-target-mask ${modelmask}

    fi
fi

echo "jobs submitted for model-building."

            # --firstlevel-starting-target ${modelfile} \
            # --firstlevel-starting-target-mask ${modelmask} \
            # --secondlevel-starting-target ${modelfile} \
            # --secondlevel-starting-target-mask ${modelmask} \
