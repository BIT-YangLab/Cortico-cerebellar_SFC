#!/bin/bash

hcp_subject_id=$1
hcp_input_dir=$2
tmp_dir=$3

MNI152_T1_image="/home/xinyu/VDisk1/Xinyu/2024_annotated_connectome/Annotated_Connectomic/src/templates/volume/MNI152_T1_1mm_brain.nii.gz"

native_ref_T1_image="${hcp_input_dir}/${hcp_subject_id}/T1w_acpc_dc_restore_brain.nii.gz"
T1wDividedByT2w_image="${hcp_input_dir}/${hcp_subject_id}/T1wDividedByT2w.nii.gz"
MNI_T1wDividedByT2w_image="${hcp_input_dir}/${hcp_subject_id}/T1wDividedByT2w_space_MNI152.nii.gz"

antsRegistrationSyN.sh -d 3 -f "${MNI152_T1_image}" -m "${native_ref_T1_image}" -o "${tmp_dir}/${hcp_subject_id}_"

native_to_MNI152_aff_ants="${tmp_dir}/${hcp_subject_id}_0GenericAffine.mat"
native_to_MNI152_warp_ants="${tmp_dir}/${hcp_subject_id}_1Warp.nii.gz"

antsApplyTransforms -d 3 -i "${T1wDividedByT2w_image}" -r "${native_ref_T1_image}" -o "${MNI_T1wDividedByT2w_image}" -t "[${native_to_MNI152_aff_ants}, 0]" -t "${native_to_MNI152_warp_ants}" -n "BSpline"

# clean tmp files.
rm -rf "${tmp_dir}/${hcp_subject_id}_*"

