%% SIAS-QSM based Arterial/Venous Separation for SIAS-VSASL
% This script performs artery/vein separation using QSM-derived venous
% information and SIAS-VSASL segmentation.
clc;clear;

%% -------------------------------
% Define root and data directory
%% -------------------------------
% Root directory (SIAS_VSASL_MRAV_separation folder)
rootDir = fileparts(pwd);
% Example data folder
dataDir = fullfile(rootDir, 'Example_data');

%% -------------------------------
% Load SIAS-VSASL segmentation
%% -------------------------------
VSMRA_seg_vol = spm_vol([dataDir, '\SIAS_VSASL_seg.nii']);
VSMRA_seg_img = spm_read_vols(VSMRA_seg_vol);

% Remove small isolated components (noise removal)
CC = bwconncomp(VSMRA_seg_img,26);
S = regionprops(CC,'Area');
L = labelmatrix(CC);
VSMRA_seg_img = ismember(L, find([S.Area] >=1000));

%% -------------------------------
% Load QSM image
%% -------------------------------
QSM_vol = spm_vol([dataDir, '\SIAS_QSM.nii']);
QSM_img = spm_read_vols(QSM_vol);

%% -------------------------------
% Extract venous mask from QSM
%% -------------------------------
% Threshold for venous susceptibility (ppm)
vein_mask = QSM_img > 0.1; 

% Remove small noisy components
vein_mask = bwareaopen(vein_mask, 50); 
% Save initial venous mask
QSM_vol.fname = [dataDir, '\SIAS_QSM_seg.nii'];
spm_write_vol(QSM_vol, vein_mask);

%% NOTE:
% In Slicer, manually remove high-susceptibility nuclei and save as:
% SIAS_QSM_seg_clean.nii

%% -------------------------------
% Generate MRV from refined QSM veins
%% -------------------------------
brain_mask = spm_read_vols(spm_vol(fullfile(dataDir, 'brain_mask.nii.gz')));

QSM_vein = spm_read_vols(spm_vol(fullfile(dataDir, 'SIAS_QSM_seg_clean.nii')));
QSM_vein = bwareaopen(QSM_vein, 100);

% Morphological dilation 
se = strel('sphere', 2);            
QSM_vein_imdilate = imdilate(QSM_vein, se);    
MRV_intermediate = QSM_vein_imdilate & VSMRA_seg_img;

% Level Set Segmentation to Enhance Connectivity
segmentation2D = levelset_2d_par(VSMRA_seg_img, (MRV_intermediate)); 
MRV_intermediate = (segmentation2D <= 0);
CC = bwconncomp(MRV_intermediate .* brain_mask,26);
S = regionprops(CC,'Area');
L = labelmatrix(CC);
MRV_intermediate = ismember(L, find([S.Area] >=100));

%% -------------------------------
% Derive MRA by removing venous structures
%% -------------------------------
MRA = VSMRA_seg_img .* (1 - imdilate(MRV_intermediate, se));
% Remove small components
CC = bwconncomp(MRA,26);
S = regionprops(CC,'Area');
L = labelmatrix(CC);
MRA = ismember(L, find([S.Area] >=200)); 

%% Final MRV
MRV = VSMRA_seg_img .* (1 - MRA);

%% -------------------------------
% Save results as NIfTI files
%% -------------------------------
SAVE_MRV_vol = VSMRA_seg_vol;
SAVE_MRV_vol.fname = [dataDir, '\SIAS_MRV.nii'];
spm_write_vol(SAVE_MRV_vol, MRV);

SAVE_MRA_vol = VSMRA_seg_vol;
SAVE_MRA_vol.fname = [dataDir, '\SIAS_MRA.nii'];
spm_write_vol(SAVE_MRA_vol, MRA);

