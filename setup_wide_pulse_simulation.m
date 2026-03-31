filePath = matlab.desktop.editor.getActiveFilename;
root0 = fileparts(filePath);

targetDataPath = fullfile(root0, 'data', 'hip-ct');

% For RMS
addpath(genpath(fullfile(root0,'lib')));

%% Load required data
load(fullfile(targetDataPath, 'downsample_segmentation.mat')); % Is
load(fullfile(targetDataPath, 'downsample_mask.mat')); % Md

%% visualize
subplot(1, 2, 1);
imshow(squeeze(Is(100, :, :)));
subplot(1, 2, 2);
imshow(squeeze(Md(100, :, :)));

%% 

Ix = find(squeeze(sum(Md, [2,3])));
Iy = find(squeeze(sum(Md, [1,3])));
Iz = find(squeeze(sum(Md, [1,2])));

Ix = min(Ix):max(Ix);
Iy = min(Iy):max(Iy);
Iz = min(Iz):max(Iz);

Mi = Md(Ix, Iy, Iz);
Ii = Is(Ix, Iy, Iz);

Gi = uint16((Ii+1) .*Mi);

%%
RMS = rmsobj();
[geom,vs] = RMS.readSubstrate(geom_bin_path);

% vs, 1720 for HiP-CT, 100 for EM
vs = 1720;

RMS.saveSubstrate(fullfile(root0, 'data', 'hipct_geometry.bin'), Gi, vs);
%%
[fiber_read, vs_read] = RMS.readSubstrate(fullfile(root0, 'data', 'hipct_geometry.bin'));

%% b-table

% The protocol design and grad repulsion code is proprietary

ndirs = 60;
gdir = MultiShellRepulsionTrials(ndirs,1);
bval = 0.25:0.25:1.5; bval = bval(:);
DEL = 10:10:100; DEL = DEL(:);
del = 4*ones(size(DEL));
TE = DEL + del;
btab = btabgen(gdir,bval,[DEL del TE],fullfile(root0, 'simulation-files', 'wide-pulse-btable.txt'));

%% Produce the job.sh file for the simulation
% fix the paths accordingly

target = fullfile(root0, 'simulation-results');
fileID = fopen(fullfile(target, 'job_ADRD.sh'),'w');

rootrms = fullfile(root0, 'lib', 'rms-files');
fprintf(fileID,'#!/bin/bash\n');
filename = 
Din = 2;
Dex = 2;

% File names (needs setup)
exe_name         = 'rms_original_89';       % compiled CUDA executable
geom_file        = 'hipct_geometry.bin';    % input geometry file
btable_file      = 'wide-pulse-btable.txt'; % diffusion acquisition table
output_file      = 'result_ADRD.bin';       % main output
pgse_output_file = 'result_pgse_ADRD.bin';  % PGSE output

% Other parameters
voxstep = 0.05;   % 0.05 for HiP-CT, 0.9 for EM
Din = 0.3; Dex = 2; 

command = sprintf('%s %s %s %s -time %u -particle %u -space 1 -permeability %.5f -dintra %.2f -dextra %.2f -mspoints 50 -voxstep %.2f -pgse %s\n', ...
    fullfile(rootrms, exe_name), ...          % executable
    fullfile(target, geom_file), ...          % input geometry
    fullfile(target, btable_file), ...        % b-table
    fullfile(target, output_file), ...        % main output
    max(TE)+1, ...                            % total time, ms
    5e5, ...                                  % number of random walkers
    0, ...                                    % permeability, um/ms
    Din, ...                                  % ICS intrinsic diffusivity, um^2/ms
    Dex, ...                                  % ECS intrinsic diffusivity, um^2/ms
    voxstep, ...                              % voxel size
    fullfile(target, pgse_output_file));      % PGSE output

fprintf(fileID,command);
fclose(fileID);
