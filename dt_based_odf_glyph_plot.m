% Setup paths
filePath = matlab.desktop.editor.getActiveFilename;
root0 = fileparts(filePath);

rawSegPath = fullfile(root0,'RaW-seg-master');

addpath(genpath(fullfile(rawSegPath, 'lib')));

% Setup other directories
rootData = fullfile(root0,'data');

unzip(fullfile(rawSegPath,'tools','bingham.zip'),fullfile(root0,'tools'));
unzip(fullfile(rawSegPath,'tools','polarch_SHT.zip'),fullfile(root0,'tools'));
addpath(genpath(fullfile(rawSegPath, 'tools')));

target = fullfile(root0,'Outputs'); 

%% Load data
load(fullfile(rootData, 'downsample_colorFA.mat'));
disp('downsample_colorFA loaded');

load(fullfile(rootData, 'downsample_V1.mat'));
disp('downsample_V1 loaded');

load(fullfile(rootData, 'downsample_FA.mat'));
disp('downsample_FA loaded');

load(fullfile(rootData, 'downsample_mask.mat'));

%% Extract only high FA voxels and within the 8 segmented fascicles
mask = FA > 0.5 & Md;
v1m = V1(:,:,:,1); v1m = v1m(mask(:));
v2m = V1(:,:,:,2); v2m = v2m(mask(:));
v3m = V1(:,:,:,3); v3m = v3m(mask(:));

% preserve their principle directions
tangent = [v1m, v2m, v3m];
tangent = double(tangent);

tangenti = tangent(randsample(size(tangent,1), 2e4),:);

%% Apply spherical harmonic decomposition to the FOD with an order of 6 and plot glyph
nord = 6;
figure('unit','inch','position',[0 0 5 5])
as.fodsht(fod,nord,'smooth','false','density','low','range',[0 10],'colorbar','off','glyph','on');
xlim([-1 1]*1e-3); ylim([-1 1]*1e-3); zlim([-2 2]*1e-3)
axis on equal;
xlabel('X');
ylabel('Y');
zlabel('Z');
daspect([1 1 1])
view(v)