% close all
% clear all

filePath = matlab.desktop.editor.getActiveFilename;
root0 = fileparts(filePath);

% setup paths
hipctPath = fullfile(root0, 'hip-ct-parts');

outputPath = fullfile(root0, 'Outputs');

addpath(genpath(fullfile(root0, 'lib')));

%% Load HiP-CTdata

tic;
I = [];
for i = 0:19
    filename = sprintf('part_%u.mat', i);
    file = load(fullfile(hipctPath,filename));
    I = cat(1, I, file.(sprintf('lvl_0_part_%u',i)) );
end
toc;

% Downsample by 2
Id = imresize3(I(:, 1:end-1, 1:end-1), 0.5);
save(fullfile(new_dir, 'downsample_image.mat'), 'Id', '-v7.3');
clear I;

%% Load mask

N1 = 863; N2 = 3191; N3 = 3990;
M = zeros(N1, N2, N3, 'logical');

tic;
for i = 1:N1
    disp(i);
    hi = h5read(fullfile(hipctPath, 'cropped_mask_bool_lvl_0_part_zip.h5'), ...
        '/cropped_mask_bool', [i 1 1], [1 N2 N3]);

    M(i, :, :) = strcmpi(hi, 'true');  % Case-insensitive match (safer)
end
toc;

M = permute(M, [3, 2, 1]); % 3990, 3191, 863 after permutation
save(fullfile(hipctPath, 'mask.mat'), 'M', '-v7.3');

% Downsample mask
Md = imresize3(M(:, 1:end-1, 1:end-1), 0.5, 'nearest');
save(fullfile(hipctPath, 'downsample_mask.mat'), 'Md', '-v7.3'); % half the size above

%% Load downsampled data
% load(fullfile(hipctPath, 'downsample_image.mat')); %Id
% load(fullfile(hipctPath, 'downsample_mask.mat')); %Md

%% Magic wand

[N1, N2, N3] = size(Id);
Mw = zeros(N1, N2, N3, 'logical');
for i = 1:N3
     Mw(:,:,i) = magicwand2(Id(:,:,i), [], [1 N1 N1], [1 1 N2]);
end

Mw2d = sum(Mw, 3) > 10;
Mw2d = ~Mw2d;
save(fullfile(hipctPath, 'downsample_magicwand.mat'), 'Mw2d');

%% Ie is the equalized downsampled version

[N1, N2, N3] = size(Id);
Ie = zeros(N1, N2, N3, 'single');
for i = 1:N3
    disp(i)
    disp(N3)
    Ie(:,:,i) = adapthisteq(single(Id(:,:,i))/65535);
end

%% Segmentation, apply thresholding on the downsampled equalized version
lower_thresh = 0.41;
upper_thresh = 0.99;

Is = (Ie >= lower_thresh) & (Ie <= upper_thresh);

%% Save segmentation

save(fullfile(hipctPath, 'downsample_image_adpathisteq.mat'), 'Ie', '-v7.3');
save(fullfile(hipctPath, 'downsample_segmentation.mat'), 'Is');

%% Fiber orientation
[N1, N2, N3] = size(Ie);
K = 5*[1 1 1];
Kh = floor(K/2);
FA = zeros(N1, N2, N3, 'single');
V1 = zeros(N1, N2, N3, 3, 'single');
colorFA = zeros(N1, N2, N3, 3, 'single');
tic;
parfor i = 1:N1
    i
    for j = 1:N2
        if Mw2d(i,j) ~=0
            for k = 1:N3
                xlist = max(i-Kh(1), 1) : min(i+Kh(1), N1);
                ylist = max(j-Kh(2), 1) : min(j+Kh(2), N2);
                zlist = max(k-Kh(3), 1) : min(k+Kh(3), N3);
                P = Ie(xlist, ylist, zlist);
                [orientation, anisotropy] = estimate_orientation_fft3d(P);
                V1(i, j, k, :) = orientation;
                FA(i, j, k)    = anisotropy;
                colorFA(i, j, k, :) = abs(orientation(:).')*anisotropy;
            end
        end
    end
end
toc;
save(fullfile(hipctPath, 'downsample_colorFA.mat'), 'colorFA', '-v7.3');
save(fullfile(hipctPath, 'downsample_FA.mat'), 'FA', '-v7.3');
save(fullfile(hipctPath, 'downsample_V1.mat'), 'V1', '-v7.3');

%% Display a slice of color FA

figure; imagesc(squeeze(colorFA(:,:,200,[2 1 3]))); axis equal off;

figure('unit','inch','position',[0 0 5 5]); histogram(Ie(Md(:)>0), 100);
xlim([0 0.8]);
xlabel('Intensity')
ylabel('Frequency')
pbaspect([1 1 1]);
box on;
grid on;

%% Save color FA video

% Input: RGBmap - 4D matrix of size [X, Y, Z, 3]
% Output: color_FA_video.mp4 saved to disk

% Example data:
% RGBmap = rand([128, 128, 60, 3]);  % [X, Y, Z, RGB]

% --- Video Settings ---
outputFilename = fullfile(outputPath, 'color_FA_video.avi');
frameRate = 10;  % frames per second

% Create VideoWriter object
v = VideoWriter(outputFilename);
v.FrameRate = frameRate;
open(v);

% Get number of slices
[~, ~, Z, ~] = size(colorFA);

% Create figure for rendering
hFig = figure('unit','inch','position',[0 0 5 6],'Color', 'k', 'Visible','on');

for z = 3:Z-2
    % Extract slice
    sliceRGB = squeeze(colorFA(:,:,z,[2 1 3]));
    
    % Display image
    imshow(sliceRGB);
    title(sprintf('Slice %d/%d', z, Z), 'Color', 'w', 'FontSize', 14);
    axis equal off;
    
    % Capture frame
    frame = getframe(hFig);
    writeVideo(v, frame);
end

% Close video file
close(v);

close(hFig);

fprintf('Video saved to %s\n', outputFilename);

figure('unit','inch','position',[0 0 5 6]); imagesc(squeeze(colorFA(:,:,200,[2 1 3]))); axis equal off
