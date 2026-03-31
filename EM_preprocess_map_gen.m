%% Set up the required paths
% clear
% restoredefaultpath
filePath = matlab.desktop.editor.getActiveFilename;
root0 = fileparts(filePath);

% for rmsobj and EMSeg
addpath(genpath(fullfile(root0, 'lib'))); %path to rms and EMSeg code

%% Load the EM Data. Download here https://datacatalog.med.nyu.edu/dataset/10432
myelin_seg = fullfile(root0, 'data', 'all_my_instances.mat'); 
load(myelin_seg); 

raw_data_aaz = fullfile(root0, 'data', 'rs_raw_img.mat'); 
load(raw_data_aaz); % img is the raw EM data

%% Visualize Slices after binarization
slice_index = 15;
figure;
imagesc(all_my_instances_smoothed(:,:,slice_index)>0); 
colormap gray; 
title(['Slice ' num2str(slice_index) ' of 3D Array']);
axis equal tight;

%% Set the mask to our the rms simulator labels (original method) (1 for myelin and 2 ICS and ECS)
myelin_map = zeros(size(all_my_instances_smoothed)); 
myelin_map(all_my_instances_smoothed == 0) = 2;  
myelin_map(all_my_instances_smoothed ~= 0) = 1;  

%% Visualize the new map
slice_index = 3;
imagesc(myelin_map(:,:,slice_index));
colormap gray;
colorbar;
title(['Transformed Slice ' num2str(slice_index)]);
axis equal tight;

%% Load the raw data
raw_img = fullfile(root0, 'data', 'rs_raw_img.mat');
load(raw_img);

%% Visualize 2 slices of the raw data vs the myelin map
slice_index = 70; 

% Extract the slices
slice1_vol1 = img(:, :, slice_index);
slice1_vol2 = myelin_map(:, :, slice_index);
slice2_vol1 = img(:, :, slice_index + 10); % Another slice
slice2_vol2 = myelin_map(:, :, slice_index + 10);

figure;

subplot(2, 2, 1);
imagesc(slice1_vol1); colormap gray; axis image;
title('Volume 1 - Slice 1');

subplot(2, 2, 2);
imagesc(slice1_vol2); colormap gray; axis image;
title('Volume 2 - Slice 1');

subplot(2, 2, 3);
imagesc(slice2_vol1); colormap gray; axis image;
title('Volume 1 - Slice 2');

subplot(2, 2, 4);
imagesc(slice2_vol2); colormap gray; axis image;
title('Volume 2 - Slice 2');

%% Downsample the map and raw data to make the resolution isotropic at 100 nm

% Make sure the x, y and z are in the correct order
disp(size(all_my_instances_smoothed)); % (983        1316         240)

% % Define scaling factor for y and z directions (0.36 for downsampling)
scale_factor = 0.36;

[original_x, original_y, original_z] = size(img);

all_my_instances_smoothed_resized = zeros(round(original_x * scale_factor), round(original_y * scale_factor), original_z);

% Loop through each slice along the z-direction (since z stays the same)
for z = 1:original_z
    slice = squeeze(all_my_instances_smoothed(:, :, z)); % Extract 2D slice along the y and z axes
    resized_slice = imresize(slice, [round(original_x * scale_factor), round(original_y * scale_factor)], 'nearest');
    all_my_instances_smoothed_resized(: ,: ,z ) = resized_slice;
end

disp(size(all_my_instances_smoothed_resized)); % 354   474   240

%% Downsample the myelin segmentations to isotropic resolution

disp(size(myelin_map)); % (983        1316         240)

% % Define scaling factor for y and z directions (0.36 for downsampling)
scale_factor = 0.36;

[original_x, original_y, original_z] = size(myelin_map);

myelin_map_resized = zeros(round(original_x * scale_factor), round(original_y * scale_factor), original_z);

for z = 1:original_z
    slice = squeeze(myelin_map(:, :, z)); % Extract 2D slice along the y and z axes
    resized_slice = imresize(slice, [round(original_x * scale_factor), round(original_y * scale_factor)], 'nearest');
    myelin_map_resized(: ,: ,z ) = resized_slice;
end

disp(size(myelin_map_resized)); % (354   474   240)

%% Visualize two slices against each other after resizing

slice_index = 30; 

slice1_vol1 = img_resized(:, :, slice_index);
slice1_vol2 = myelin_map_resized(:, :, slice_index);
slice2_vol1 = img_resized(:, :, slice_index + 10); % Another slice
slice2_vol2 = myelin_map_resized(:, :, slice_index + 10);

figure;

subplot(2, 2, 1);
imagesc(slice1_vol1); colormap gray; axis image;
title('Volume 1 - Slice 1');

subplot(2, 2, 2);
imagesc(slice1_vol2); colormap gray; axis image;
title('Volume 2 - Slice 1');

subplot(2, 2, 3);
imagesc(slice2_vol1); colormap gray; axis image;
title('Volume 1 - Slice 2');

subplot(2, 2, 4);
imagesc(slice2_vol2); colormap gray; axis image;
title('Volume 2 - Slice 2');

%% Cropping img_resized and myelin_map_resized to remove missing data
disp(size(img_resized));

img_res_crop = img_resized(15:end-130, 250:end, :);
disp(size(img_res_crop));

%% Visualize after cropping

% Flatten the 3D array into a 1D vector
vol_flat = img_res_crop(:);

figure;
histogram(vol_flat, 256); 
xlabel('Intensity Values');
ylabel('Frequency');
title('Histogram of Flattened 3D Array');
grid on;

%% Visualize raw data vs map
myelin_map_res_crop = myelin_map_resized(15:end-130, 250:end, :);
disp(size(myelin_map_res_crop));

figure;

subplot(1,2,1);
imagesc(squeeze(myelin_map_res_crop(:,11,:)));
colormap gray;
axis image;
% title(['Slice at Z = ', num2str(slice1_index)]);

subplot(1,2,2);
imagesc(squeeze(img_res_crop(:,11,:)));
colormap gray;
axis image;

%% If needed, write the raw data and map after resizing and cropping to a nifti file

% niftiwrite(img_res_crop, fullfile(root0, 'data', 'processed', 'raw_data_100_cropped.nii'));
% niftiwrite(myelin_map_res_crop, fullfile(root0, 'data', 'processed', 'myelin_1_iecs_2_100_cropped.nii'));

%% Write the raw data and map after resizing and cropping to a bin file
vsize = 100; % in nanometers
RMS = rmsobj();

% RMS.saveSubstrate(fullfile(root0, 'data', 'processed', 'myelin_1_iecs_2_100_cropped.bin'), myelin_map_res_crop, vsize);
% RMS.saveSubstrate(fullfile(root0, 'data', 'processed', 'raw_data_100_cropped.bin'), img_res_crop, vsize);

% run simulation using RMS on GPU, output to simulation-results folder

%% Read output files and produce the .mat file with MD and MK
RMS = rmsobj();
MD = zeros(5000,1);
MK = zeros(5000,1);
vs = 100; % if not provided already

% kappa (permeability) at 0.001 
sim = rmsobj(fullfile(root0, 'simulation-results', 'output_myelin_1_iecs_2_100_cropped_kp_0p00100.bin') ,fullfile(root0, 'simulation-files', 'narrow-pulse-btable.txt'));

% Calculate the MD and MK using moments
[Ki,Di] = sim.akc_mom(normr(randn(100,3)));

% Average the rows
MDi = mean(Di,2);
MKi = mean(Ki,2);
MD(:,1)  = MDi;
MK(:,1)  = MKi;
t   = sim.TD;

% Ground truth output
save(fullfile(root0,'simulation-results', 'output_myelin_1_iecs_2_100_cropped_kp_0p00100.mat'),'t','MD','MK');

%% Visualize Results

% load(fullfile(root0,'simulation-results', 'output_myelin_1_iecs_2_100_cropped_kp_0p00100.mat'));

figure;
hold on;

% Plot MD
plot(t, MD, 'LineWidth', 2, 'Color', [0, 0.4470, 0.7410]); % Blue for MD

% Plot MK
plot(t, MK, 'LineWidth', 2, 'Color', [0.8500, 0.3250, 0.0980]); % Orange for MK

box on; 
grid on;
pbaspect([1 1 1]); -
 
xlim([0 100]); % Adjust the time range
ylim([-0.4 2]);

% Add labels
xlabel('$t$, ms', 'Interpreter', 'latex', 'FontSize', 20, 'FontWeight', 'bold');
ylabel('MK/MD', 'Interpreter', 'latex', 'FontSize', 20, 'FontWeight', 'bold');

xticks(0:20:100);
yticks(-0.4:0.4:2);

legend({'MD ($\mu$m$^2$/ms)', 'MK'}, ...
       'Interpreter', 'latex', ...
       'FontSize', 30, ...
       'FontWeight', 'bold', ...
       'Location', 'best', ...
       'Box', 'off');

title('Mean Diffusivity and Kurtosis vs Time', 'Interpreter', 'latex', 'FontSize', 15, 'FontWeight', 'bold');

% Set figure background to white
set(gcf, 'Color', 'white');
set(gca, 'FontSize', 30);  % Adjust font size as needed

% optional save
% saveas(gcf, fullfile(root0, 'figures', 'output-figures', 'output_myelin_1_iecs_2_100_cropped_kp_0p00100_.png'));  % Save current figure as PNG

hold off;

%% Visualize pixel value histograms

figure;
hold on;
histogram(img_res_crop(myelin_map_res_crop == 1), 'FaceColor', 'b', 'EdgeColor', 'k', 'Normalization', 'probability');
histogram(img_res_crop(myelin_map_res_crop == 2), 'FaceColor', 'r', 'EdgeColor', 'k', 'Normalization', 'probability');

xlabel('Raw Data Values');
ylabel('Probability');
title('Histogram of Raw Data for Each Class');
legend('Myelin', 'ICS + ECS');
hold off;

%% Apply Gaussian Filtering to the raw data (if needed, we did not use it in the end)

% Define Gaussian filter parameters
kernel_size = 3; 
sigmaX = 0.5; 
sigmaY = 0.5;
num_classes = 2;

img_res_crop_filtered_p5 = zeros(size(img_res_crop));

% Apply Gaussian blur slice-by-slice since the data was acquired in 2D slices
for z = 1:size(img_res_crop, 3)
    img_res_crop_filtered_p5(:,:,z) = imgaussfilt(img_res_crop(:,:,z), [sigmaX sigmaY]);
end

%% Mapping to the defined points
newPoints = [0, 0.3, 2, 3];
threshold = 0.01;

img_res_crop_no_filter_diff_map = map_diff_intensity(img_res_crop, newPoints, threshold);

%% read a mesoscopic diffusivity map

% [fiber,vs,max_value] = RMS.readFloatingPointMaps(fullfile(root0, 'data', 'processed', 'D_map_isotropic_100_no_filter_Factor_039.bin'));

%% Peak narrowing by mapping the cdf

% Fit diffusivity map using EMSeg to 2 Gaussians

k = 2;  % Number of classes
map = img_res_crop_filtered_p5_diff_map;

[mask, mu, v, p] = EMSeg(map, k);


% Define Dmin and Dmax
Dmin = min(map(:));
Dmax = max(map(:));

% Sample 200 points across D range
D_sample = linspace(Dmin, Dmax, 200);

% Build original distribution using fitted Gaussians
original_distribution = zeros(size(D_sample));
for i = 1:k
    original_distribution = original_distribution + ...
        p(i) * normpdf(D_sample, mu(i), sqrt(v(i)));
end
% end

% Make Gaussians narrower (reduce variance)
narrow_factor = 39;
narrow_v = v / narrow_factor;

narrow_distribution = zeros(size(D_sample));
for i = 1:k
    narrow_distribution = narrow_distribution + ...
        p(i) * normpdf(D_sample, mu(i), sqrt(narrow_v(i)));
end

% Remap the original diffusivity map using CDF mapping
% Compute cumulative sums (CDFs)
original_cdf = cumsum(original_distribution);
original_cdf = original_cdf / max(original_cdf);  % Normalize to [0, 1]

narrow_cdf = cumsum(narrow_distribution);
narrow_cdf = narrow_cdf / max(narrow_cdf);  % Normalize to [0, 1]

% Flatten the original D map
img_vector = map(:);

% Interpolate: map each diffusivity to CDF value (original)
Dmap_cdf_values = interp1(D_sample, original_cdf, img_vector, 'spline', 'extrap');

% Invert: find corresponding distorted diffusivity (narrowed model)
mapped_values = interp1(narrow_cdf, D_sample, Dmap_cdf_values, 'spline', 'extrap');

% Reshape back to original map shape
map_distorted = reshape(mapped_values, size(map));

% Step 8: Plot Results
figure;
subplot(2,2,1);
histogram(map(:), 1024, 'Normalization', 'pdf');
title('Original Dmap Histogram');
xlabel('Diffusivity'); ylabel('PDF');

subplot(2,2,2);
histogram(map_distorted(:), 1024, 'Normalization', 'pdf');
title('Distorted Dmap Histogram');
xlabel('Diffusivity'); ylabel('PDF');

subplot(2,2,3);
plot(D_sample, original_distribution, 'b-', 'LineWidth', 2);
hold on;
plot(D_sample, narrow_distribution, 'r--', 'LineWidth', 2);
legend('Original 2-Gaussian Fit', 'Narrowed 2-Gaussian Fit');
title('Fitted Gaussians');
xlabel('Diffusivity');
ylabel('Probability Density');

subplot(2,2,4);
imagesc(squeeze(map_distorted(25,:,:))); 
colormap gray; colorbar;
title('Distorted Diffusivity Map Slice');
xlabel('X'); ylabel('Y');

sgtitle('Diffusivity Map Distortion using EMSeg');
saveas(gcf, fullfile(root0, 'figures', 'output-figures', 'diff_map_diff_nf_39_map.png'));  

RMS.saveFloatingPointMaps(fullfile(root0, 'data', 'D_map_isotropic_100_no_gray_no_cell_narrow_HHno_filter_Factor_039.bin'), map_distorted, vs);

function diff_map = map_diff_intensity(img, newPoints, threshold)
    % Function to map intensity values for Diff Map based on detected peaks in the histogram.
    % 
    % Inputs:
    % - img: 3D image volume (grayscale)
    % - newPoints: List of desired new intensity mapping values
    % - threshold: Minimum threshold for mapped values
    %
    % Output:
    % - diff_map: Mapped intensity volume

    % Compute histogram
    [counts, binCenters] = histcounts(img, 256);
    smooth_counts = movmean(counts, 20);  % adjust window size if needed

    % Step 1: Find all peaks
    [pks, locs] = findpeaks(smooth_counts);

    % Step 2: Sort peaks by height (descending order)
    [sortedPks, sortedIdx] = sort(pks, 'descend');
    sortedLocs = locs(sortedIdx);

    % Step 3: Select the top 2 highest peaks
    if length(sortedPks) >= 2
        top2Locs = sortedLocs(1:2);
    else
        warning('Less than 2 peaks detected!');
        top2Locs = sortedLocs;
    end

    % Debug output
    fprintf('Top 2 Peak Locations: %s\n', mat2str(top2Locs));

    % Get min and max values from the image
    minVal = min(img(:));
    maxVal = max(img(:));
    fprintf('Image Min Value: %.2f, Max Value: %.2f\n', minVal, maxVal);

    % Define oldPoints based on detected peaks
    oldPoints = [minVal, top2Locs, maxVal];

    % Debug: Print intensity mapping points
    fprintf('Old Points: %s\n', mat2str(oldPoints));
    fprintf('New Points: %s\n', mat2str(newPoints));
    
    % Step 3: Plot histogram
    figure;
    histogram(img(:), 256);  % Use more or fewer bins if needed
    xlabel('Voxel Intensity / Value');
    ylabel('Probability Density');
    title('Histogram of 3D Volume');
    grid on;

    % Apply intensity mapping using spline interpolation
    diff_map = interp1(oldPoints, newPoints, img, 'spline', 'extrap');

    diff_map(diff_map < threshold) = threshold;

    % Debug: Print min/max of mappedVolume after thresholding
    fprintf('Mapped Volume Min: %.4f, Max: %.4f\n', min(diff_map(:)), max(diff_map(:)));

    % Convert `newPoints(2)` to string with 'p' instead of '.'
    intensity_str = strrep(sprintf('%g', newPoints(2)), '.', 'p');

    figure;
    subplot(1, 2, 1);
    imagesc(squeeze(img(25, :, :))); colormap gray; colorbar;
    title(['Original Volume Slice (lp = ' intensity_str ')']);

    subplot(1, 2, 2);
    imagesc(squeeze(diff_map(25, :, :))); colormap gray; colorbar;
    title(['Mapped Diff Volume Slice (lp = ' intensity_str ')']);

    % Histogram of mapped volume
    figure;
    subplot(1, 2, 1);
    histogram(img(:), 256);
    title(['Original Volume Histogram (lp = ' intensity_str ')']);
    xlabel('Intensity');
    ylabel('Frequency');

    subplot(1, 2, 2);
    histogram(diff_map(:), 256);
    title(['Mapped Diff Volume Histogram (lp = ' intensity_str ')']);
    xlabel('Intensity');
    ylabel('Frequency');
end


