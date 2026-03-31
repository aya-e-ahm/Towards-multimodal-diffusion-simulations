%% Setup the paths

filePath = matlab.desktop.editor.getActiveFilename;
root0 = fileparts(filePath);

%% Load the uniform directions in sphere
load(fullfile(root0, 'lib', 'uniform_dirs_642'));

%% Prepare HiP-CT

% Load the HiP-CT sample, fix the path as needed
full_mask = [];

for i = 0:19
    filename = sprintf('simulation_files/chunks/hip-ct-parts/part_%d.mat', i);
    varname = sprintf('lvl_0_part_%d', i);
    disp(i);
    data = load(filename);
    chunk = data.(varname);  % dynamic field access
    full_mask = cat(1, full_mask, chunk);  % concatenate along 1st dimension
end

clear chunk varname;

% Downsample by a factor of 2
full_mask = imresize3(full_mask(:, 1:end-1, 1:end-1), 0.5);

% adaptive histogram equalization
[N1, N2, N3] = size(full_mask);
full_mask_eq = zeros(N1, N2, N3, 'single');
disp(1);

for i = 1:N3
    disp(i);
    full_mask_eq(:,:,i) = adapthisteq(single(full_mask(:,:,i))/65535);
end
clear full_mask;

% FFT to calculate the power spectrum
fprintf('Performing FFT on full volume...\n');
full_mask_eq_fft = fftn(full_mask_eq);
full_mask_eq_fft = fftshift(full_mask_eq_fft);
full_mask_eq_fft = abs(full_mask_eq_fft);
fprintf('FFT end\n');
clear full_mask_eq;

% Resample for isotropic delta q in all directions before calculating the power spectrum

[Nx, Ny, Nz] = size(full_mask_eq_fft);  % [x, y, z] microns

% Figure out voxel spacing in q-space (delta q)
% delta_q = 1 / FOV_real  (in inverse microns)
% 1.72 = 0.86 * 2 since we downsampled by a factor of 2
delta_q = 1 ./ [1.72*Nx 1.72*Ny 1.72*Nz];  % [dq_x, dq_y, dq_z]

% Find scaling factors to make dq isotropic
% We want all deltaq to match the smallest step (largest resolution in q-space)
target_dq = min(delta_q);
scale_factors = delta_q / target_dq;  % how much to scale each axis in q-space

% Compute new isotropic size
new_size = round([Nx, Ny, Nz] .* scale_factors);

fprintf('Original size: [%d %d %d]\n', size(full_mask_eq_fft));
fprintf('Target isotropic delta q: %.4f\n', target_dq);
fprintf('Scale factors: [%.3f %.3f %.3f]\n', scale_factors);
fprintf('Resized size: [%d %d %d]\n', new_size);

% Resize in q-space (after abs FFT)
hipct_qspace_iso = imresize3(full_mask_eq_fft, new_size, 'linear');
disp(size(hipct_qspace_iso));

clear full_mask_eq_fft;

% Downsample the whole 1995, 1995, 1995 to 665, 665, 665 for comp limit
% q-space resolution (delta q) is what changed, qmax did not change, 
% As if FOV changed and resolution is the same
original_size = size(hipct_qspace_iso);  % [1995, 1995, 1995]
fprintf('Original size: [%d, %d, %d]\n', original_size);

scale_factor = 1/3;
hipct_qspace_iso_ds665 = imresize3(hipct_qspace_iso, scale_factor, 'linear');
fprintf('Downsampled size: [%d, %d, %d]\n', size(hipct_qspace_iso_ds665));

hipct_qspace_iso_ds665_sq = hipct_qspace_iso_ds665.^2;

save(fullfile(root0, 'hipct_simulated_signal_from_power_spectrum_iso_665.mat'), 'hipct_qspace_iso_ds665_sq');
clear hipct_qspace_iso hipct_qspace_iso_ds665;

%% From the signal values, produce ODFs

% Define power spectrum sources
power_spectra = {
    'hipct_qspace_iso_ds665_sq'
};
power_labels = {'665'}; % Final Choice
% Define rho divisors (N / divisor gives length of rho_vals)
rho_divs = [2];

% Output directory
outdir = fullfile(root0, 'outputs');

% Loop over all combinations
for ps_idx = 1:length(power_spectra)
    ps_varname = power_spectra{ps_idx};
    ps_label = power_labels{ps_idx};
    ps_varname
    ps_label

    % Load power spectrum from workspace
    power_spectrum = evalin('base', ps_varname); 

    for rdiv = rho_divs
        % Normalize the inverse FFT
        p_r = fftshift(ifftn(ifftshift(power_spectrum)));
        p_r = p_r / max(p_r(:));  % Normalize

        % Use directions from uniform_dirs
        sz = size(uniform_dirs);
        N_dirs = sz(1);
        directions = uniform_dirs;

        % Define rho_vals based on rho_div
        N = size(power_spectrum, 1);
        rho_len = floor(N / rdiv) - 1;
        rho_vals = linspace(0, rho_len, 100);

        % Compute ODF
        w = compute_odf(p_r, directions, rho_vals);
        w = w / max(w);  % Normalize

        % Descriptive filename
        tag = sprintf('ps%s_rho%d', ps_label, rdiv);
        fig_path = fullfile(outdir, [tag, '.fig']);
        jpg_path = fullfile(outdir, [tag, '.jpg']);
        mat_path = fullfile(outdir, [tag, '.mat']);

        % Save .mat file
        save(mat_path, 'w');

        % Plot and save figure
        f = figure('Visible', 'off');
        scatter3(directions(:,1).*w, directions(:,2).*w, directions(:,3).*w, ...
                 20, w, 'filled');
        axis equal; colorbar;
        xlabel('X'); ylabel('Y'); zlabel('Z');
        title(['ODF for ', tag]);

        % Save figure
        savefig(f, fig_path);
        saveas(f, jpg_path);
        close(f);
    end
end

%% functions

function w = compute_odf(p, directions, rho_vals)
    % p: 3D diffusion PDF (Nx x Ny x Nz)
    % directions: [N_directions x 3] array of unit vectors u_i
    % rho_vals: [1 x M] vector of radial distances, e.g. linspace(0, 5, 25)
    
    [Nx, Ny, Nz] = size(p);
    center = floor(([Nx, Ny, Nz] + 1) / 2);  % Assume center of PDF is origin

    N_dirs = size(directions, 1);
    N_rho = length(rho_vals);
    
    w = zeros(N_dirs, 1);  % Output: w(u_i) per direction
    
    % Precompute weights
    delta_rho = rho_vals(2) - rho_vals(1);
    weights = rho_vals .^ 2 * delta_rho; 

    % Loop over each direction u_i
    for i = 1:N_dirs
        u = directions(i, :);  % Current direction

        % For each rho, compute the sampling location
        samples = rho_vals' * u;  % [M x 3]

        % Convert to volume indices (1-based MATLAB indexing)
        x_idx = samples(:, 1) + center(1);
        y_idx = samples(:, 2) + center(2);
        z_idx = samples(:, 3) + center(3);
        
        % Interpolate p(rho * u) using trilinear interpolation
        p_vals = interp3(p, y_idx, x_idx, z_idx, 'linear', 0);

        % Compute Riemann sum for w(u)
        w(i) = sum(p_vals .* weights');
    end
end

