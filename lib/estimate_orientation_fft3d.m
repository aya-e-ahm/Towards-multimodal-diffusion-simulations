function [orientation, FA, tensor] = estimate_orientation_fft3d(patch)
% estimate_orientation_fft3d - estimates local fiber orientation
% from a 3D image patch using FFT-based tensor fitting.

% Input:  patch - 3D image patch (e.g., 32x32x32)
% Output: orientation - unit vector of principal fiber direction
%         tensor - 3x3 diffusion tensor estimated from power spectrum

% Step 1: Compute FFT and Power Spectrum
F = fftshift(fftn(patch));
P = abs(F).^2;
% P = ifftshift(ifftn(P));
% P = abs(P);

% Step 2: Normalize Power Spectrum
P = P / sum(P(:));

% Step 3: Create frequency grid
[nx, ny, nz] = size(P);
[x, y, z] = ndgrid( ...
    linspace(-0.5, 0.5, nx), ...
    linspace(-0.5, 0.5, ny), ...
    linspace(-0.5, 0.5, nz));

% Step 4: Compute covariance matrix (diffusion tensor in frequency domain)
coords = [x(:), y(:), z(:)];
P_flat = P(:);
mean_freq = sum(coords .* P_flat, 1); % mean frequency vector
coords_centered = coords - mean_freq;
tensor = (coords_centered' * (coords_centered .* P_flat)); % 3x3 matrix

% Step 5: Eigen-decomposition
[V, D] = eig(tensor);
D = diag(D);
[~, idx] = min(D); % smallest eigenvalue
orientation = V(:, idx); % fiber direction
FA = std(D)/rms(D);

% Normalize orientation vector
orientation = orientation / norm(orientation);
end
