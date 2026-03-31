% Plot the normalized ODF on a sphere using the uniform directions and the computed ODF values.
f = figure('Visible', 'on');
w_abs = abs(w);
w_norm = w_abs / max(w_abs);
scatter3(uniform_dirs(:,1).*w_norm, uniform_dirs(:,2).*w_norm, uniform_dirs(:,3).*w_norm, ...
         20, w_norm, 'filled');
axis equal; colorbar;
xlabel('X'); ylabel('Y'); zlabel('Z');
title(['ODF for ']);
view(3);

%% Plot with thresholds
w_plot = w_norm;

% Define thresholds
% thresholds = [0, 0.75, 0.9, 0.95, 0.98, 0.9999];
thresholds = [0.75];

for i = 1:length(thresholds)
    T = thresholds(i);
    
    % Filter data
    mask = w_plot >= T;
    w_filt = w_plot(mask);
    dirs_filt = uniform_dirs(mask, :);
    
    % Create Figure with white background
    f = figure('Color', 'w'); 
    
    % Scatter Plot
    scatter3(dirs_filt(:,1).*w_filt, dirs_filt(:,2).*w_filt, dirs_filt(:,3).*w_filt, ...
             20, w_filt, 'filled');
    
    % Fix Axes Ranges
    xlim([-1 1]);
    ylim([-1 1]);
    zlim([-1 1]);
    
    % Formatting
    axis square; % Keeps the -1 to 1 box looking like a cube
    grid on;
    view(3);
    colormap('jet'); % High-contrast map that pops on white
    
    % Labels and Title (Enlarged)
    xlabel('X', 'FontSize', 12); 
    ylabel('Y', 'FontSize', 12); 
    zlabel('Z', 'FontSize', 12);
    title(['ODF for Threshold: ', num2str(T)], 'FontSize', 18); 
    
    % Colorbar setup
    cb = colorbar;
    set(cb, 'FontSize', 14); 
    caxis([0, 1]); % Compatibility fix for clim
    
    set(gca, 'FontSize', 12);
end

%% Plot glyph

T = 0.98

mask = w_plot >= T;
w_filt = w_plot(mask);
dirs_filt = uniform_dirs(mask, :);

rep_dirs = replicate_directions_by_weight(dirs_filt, w_filt, 2e4);
as = analyzeseg();

fod = as.fodsphere([rep_dirs;-rep_dirs],'density','low','range',[0 10]);
norm_fod = fod / max(fod(:));
nord = 6;
figure('unit','inch','position',[0 0 5 5])
as.fodsht(norm_fod,nord,'smooth','false','density','low','range',[0 10],'colorbar','off','glyph','on');
xlim([-1 1]); ylim([-1 1]); zlim([-1 1])
axis on equal;
xlabel('X');
ylabel('Y');
zlabel('Z');
view(3);