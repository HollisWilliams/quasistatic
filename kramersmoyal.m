clear; clc; close all; 
 
%% ============================================================
% 1. Setup and File Discovery
% =============================================================

set(groot, 'defaultAxesFontSize', 22);         % Tick numbers
set(groot, 'defaultTextFontSize', 22);         % General text
set(groot, 'defaultLegendFontSize', 20);       % Legends
set(groot, 'defaultAxesFontName', 'Times New Roman'); % Font
set(groot, 'defaultAxesLineWidth', 1.5);       % Axis thickness
set(groot, 'defaultAxesTickDir', 'in');        % Ticks point inward


folderPath = uigetdir('', 'Select the ttt_f04_kn2500 folder');

files = dir(fullfile(folderPath, 't04*_b_bf_*.h5'));

if isempty(files)
    error('No HDF5 files found in the selected folder. Check that you extracted simulation_data.tar (doi:10.5281/zenodo.25011897) and selected ttt_f04_kn2500.');
end

% Sort files chronologically
[~, idx] = sort({files.name});
files = files(idx);

% Window to show the stochastic trajectories

nFramesToLoad = length(files);
dt = 0.005; % Time step 
time_vec = (0:(nFramesToLoad-1)) * dt;

fprintf('Loading %d frames to extract trajectories...\n', nFramesToLoad);

%% ============================================================
% 2. Load Data and Extract Persistent Contacts
% =============================================================
F_mag_all  = cell(nFramesToLoad, 1);
PairID_all = cell(nFramesToLoad, 1);

for i = 1:nFramesToLoad
    filePath = fullfile(folderPath, files(i).name);
    
    % Read and reshape Normal force
    F_vec = h5read(filePath, '/Normal');
    N_contacts = length(F_vec) / 3;
    F_vec = reshape(F_vec, [3, N_contacts])';
    F_mag_all{i} = sqrt(F_vec(:,1).^2 + F_vec(:,2).^2 + F_vec(:,3).^2);
    
    % Read IDs and create unique PairID
    ID1 = h5read(filePath, '/ID1');
    ID2 = h5read(filePath, '/ID2');
    PairID_all{i} = double(min(ID1, ID2)) * 1e6 + double(max(ID1, ID2));
end

% Find contacts that exist in ALL loaded frames
persistentPairs = PairID_all{1};
for i = 2:nFramesToLoad
    persistentPairs = intersect(persistentPairs, PairID_all{i});
end
fprintf('Found %d contacts that persist through all %d frames.\n', length(persistentPairs), nFramesToLoad);

%% ============================================================
% 3. Extract Trajectories and Filter for Crossovers
% =============================================================
% Build a matrix of trajectories for the persistent pairs
nPersistent = length(persistentPairs);
Trajectories = zeros(nFramesToLoad, nPersistent);

for i = 1:nFramesToLoad
    % Find the indices of the persistent pairs in the current frame
    [~, loc] = ismember(persistentPairs, PairID_all{i});
    Trajectories(i, :) = F_mag_all{i}(loc);
end

% Calculate the global mean force (across all frames and all contacts)
all_forces = vertcat(F_mag_all{:});
global_mean_F = mean(all_forces);
fprintf('Global mean force <f> = %.3f\n', global_mean_F);

% Find trajectories that cross the global mean force line
% (i.e., they have values both below and above the mean)
crossesMean = false(nPersistent, 1);
for k = 1:nPersistent
    if min(Trajectories(:,k)) < global_mean_F && max(Trajectories(:,k)) > global_mean_F
        crossesMean(k) = true;
    end
end

crosserIndices = find(crossesMean);
fprintf('Found %d contacts that cross the mean force.\n', length(crosserIndices));



% Randomly select up to 10 of these crossing trajectories
nToPlot = min(10, length(crosserIndices));
if nToPlot == 0
    error('No trajectories crossed the mean force. Try increasing the window size.');
end

% Use randperm to randomly select unique indices
rng(42); % Set seed for reproducible random selection
random_selection = randperm(length(crosserIndices), nToPlot);
selectedIndices = crosserIndices(random_selection);






%% ============================================================
% 4. Plotting Trajectories
% =============================================================
figure('Name', 'Stochastic Contact Trajectories', 'Position', [100 100 1000 500], 'Color', 'w');
hold on;

% 1. Find trajectories that start HIGH and drop LOW
high_to_low_idx = [];
for k = 1:size(Trajectories, 2)
    if max(Trajectories(:, k)) > 15 && min(Trajectories(:, k)) < global_mean_F
        high_to_low_idx = [high_to_low_idx, k];
    end
end

rng(123); % Reproducible seed
if ~isempty(high_to_low_idx)
    num_to_add = min(2, length(high_to_low_idx));
    high_selected = high_to_low_idx(randperm(length(high_to_low_idx), num_to_add));
else
    [~, max_idx] = max(max(Trajectories, [], 1));
    high_selected = max_idx;
end

% 2. Find trajectories that start LOW (below mean) and end HIGH
starts_low = Trajectories(1, :) < global_mean_F;
starts_low(high_selected) = false; 
candidate_low_to_high = find(starts_low);

[~, sort_end_idx] = sort(Trajectories(end, candidate_low_to_high), 'descend');
num_low_to_add = min(2, length(sort_end_idx));
low_to_high_selected = candidate_low_to_high(sort_end_idx(1:num_low_to_add));

% 3. Fill the remaining slots with random crossovers to make 7 total
nToPlot = 7;
n_remaining = nToPlot - length(high_selected) - length(low_to_high_selected);
available_crossers = setdiff(crosserIndices, [high_selected, low_to_high_selected]);

if length(available_crossers) >= n_remaining
    random_selection = available_crossers(randperm(length(available_crossers), n_remaining));
else
    random_selection = available_crossers;
end

% Combine all selected indices
selectedIndices = [high_selected(:); low_to_high_selected(:); random_selection(:)];
actual_nToPlot = length(selectedIndices);


colors = [0.121 0.466 0.705;  % Blue
          0.850 0.325 0.098;  % Orange
          0.172 0.627 0.172;  % Green
          0.839 0.152 0.156;  % Red
          0.580 0.403 0.741;  % Purple
          0.549 0.337 0.294;  % Brown
          0.890 0.466 0.760]; % Pink

legendStrings = cell(actual_nToPlot, 1);

% 4. Plot Trajectories
for k = 1:actual_nToPlot
    currentPairID = persistentPairs(selectedIndices(k));
    id_low  = floor(currentPairID / 1e6);
    id_high = rem(currentPairID, 1e6);
    
    % LaTeX formatted legend string
    legendStrings{k} = sprintf('Particle \\(%d\\) - \\(%d\\)', id_low, id_high);
    
    plot(time_vec, Trajectories(:, selectedIndices(k)), ...
        'Color', colors(k,:), 'LineWidth', 2.0, ...
        'DisplayName', legendStrings{k});
end

% Plot the horizontal mean force line
yline(global_mean_F, 'k--', 'LineWidth', 2.5, 'DisplayName', 'Global Mean \\(\langle f \rangle\\)');

 % Add the vertical dotted lines  
xline(2.0, ':', 'Color', [0.2 0.2 0.2], 'LineWidth', 3.0, 'HandleVisibility', 'off');
xline(4.0, ':', 'Color', [0.2 0.2 0.2], 'LineWidth', 3.0, 'HandleVisibility', 'off');
xline(6.0, ':', 'Color', [0.2 0.2 0.2], 'LineWidth', 3.0, 'HandleVisibility', 'off');

% Add text labels 
ylimits = ylim;
text(2.1, ylimits(2)*0.92, '\\(t=2\\) s', 'FontSize', 14, 'Interpreter', 'latex', ...
    'FontWeight', 'bold', 'BackgroundColor', 'w', 'Margin', 1);
text(4.1, ylimits(2)*0.92, '\\(t=4\\) s', 'FontSize', 14, 'Interpreter', 'latex', ...
    'FontWeight', 'bold', 'BackgroundColor', 'w', 'Margin', 1);
text(6.1, ylimits(2)*0.92, '\\(t=6\\) s', 'FontSize', 14, 'Interpreter', 'latex', ...
    'FontWeight', 'bold', 'BackgroundColor', 'w', 'Margin', 1);


set(gca, 'FontName', 'Times New Roman', ...
         'FontSize', 30, ...
         'LineWidth', 1.5, ...
         'TickDir', 'in', ...
         'Box', 'on', ...
         'XMinorTick', 'on', ...
         'YMinorTick', 'on', ...
         'TickLength', [0.015 0.015]);
     
grid on;
set(gca, 'GridLineStyle', ':', 'GridAlpha', 0.5);

% Set labels with LaTeX interpreter
xlabel('Time \\(t\\) (s)', 'Interpreter', 'latex', 'FontSize', 30, 'FontWeight', 'bold');
ylabel('\\(f\\)', 'Interpreter', 'latex', 'FontSize', 30, 'FontWeight', 'bold');

hold off;


%% ============================================================
% 4. Plotting Trajectories (High-to-Low, Low-to-High, and Random)
% =============================================================
figure('Name', 'Stochastic Contact Trajectories', 'Position', [100 100 1000 500], 'Color', 'w');
hold on;

% 1. Find trajectories 
high_to_low_idx = [];
for k = 1:size(Trajectories, 2)
    if max(Trajectories(:, k)) > 15 && min(Trajectories(:, k)) < global_mean_F
        high_to_low_idx = [high_to_low_idx, k];
    end
end

rng(123); % Reproducible seed
if ~isempty(high_to_low_idx)
    num_to_add = min(2, length(high_to_low_idx));
    high_selected = high_to_low_idx(randperm(length(high_to_low_idx), num_to_add));
else
    [~, max_idx] = max(max(Trajectories, [], 1));
    high_selected = max_idx;
end
fprintf('Added %d high-to-low trajectories.\n', length(high_selected));

% 2. Find trajectories that start LOW (below mean) and end HIGH
starts_low = Trajectories(1, :) < global_mean_F;
% Make sure we don't double-pick the ones from the high-to-low group
starts_low(high_selected) = false; 
candidate_low_to_high = find(starts_low);

% Sort these candidates by their final force value (descending)
[~, sort_end_idx] = sort(Trajectories(end, candidate_low_to_high), 'descend');
num_low_to_add = min(2, length(sort_end_idx));
low_to_high_selected = candidate_low_to_high(sort_end_idx(1:num_low_to_add));
fprintf('Added %d low-to-high trajectories.\n', length(low_to_high_selected));

% 3. Fill the remaining slots with random crossers to make 7 total
nToPlot = 7;
n_remaining = nToPlot - length(high_selected) - length(low_to_high_selected);

% Remove already selected ones from the pool of random crossovers
available_crossers = setdiff(crosserIndices, [high_selected, low_to_high_selected]);

if length(available_crossers) >= n_remaining
    random_selection = available_crossers(randperm(length(available_crossers), n_remaining));
else
    random_selection = available_crossers;
end

% --- Combine all selected indices into a column vector ---
selectedIndices = [high_selected(:); low_to_high_selected(:); random_selection(:)];
actual_nToPlot = length(selectedIndices);


colors = [0.121 0.466 0.705;  % Blue
          0.850 0.325 0.098;  % Orange
          0.172 0.627 0.172;  % Green
          0.839 0.152 0.156;  % Red
          0.580 0.403 0.741;  % Purple
          0.549 0.337 0.294;  % Brown
          0.890 0.466 0.760]; % Pink
if actual_nToPlot > 7, colors = lines(actual_nToPlot); end

legendStrings = cell(actual_nToPlot, 1);

for k = 1:actual_nToPlot
    currentPairID = persistentPairs(selectedIndices(k));
    id_low  = floor(currentPairID / 1e6);
    id_high = rem(currentPairID, 1e6);
    
    % LaTeX formatted legend string
    legendStrings{k} = sprintf('Particle \\(%d\\) - \\(%d\\)', id_low, id_high);
    
    plot(time_vec, Trajectories(:, selectedIndices(k)), ...
        'Color', colors(k,:), 'LineWidth', 1.5, ...
        'DisplayName', legendStrings{k});
end

% Plot the horizontal mean force line
yline(global_mean_F, 'k--', 'LineWidth', 2.5, 'DisplayName', 'Global Mean \(\langle f \rangle\)');

% Add the vertical dotted lines at 2s, 4s, 6s
xline(2.0, ':', 'Color', [0.2 0.2 0.2], 'LineWidth', 3.0, 'HandleVisibility', 'off');
xline(4.0, ':', 'Color', [0.2 0.2 0.2], 'LineWidth', 3.0, 'HandleVisibility', 'off');
xline(6.0, ':', 'Color', [0.2 0.2 0.2], 'LineWidth', 3.0, 'HandleVisibility', 'off');

% Add text labels for time slices (No units)
ylimits = ylim;
text(2.1, ylimits(2)*0.92, '\(t=2\)', 'FontSize', 20, 'Interpreter', 'latex', 'FontWeight', 'bold', 'BackgroundColor', 'w', 'Margin', 1);
text(4.1, ylimits(2)*0.92, '\(t=4\)', 'FontSize', 20, 'Interpreter', 'latex', 'FontWeight', 'bold', 'BackgroundColor', 'w', 'Margin', 1);
text(6.1, ylimits(2)*0.92, '\(t=6\)', 'FontSize', 20, 'Interpreter', 'latex', 'FontWeight', 'bold', 'BackgroundColor', 'w', 'Margin', 1);

% Set axes properties
set(gca, 'FontName', 'Times New Roman', ...
         'FontSize', 14, ...
         'LineWidth', 1.5, ...
         'TickDir', 'in', ...
         'Box', 'on', ...
         'XMinorTick', 'on', ...
         'YMinorTick', 'on', ...
         'TickLength', [0.015 0.015]);
     
grid on;
set(gca, 'GridLineStyle', ':', 'GridAlpha', 0.5);

% Set labels with LaTeX interpreter  
xlabel('Time \(t\)', 'Interpreter', 'latex', 'FontSize', 30, 'FontWeight', 'bold');
ylabel('Normal Force Magnitude \(f\)', 'Interpreter', 'latex', 'FontSize', 30, 'FontWeight', 'bold');

% Add (a) to the lower left corner
text(0.04, 0.08, '(a)', 'Units', 'normalized', ...
    'FontSize', 22, 'FontWeight', 'bold', 'Interpreter', 'latex');

hold off;



%% ============================================================
% 6. Instantaneous PDFs at 2s, 4s, and 6s 
% =============================================================
figure('Name', 'Instantaneous PDFs at Specific Times', 'Position', [100 100 800 550], 'Color', 'w');
hold on;

% Calculate the corresponding frames for 2s, 4s, 6s
frames_to_plot = [round(2/dt)+1, round(4/dt)+1, round(6/dt)+1];
times_to_plot = [2, 4, 6];


colors = {[0.121 0.466 0.705], ...  % Blue (for 2s)
          [0.850 0.325 0.098], ...  % Orange/Red (for 4s)
          [0.172 0.627 0.172]};     % Green (for 6s)

for i = 1:length(frames_to_plot)
    f_idx = frames_to_plot(i);
    F_single = F_mag_all{f_idx};
    
    % Plot the single frame as a stair-step line
    histogram(F_single, 80, 'Normalization', 'pdf', ...
        'DisplayStyle', 'stairs', 'EdgeColor', colors{i}, 'LineWidth', 2.5, ...
        'DisplayName', sprintf('\\(t = %d\\)', times_to_plot(i))); % <-- CHANGED HERE
end

 

% Set to logarithmic Y-axis  
set(gca, 'YScale', 'log');

% Set axes properties
set(gca, 'FontName', 'Times New Roman', ...
         'FontSize', 20, ...
         'LineWidth', 1.5, ...
         'TickDir', 'in', ...
         'Box', 'on', ...
         'XMinorTick', 'on', ...
         'YMinorTick', 'on', ...
         'TickLength', [0.015 0.015]);
     
grid on;
set(gca, 'GridLineStyle', ':', 'GridAlpha', 0.6);

% Set labels with LaTeX interpreter
xlabel('\(f\)', 'Interpreter', 'latex', 'FontSize', 24, 'FontWeight', 'bold');
ylabel('\(P(f)\)', 'Interpreter', 'latex', 'FontSize', 24, 'FontWeight', 'bold');
%title('Instantaneous PDFs at Different Times', 'Interpreter', 'latex', 'FontSize', 18, 'FontWeight', 'bold');

% Add (b) to the lower left corner
text(0.04, 0.08, '(b)', 'Units', 'normalized', ...
    'FontSize', 22, 'FontWeight', 'bold', 'Interpreter', 'latex');


% Legend formatting
legend('Location', 'northwest', 'Interpreter', 'latex', 'FontSize', 13, 'Box', 'on', 'EdgeColor', 'none');

hold off;




%% ============================================================
% 7. Kramers-Moyal Coefficients across Multiple Lag Times
% =============================================================
fprintf('\nCalculating K1 and K2 for multiple lags...\n');

% 1. Define the lag times in frames (since dt = 0.005)
% Corresponding to: 0.005, 0.015, 0.040, 0.075, 0.150, 0.250, 0.400, 1.000 s
lag_steps = [1, 3, 8, 15, 30, 50, 80, 200];
nLags = length(lag_steps);

% 2. Define common bin edges (using 20 equal-count bins as in the report)
% We use a subsample of frames to find the edges quickly
subsample_frames = 1:20:nFramesToLoad;
pooled_F = vertcat(F_mag_all{subsample_frames});
edges = prctile(pooled_F, linspace(0, 100, 21));
binCenter = 0.5 * (edges(1:end-1) + edges(2:end))';
nBins = length(binCenter);

% 3. Preallocate arrays
K1_all = NaN(nBins, nLags);
K2_all = NaN(nBins, nLags);

% 4. Loop over the lags
for iLag = 1:nLags
    lag = lag_steps(iLag);
    actual_lag_time = lag * dt;
    fprintf('Processing lag = %d frames (Dt = %.3f s)...\n', lag, actual_lag_time);
    
    % Accumulators for the sums
    sum_dF   = zeros(nBins, 1);
    sum_dF2  = zeros(nBins, 1);
    counts   = zeros(nBins, 1);
    
    % Loop through frames
    for i = 1:(nFramesToLoad - lag)
        % Match contacts between frame i and i+lag
        [~, idx1, idx2] = intersect(PairID_all{i}, PairID_all{i+lag});
        
        if isempty(idx1), continue; end
        
        % Cast to double
        F_now  = double(F_mag_all{i}(idx1));
        F_next = double(F_mag_all{i+lag}(idx2));
        
        dF = F_next - F_now;
        
        % Bin the current force and accumulate
        bin_idx = discretize(F_now, edges);
        
        % Remove any NaNs from discretize
        valid = ~isnan(bin_idx);
        bin_idx = bin_idx(valid);
        dF = dF(valid);
        
        % Accumulate sums
        sum_dF  = sum_dF  + accumarray(bin_idx, dF, [nBins, 1], @sum, 0);
        sum_dF2 = sum_dF2 + accumarray(bin_idx, dF.^2, [nBins, 1], @sum, 0);
        counts  = counts  + accumarray(bin_idx, 1, [nBins, 1], @sum, 0);
    end
    
    % Calculate K1 and K2 (avoiding division by zero)
    valid_bins = counts >= 20;
    K1_all(valid_bins, iLag) = (sum_dF(valid_bins) ./ counts(valid_bins)) / dt;
    K2_all(valid_bins, iLag) = (sum_dF2(valid_bins) ./ counts(valid_bins)) / dt;
end

%% ============================================================
% 7.5 Find and Print Zero Crossings of the Drift (K1)
% =============================================================
fprintf('\n============================================\n');
fprintf('ZERO-CROSSING OF DRIFT K1 (Positive to Negative)\n');
fprintf('============================================\n');

for iLag = 1:nLags
    k1_curve = K1_all(:, iLag);
    
    % Find indices where K1 changes from positive to negative
    cross_idx = find(k1_curve(1:end-1) > 0 & k1_curve(2:end) <= 0, 1);
    
    if isempty(cross_idx)
        % Fallback: just find any sign change if the above fails
        cross_idx = find(sign(k1_curve(1:end-1)) ~= sign(k1_curve(2:end)), 1);
    end
    
    if ~isempty(cross_idx)
        % Linear interpolation to find the exact crossing point
        f1 = binCenter(cross_idx);
        f2 = binCenter(cross_idx+1);
        k1_1 = k1_curve(cross_idx);
        k1_2 = k1_curve(cross_idx+1);
        
        f_zero = f1 - k1_1 * (f2 - f1) / (k1_2 - k1_1);
        
        fprintf('Lag Dt = %6.3f s : Zero-crossing at f = %6.3f\n', lag_steps(iLag)*dt, f_zero);
    else
        fprintf('Lag Dt = %6.3f s : No zero-crossing found (K1 may not cross zero)\n', lag_steps(iLag)*dt);
    end
end
fprintf('============================================\n\n');

%% ============================================================
% 8. Plotting K1 and K2 
% =============================================================
figure('Name', 'Kramers-Moyal Coefficients', 'Position', [100 100 1100 450], 'Color', 'w');

colors = lines(nLags);

% --- Plot Drift (K1) ---
subplot(1,2,1);
hold on;
for iLag = 1:nLags
    plot(binCenter, K1_all(:,iLag), 'o-', 'Color', colors(iLag,:), ...
        'LineWidth', 2, 'MarkerSize', 5, 'MarkerFaceColor', 'w', ...
        'DisplayName', sprintf('\\(\\Delta t = %.3f\\) s', lag_steps(iLag)*dt));
end
yline(0, 'k--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
xlabel('$f$', 'Interpreter', 'latex', 'FontSize', 100);
ylabel('$D^{(1)}(f)$', 'Interpreter', 'latex', 'FontSize', 100);
% title('Drift Coefficient', 'Interpreter', 'latex', 'FontSize', 18);
legend('Location', 'northwest', 'Interpreter', 'latex', 'FontSize', 20, 'NumColumns', 2);
grid on; box on;
% Add (a) to the bottom-left corner
text(0.04, 0.08, '(a)', 'Units', 'normalized', ...
    'FontSize', 20, 'FontWeight', 'bold', 'Interpreter', 'latex');
set(gca, 'FontName', 'Times New Roman', 'FontSize', 24, 'LineWidth', 1.5, 'TickDir', 'in');



% --- Plot Diffusion (K2) ---
subplot(1,2,2);
hold on;
for iLag = 1:nLags
    plot(binCenter, K2_all(:,iLag), 's-', 'Color', colors(iLag,:), ...
        'LineWidth', 2, 'MarkerSize', 5, 'MarkerFaceColor', 'w', ...
        'DisplayName', sprintf('\\(\\Delta t = %.3f\\) s', lag_steps(iLag)*dt));
end
xlabel('$f$', 'Interpreter', 'latex', 'FontSize', 100);
ylabel('$D^{(2)}(f)$', 'Interpreter', 'latex', 'FontSize', 100);

grid on; box on;
% Add (a) to the bottom-left corner
text(0.04, 0.08, '(b)', 'Units', 'normalized', ...
    'FontSize', 20, 'FontWeight', 'bold', 'Interpreter', 'latex');
set(gca, 'FontName', 'Times New Roman', 'FontSize', 24, 'LineWidth', 1.5, 'TickDir', 'in');




%% ============================================================
% 8. Plotting K1 and K2 
% =============================================================
figure('Name', 'Kramers-Moyal Coefficients', 'Position', [100 100 1200 550], 'Color', 'w');

colors = lines(nLags);

% Preallocate an array to store the plot handles for the legend
hLines = gobjects(nLags, 1);

% --- Plot Drift (K1) ---
ax1 = subplot(1,2,1);
hold on;
for iLag = 1:nLags
    % Store the handle (hLines(iLag))
    hLines(iLag) = plot(binCenter, K1_all(:,iLag), 'o-', 'Color', colors(iLag,:), ...
        'LineWidth', 2, 'MarkerSize', 5, 'MarkerFaceColor', 'w');
end
yline(0, 'k--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
xlabel('$f$', 'Interpreter', 'latex', 'FontSize', 30); % Reduced from 100
ylabel('$D^{(1)}(f)$', 'Interpreter', 'latex', 'FontSize', 30);
grid on; box on;
text(0.04, 0.08, '(a)', 'Units', 'normalized', 'FontSize', 20, 'FontWeight', 'bold', 'Interpreter', 'latex');
set(gca, 'FontName', 'Times New Roman', 'FontSize', 24, 'LineWidth', 1.5, 'TickDir', 'in');


% --- Plot Diffusion (K2) ---
ax2 = subplot(1,2,2);
hold on;
for iLag = 1:nLags
    plot(binCenter, K2_all(:,iLag), 's-', 'Color', colors(iLag,:), ...
        'LineWidth', 2, 'MarkerSize', 5, 'MarkerFaceColor', 'w');
end
xlabel('$f$', 'Interpreter', 'latex', 'FontSize', 30);
ylabel('$D^{(2)}(f)$', 'Interpreter', 'latex', 'FontSize', 30);
grid on; box on;
text(0.04, 0.08, '(b)', 'Units', 'normalized', 'FontSize', 20, 'FontWeight', 'bold', 'Interpreter', 'latex');
set(gca, 'FontName', 'Times New Roman', 'FontSize', 24, 'LineWidth', 1.5, 'TickDir', 'in');


 
% 1. Create the legend labels
legendLabels = cell(nLags, 1);
for iLag = 1:nLags
    legendLabels{iLag} = sprintf('$\\Delta t = %.3f$', lag_steps(iLag)*dt);
end
 
ax1.Position = [0.10 0.35 0.32 0.55]; 
ax2.Position = [0.58 0.35 0.32 0.55];  

 
axLeg = axes('Position', [0 0.02 1 0.1], 'Visible', 'off'); 
hold(axLeg, 'on');

 
lgd = legend(axLeg, hLines, legendLabels, ...
    'Orientation', 'horizontal', ...
    'Interpreter', 'latex', ...
    'FontSize', 26, ... 
    'NumColumns', 4, ...
    'Box', 'off');

 
lgd.Position(1) = 0.5 - lgd.Position(3)/2; 
lgd.Position(2) = 0.08; 




%% ============================================================
% 12. COMPLETE ANALYSIS: K1, K2 vs Lag Time & Local Exponents
% =============================================================
fprintf('\n============================================\n');
fprintf('COMPUTING K1, K2 vs LAG TIME (CORRECTED)\n');
fprintf('============================================\n');

% 1. Define lag times in frames (dt = 0.005 s)
lag_steps = [1, 3, 8, 15, 30, 50, 80, 200];
nLags = length(lag_steps);
dt = 0.005;
lag_times = lag_steps * dt; % Actual lag times

% 2. Define bin edges (from the measured PDF)
subsample_frames = 1:20:nFramesToLoad;
pooled_F = vertcat(F_mag_all{subsample_frames});
edges = prctile(pooled_F, linspace(0, 100, 21));
binCenter = 0.5 * (edges(1:end-1) + edges(2:end))';
nBins = length(binCenter);

% 3. Preallocate arrays
K1_all = NaN(nBins, nLags);
K2_all = NaN(nBins, nLags);

% 4. Calculate K1 and K2 for all lags
for iLag = 1:nLags
    lag = lag_steps(iLag);
    actual_lag_time = lag * dt; 
    
    sum_dF   = zeros(nBins, 1);
    sum_dF2  = zeros(nBins, 1);
    counts   = zeros(nBins, 1);
    
    for i = 1:(nFramesToLoad - lag)
        [~, idx1, idx2] = intersect(PairID_all{i}, PairID_all{i+lag});
        if isempty(idx1), continue; end
        
        F_now  = double(F_mag_all{i}(idx1));
        F_next = double(F_mag_all{i+lag}(idx2));
        dF = F_next - F_now;
        
        bin_idx = discretize(F_now, edges);
        valid = ~isnan(bin_idx);
        bin_idx = bin_idx(valid);
        dF = dF(valid);
        
        sum_dF  = sum_dF  + accumarray(bin_idx, dF, [nBins, 1], @sum, 0);
        sum_dF2 = sum_dF2 + accumarray(bin_idx, dF.^2, [nBins, 1], @sum, 0);
        counts  = counts  + accumarray(bin_idx, 1, [nBins, 1], @sum, 0);
    end
    
    valid_bins = counts >= 20;
    K1_all(valid_bins, iLag) = (sum_dF(valid_bins) ./ counts(valid_bins)) / actual_lag_time;
    K2_all(valid_bins, iLag) = (sum_dF2(valid_bins) ./ counts(valid_bins)) / actual_lag_time;
end

% 5. Extract data at fixed force f = 3.9
target_force = 3.9;
[~, idx_f] = min(abs(binCenter - target_force));
actual_force = binCenter(idx_f);
k1_vals = K1_all(idx_f, :);
k2_vals = K2_all(idx_f, :);
k1_mag  = abs(k1_vals); 

% 6. Calculate Local Exponents
alpha_k1 = diff(log(k1_mag)) ./ diff(log(lag_times));
alpha_k2 = diff(log(k2_vals)) ./ diff(log(lag_times));
lag_mid  = sqrt(lag_times(1:end-1) .* lag_times(2:end)); 

% 7. Print Results to Console
T_vib = 0.1114;  
fprintf('\nCoefficients at f = %.2f\n', actual_force);
fprintf('Lag | K1_mag | K2    | alpha_K1 | alpha_K2\n');
fprintf('------------------------------------------------\n');
for i = 1:length(lag_times)
    if i < length(lag_times)
        fprintf('%7.4f | %6.3f | %5.3f | %+8.3f | %+8.3f\n', ...
            lag_times(i), k1_mag(i), k2_vals(i), alpha_k1(i), alpha_k2(i));
    else
        fprintf('%7.4f | %6.3f | %5.3f |    ---   |    ---\n', ...
            lag_times(i), k1_mag(i), k2_vals(i));
    end
end
fprintf('------------------------------------------------\n');

% 8. Plotting 
figure('Name', 'Coefficients & Local Exponents', 'Position', [100 100 1200 450], 'Color', 'w');

% --- Subplot 1: Drift Magnitude |K1| ---
subplot(1,2,1);
hold on;
 
plot(lag_times, k1_mag, 'bo-', 'LineWidth', 2, 'MarkerSize', 8, ...
    'MarkerFaceColor', 'w', 'DisplayName', '$|D^{(1)}|$');
xline(T_vib, 'k--', 'LineWidth', 1.5, 'DisplayName', '$T_{\mathrm{vib}}$');
set(gca, 'XScale', 'log', 'YScale', 'log');

 xlabel('$\Delta t$', 'Interpreter', 'latex', 'FontSize', 100);
ylabel('$|D^{(1)}(f)|$', 'Interpreter', 'latex', 'FontSize', 100);
legend('Location', 'northwest', 'Interpreter', 'latex', 'FontSize', 20);
grid on; box on;
% Add (a) to the bottom-left corner
text(0.04, 0.08, '(a)', 'Units', 'normalized', ...
    'FontSize', 20, 'FontWeight', 'bold', 'Interpreter', 'latex');

set(gca, 'FontName', 'Times New Roman', 'FontSize', 24, 'LineWidth', 1.5, 'TickDir', 'in');


% --- Subplot 2: Diffusion K2 ---
subplot(1,2,2);
hold on;
 
plot(lag_times, k2_vals, 'rs-', 'LineWidth', 2, 'MarkerSize', 8, ...
    'MarkerFaceColor', 'w', 'DisplayName', '$D^{(2)}$');
xline(T_vib, 'k--', 'LineWidth', 1.5, 'DisplayName', '$T_{\mathrm{vib}}$');
set(gca, 'XScale', 'log', 'YScale', 'log');

xlabel('$\Delta t$', 'Interpreter', 'latex', 'FontSize', 100);
ylabel('$D^{(2)}(f)$', 'Interpreter', 'latex', 'FontSize', 100);
legend('Location', 'northwest', 'Interpreter', 'latex', 'FontSize', 20);
grid on; box on;
% Add (a) to the bottom-left corner
text(0.04, 0.08, '(b)', 'Units', 'normalized', ...
    'FontSize', 20, 'FontWeight', 'bold', 'Interpreter', 'latex');

set(gca, 'FontName', 'Times New Roman', 'FontSize', 24, 'LineWidth', 1.5, 'TickDir', 'in');





%% ============================================================
% 13. Kurtosis
% =============================================================
fprintf('\nCalculating Higher-Order Dimensionless Ratios...\n');

% 1. Preallocate arrays for raw moments and dimensionless ratios
M2_all = NaN(nBins, nLags);
M3_all = NaN(nBins, nLags);
M4_all = NaN(nBins, nLags);

R3_all = NaN(nBins, nLags);
R4_all = NaN(nBins, nLags);

% 2. Loop over lags to calculate raw moments
for iLag = 1:nLags
    lag = lag_steps(iLag);
    
    sum_dF2  = zeros(nBins, 1);
    sum_dF3  = zeros(nBins, 1);
    sum_dF4  = zeros(nBins, 1);
    counts   = zeros(nBins, 1);
    
    for i = 1:(nFramesToLoad - lag)
        [~, idx1, idx2] = intersect(PairID_all{i}, PairID_all{i+lag});
        if isempty(idx1), continue; end
        
        F_now  = double(F_mag_all{i}(idx1));
        F_next = double(F_mag_all{i+lag}(idx2));
        dF = F_next - F_now;
        
        bin_idx = discretize(F_now, edges);
        valid = ~isnan(bin_idx);
        bin_idx = bin_idx(valid);
        dF = dF(valid);
        
        sum_dF2 = sum_dF2 + accumarray(bin_idx, dF.^2, [nBins, 1], @sum, 0);
        sum_dF3 = sum_dF3 + accumarray(bin_idx, dF.^3, [nBins, 1], @sum, 0);
        sum_dF4 = sum_dF4 + accumarray(bin_idx, dF.^4, [nBins, 1], @sum, 0);
        counts  = counts  + accumarray(bin_idx, 1, [nBins, 1], @sum, 0);
    end
    
    valid_bins = counts >= 20;
    
    % Calculate raw moments (c2, c3, c4)
    M2_all(valid_bins, iLag) = sum_dF2(valid_bins) ./ counts(valid_bins);
    M3_all(valid_bins, iLag) = sum_dF3(valid_bins) ./ counts(valid_bins);
    M4_all(valid_bins, iLag) = sum_dF4(valid_bins) ./ counts(valid_bins);
    
    % Calculate dimensionless ratios
    R3_all(valid_bins, iLag) = M3_all(valid_bins, iLag) ./ (M2_all(valid_bins, iLag).^1.5);
    R4_all(valid_bins, iLag) = M4_all(valid_bins, iLag) ./ (M2_all(valid_bins, iLag).^2);
end

% 3. Extract data at fixed force f = 3.72
target_force = 3.9;
[~, idx_f] = min(abs(binCenter - target_force));
actual_force = binCenter(idx_f);

r3_vals = R3_all(idx_f, :);
r4_vals = R4_all(idx_f, :);

% 4. Plotting Kurtosis  
figure('Name', 'Kurtosis', 'Position', [150 150 600 500], 'Color', 'w');
hold on;

% Plot Kurtosis
plot(lag_times, r4_vals, 'rs-', 'LineWidth', 2, 'MarkerSize', 8, ...
    'MarkerFaceColor', 'w', 'DisplayName', 'Kurtosis');
yline(3, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Gaussian');
xline(T_vib, 'm--', 'LineWidth', 1.5, 'DisplayName', '$T_{\mathrm{vib}}$');
set(gca, 'XScale', 'log'); 

xlabel('$\Delta t$', 'Interpreter', 'latex', 'FontSize', 30);
ylabel('$c_4 / (c_2)^2$', 'Interpreter', 'latex', 'FontSize', 30);
% title(sprintf('Kurtosis at $f \\approx %.1f$', actual_force), 'Interpreter', 'latex', 'FontSize', 18);

% Legend and axes formatting
legend('Location', 'northeast', 'Interpreter', 'latex', 'FontSize', 20);
grid on; box on;
set(gca, 'FontName', 'Times New Roman', 'FontSize', 22, 'LineWidth', 1.5, 'TickDir', 'in');


hold off;


%% ============================================================
% 14. FOKKER-PLANCK RECONSTRUCTION & METRICS FOR ALL LAGS
% =============================================================
fprintf('\n============================================\n');
fprintf('FOKKER-PLANCK RECONSTRUCTION & OVERLAP\n');
fprintf('============================================\n');

% 1. Calculate the measured PDF  
F_all = double(vertcat(F_mag_all{:}));
edges_meas = linspace(0, 40, 120); 

% histcounts returns edges, so we calculate centers manually
[counts_meas, edges_out] = histcounts(F_all, edges_meas, 'Normalization', 'pdf');
centers_meas = 0.5 * (edges_out(1:end-1) + edges_out(2:end));
bin_width = edges_out(2) - edges_out(1);

% Preallocate arrays for the scores
overlap_scores = zeros(nLags, 1);
L1_errors = zeros(nLags, 1);
rms_log_errors = zeros(nLags, 1);

figure('Name', 'FP Reconstruction Across Lags', 'Position', [50 50 1400 700], 'Color', 'w');

for iLag = 1:nLags
    subplot(2, 4, iLag);
    
    % --- 1. Extract Data for this Lag ---
    valid = ~isnan(K1_all(:, iLag)) & ~isnan(K2_all(:, iLag)) & K2_all(:, iLag) > 0;
    
    f_data = double(binCenter(valid));
    k1_data = double(K1_all(valid, iLag));
    k2_data = double(K2_all(valid, iLag));
    
    % --- 2. Interpolate with Smoothing Splines ---
    f_fine = linspace(0.01, max(f_data), 1000)';
    
    % Fit K2 on a log scale to guarantee positivity and smoothness
    fit_k2 = fit(f_data, log(k2_data), 'smoothingspline', 'SmoothingParam', 0.99);
    k2_fine = exp(fit_k2(f_fine));
    
    % Fit K1
    fit_k1 = fit(f_data, k1_data, 'smoothingspline', 'SmoothingParam', 0.99);
    k1_fine = fit_k1(f_fine);
    
    % --- 3. Calculate Effective Drift ---
    dk2 = gradient(k2_fine, f_fine);
    k1_eff = 2 * k1_fine - dk2;
    
    % --- 4. Find the Peak (Zero-crossing of effective drift) ---
    idx_cross = find(k1_eff(1:end-1) > 0 & k1_eff(2:end) <= 0, 1);
    if isempty(idx_cross)
        [~, idx_cross] = min(abs(k1_eff)); % Fallback
    end
    f_peak = double(f_fine(idx_cross));
    
    % --- 5. Solve the ODE with Runge-Kutta (ode45) ---
    odefun = @(f, P) double(interp1(f_fine, k1_eff ./ k2_fine, f, 'pchip')) * P;
    opts = odeset('RelTol', 1e-5, 'AbsTol', 1e-8);
    
    [f_right, P_right] = ode45(odefun, [f_peak, f_fine(end)], 1, opts);
    [f_left,  P_left]  = ode45(odefun, [f_peak, f_fine(1)],   1, opts);
    
    % Combine and Normalize
    f_comb = [flipud(f_left); f_right(2:end)];
    P_comb = [flipud(P_left); P_right(2:end)];
    P_comb = P_comb / trapz(f_comb, P_comb);
    
    % --- 6. Plot Comparison (Log Y-Scale) ---
    hold on;
    % Measured PDF (grey bars)
    bar(centers_meas, counts_meas, 1, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'none', 'DisplayName', 'Measured');
    % Reconstructed PDF (red line)
    plot(f_comb, P_comb, 'r-', 'LineWidth', 2.5, 'DisplayName', 'Reconstructed');
    
    % Set Logarithmic Y-axis 
    set(gca, 'YScale', 'log');
    xlim([0, 20]); 
    ylim([1e-5, 1]); 
    title(sprintf('\\(\\Delta t = %.3f\\) s', lag_steps(iLag)*dt), 'Interpreter', 'latex', 'FontSize', 14);
    grid on; box on;
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 12, 'LineWidth', 1.2);
    
    % --- 7. Quantify Agreement ---
    P_recon_interp = interp1(f_comb, P_comb, centers_meas, 'pchip', 0);
    
    % L1 Error
    L1_err = sum(abs(counts_meas - P_recon_interp)) * bin_width;
    L1_errors(iLag) = L1_err;
    
    % Overlap Integral
    overlap = sum(min(counts_meas, P_recon_interp)) * bin_width;
    overlap_scores(iLag) = overlap;
    
    % --- RMS Log Error ---
    % Only compare bins where both are > 0 and f < 20
    valid_metric = (counts_meas > 0) & (P_recon_interp > 0) & (centers_meas <= 20);
    if sum(valid_metric) > 0
        log_diff = log10(P_recon_interp(valid_metric)) - log10(counts_meas(valid_metric));
        rms_log = sqrt(mean(log_diff.^2));
    else
        rms_log = NaN;
    end
    rms_log_errors(iLag) = rms_log;
    
    % Print score on the subplot
    text(8, 0.1, sprintf('RMS Log: %.3f', rms_log), 'FontSize', 12, 'FontWeight', 'bold');
    
    if iLag == 1
        legend('Location', 'northeast');
    end
    hold off;
end

sgtitle('Fokker-Planck Reconstruction for Different Lag Times', 'Interpreter', 'latex', 'FontSize', 18, 'FontWeight', 'bold');

%% ============================================================
% 15. Print Quantitative Summary
% =============================================================
fprintf('\nLag Time (s) |  Overlap |  L1 Error |  RMS Log Error\n');
fprintf('-----------------------------------------------------\n');
for iLag = 1:nLags
    fprintf('  %8.3f s |  %.4f  |  %.4f   |  %.4f\n', ...
        lag_steps(iLag)*dt, overlap_scores(iLag), L1_errors(iLag), rms_log_errors(iLag));
end
fprintf('=====================================================\n');





%% ============================================================
% 14. FOKKER-PLANCK RECONSTRUCTION & FULL-PDF METRICS
% =============================================================
fprintf('\n============================================\n');
fprintf('FOKKER-PLANCK RECONSTRUCTION & METRICS\n');
fprintf('============================================\n');

% 1. Calculate the measured PDF
F_all = double(vertcat(F_mag_all{:}));
edges_meas = linspace(0, 20, 100); 
[counts_meas, edges_out] = histcounts(F_all, edges_meas, 'Normalization', 'pdf');
centers_meas = 0.5 * (edges_out(1:end-1) + edges_out(2:end));
bin_width = edges_out(2) - edges_out(1);

overlap_scores = zeros(nLags, 1);
L1_errors = zeros(nLags, 1);
KL_divs = zeros(nLags, 1);

figure('Name', 'FP Reconstruction', 'Position', [50 50 1400 700], 'Color', 'w');

for iLag = 1:nLags
   
    subplot(4, 4, iLag); % Top row: Linear
    
    % --- 1. Extract Data ---
    valid = ~isnan(K1_all(:, iLag)) & ~isnan(K2_all(:, iLag)) & K2_all(:, iLag) > 0;
    f_data = double(binCenter(valid));
    k1_data = double(K1_all(valid, iLag));
    k2_data = double(K2_all(valid, iLag));
    
    % --- 2. Interpolate ---
    f_fine = linspace(0.01, max(f_data), 1000)';
    fit_k2 = fit(f_data, log(k2_data), 'smoothingspline', 'SmoothingParam', 0.99);
    k2_fine = exp(fit_k2(f_fine));
    fit_k1 = fit(f_data, k1_data, 'smoothingspline', 'SmoothingParam', 0.99);
    k1_fine = fit_k1(f_fine);
    
    % --- 3. Effective Drift & Peak ---
    dk2 = gradient(k2_fine, f_fine);
    k1_eff = 2 * k1_fine - dk2;
    idx_cross = find(k1_eff(1:end-1) > 0 & k1_eff(2:end) <= 0, 1);
    if isempty(idx_cross), [~, idx_cross] = min(abs(k1_eff)); end
    f_peak = double(f_fine(idx_cross));
    
    % --- 4. Solve ODE ---
    odefun = @(f, P) double(interp1(f_fine, k1_eff ./ k2_fine, f, 'pchip')) * P;
    opts = odeset('RelTol', 1e-5, 'AbsTol', 1e-8);
    [f_right, P_right] = ode45(odefun, [f_peak, f_fine(end)], 1, opts);
    [f_left,  P_left]  = ode45(odefun, [f_peak, f_fine(1)],   1, opts);
    f_comb = [flipud(f_left); f_right(2:end)];
    P_comb = [flipud(P_left); P_right(2:end)];
    P_comb = P_comb / trapz(f_comb, P_comb);
    
    % --- 5. Plot (Linear) ---
    bar(centers_meas, counts_meas, 1, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'none');
    hold on;
    plot(f_comb, P_comb, 'r-', 'LineWidth', 2);
    xlim([0, 20]); ylim([0, max(counts_meas)*1.1]);
    title(sprintf('\\Delta t = %.3f s', lag_steps(iLag)*dt), 'Interpreter', 'latex');
    grid on; box on;
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 10, 'LineWidth', 1.2);
    
    % --- 6. Plot (Log Scale, bottom row) ---
    subplot(4, 4, iLag + 8); 
    bar(centers_meas, counts_meas, 1, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'none');
    hold on;
    plot(f_comb, P_comb, 'r-', 'LineWidth', 2);
    set(gca, 'YScale', 'log'); xlim([0, 20]); ylim([1e-5, 1]);
    grid on; box on;
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 10, 'LineWidth', 1.2);
    
    % --- 7. Calculate Metrics---
    P_recon_interp = interp1(f_comb, P_comb, centers_meas, 'pchip', 0);
    
    % 1. Overlap
    overlap = sum(min(counts_meas, P_recon_interp)) * bin_width;
    overlap_scores(iLag) = overlap;
    
    % 2. L1 Error (Total Variation)
    L1_err = sum(abs(counts_meas - P_recon_interp)) * bin_width;
    L1_errors(iLag) = L1_err;
    
    % 3. KL Divergence
    valid_kl = counts_meas > 0 & P_recon_interp > 0;  
    KL = sum(counts_meas(valid_kl) .* log10(counts_meas(valid_kl) ./ P_recon_interp(valid_kl))) * bin_width;
    KL_divs(iLag) = KL;
    
end

sgtitle('Fokker-Planck Reconstruction: Linear (Top) vs Log (Bottom)', 'Interpreter', 'latex', 'FontSize', 18, 'FontWeight', 'bold');

%% ============================================================
% 15. Print Quantitative Summary (Over Entire Domain)
% =============================================================
fprintf('\nLag Time (s) |  Overlap |  L1 Error |  KL Divergence\n');
fprintf('-----------------------------------------------------\n');
for iLag = 1:nLags
    fprintf('  %8.3f s |  %.4f  |  %.4f   |  %.4f\n', ...
        lag_steps(iLag)*dt, overlap_scores(iLag), L1_errors(iLag), KL_divs(iLag));
end
fprintf('=====================================================\n');







%% ============================================================
% 16. FINAL PDF RECONSTRUCTION COMPARISON (Selected Lags)
% =============================================================
fprintf('\nPlotting Final PDF Reconstruction Comparison...\n');

% 1. Define the specific lags to plot
% Indices correspond to: 1 (0.005s), 5 (0.150s), 8 (1.000s)
selected_lag_indices = [1, 5, 8]; 
lag_labels = {'$\Delta t = 0.005$', '$\Delta t = 0.150$', '$\Delta t = 1.000$'};
line_colors = {'#0072BD', '#D95319', '#7E2F8E'}; % Blue, Orange, Purple

% 2. Calculate the measured PDF (time-averaged)
F_all = double(vertcat(F_mag_all{:}));
edges_meas = linspace(0, 20, 100); % Focus up to f=20
[counts_meas, edges_out] = histcounts(F_all, edges_meas, 'Normalization', 'pdf');
centers_meas = 0.5 * (edges_out(1:end-1) + edges_out(2:end));

% Preallocate storage for the reconstructed curves
f_comb_all = cell(length(selected_lag_indices), 1);
P_comb_all = cell(length(selected_lag_indices), 1);

% 3. Reconstruct the PDFs for the selected lags
for k = 1:length(selected_lag_indices)
    iLag = selected_lag_indices(k);
    
    % Extract valid data
    valid = ~isnan(K1_all(:, iLag)) & ~isnan(K2_all(:, iLag)) & K2_all(:, iLag) > 0;
    f_data = double(binCenter(valid));
    k1_data = double(K1_all(valid, iLag));
    k2_data = double(K2_all(valid, iLag));
    
    % Interpolate with smoothing splines
    f_fine = linspace(0.01, max(f_data), 1000)';
    fit_k2 = fit(f_data, log(k2_data), 'smoothingspline', 'SmoothingParam', 0.99);
    k2_fine = exp(fit_k2(f_fine));
    fit_k1 = fit(f_data, k1_data, 'smoothingspline', 'SmoothingParam', 0.99);
    k1_fine = fit_k1(f_fine);
    
    % Effective Drift
    dk2 = gradient(k2_fine, f_fine);
    k1_eff = 2 * k1_fine - dk2;
    
    % Find Peak
    idx_cross = find(k1_eff(1:end-1) > 0 & k1_eff(2:end) <= 0, 1);
    if isempty(idx_cross), [~, idx_cross] = min(abs(k1_eff)); end
    f_peak = double(f_fine(idx_cross));
    
    % Solve ODE
    odefun = @(f, P) double(interp1(f_fine, k1_eff ./ k2_fine, f, 'pchip')) * P;
    opts = odeset('RelTol', 1e-5, 'AbsTol', 1e-8);
    [f_right, P_right] = ode45(odefun, [f_peak, f_fine(end)], 1, opts);
    [f_left,  P_left]  = ode45(odefun, [f_peak, f_fine(1)],   1, opts);
    
    % Combine and Normalize
    f_comb = [flipud(f_left); f_right(2:end)];
    P_comb = [flipud(P_left); P_right(2:end)];
    P_comb = P_comb / trapz(f_comb, P_comb);
    
    % Store for plotting
    f_comb_all{k} = f_comb;
    P_comb_all{k} = P_comb;
end

% --- Log Scale Plot  ---
figure('Name', 'Fokker-Planck Reconstruction', 'Position', [150 150 850 550], 'Color', 'w');
hold on;

% Measured PDF (grey bars)
bar(centers_meas, counts_meas, 1, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'none', 'DisplayName', 'Measured');

% Reconstructed PDFs (colored lines)
for k = 1:length(selected_lag_indices)
    plot(f_comb_all{k}, P_comb_all{k}, 'Color', line_colors{k}, ...
        'LineWidth', 2.5, 'DisplayName', lag_labels{k});
end

% Set Log Scale and limits
set(gca, 'YScale', 'log');
xlim([0, 20]);
ylim([1e-4, 1]); 

% Labels and formatting
xlabel('\(f\)', 'Interpreter', 'latex', 'FontSize', 100);
ylabel('\(P(f)\)', 'Interpreter', 'latex', 'FontSize', 100);
legend('Location', 'northeast', 'Interpreter', 'latex', 'FontSize', 20, 'Box', 'off');
grid on; box on;
set(gca, 'FontName', 'Times New Roman', 'FontSize', 24, 'LineWidth', 1.5, 'TickDir', 'in');

hold off;


%% ============================================================
% 17. QUANTIFYING THE TAIL DECAY RATE
% =============================================================
fprintf('\nQuantifying Tail Decay Rates...\n');

% Define the tail region for fitting 
tail_mask = (centers_meas >= 10) & (centers_meas <= 18) & (counts_meas > 0);

% 1. Measured Decay Rate
log_meas = log(counts_meas(tail_mask));
f_meas = centers_meas(tail_mask);
p_meas = polyfit(f_meas, log_meas, 1);
lambda_meas = -p_meas(1);
fprintf('Measured Tail Decay Rate (lambda): %.4f\n', lambda_meas);

% 2. Reconstructed Decay Rates
lambda_recon = zeros(length(selected_lag_indices), 1);
for k = 1:length(selected_lag_indices)
    f_rec = f_comb_all{k};
    P_rec = P_comb_all{k};
    
    % Find points in the tail region
    rec_mask = (f_rec >= 10) & (f_rec <= 18) & (P_rec > 0);
    log_rec = log(P_rec(rec_mask));
    f_rec_tail = f_rec(rec_mask);
    
    % Fit
    p_rec = polyfit(f_rec_tail, log_rec, 1);
    lambda_recon(k) = -p_rec(1);
    
    fprintf('Reconstructed (Dt = %.3f) Decay Rate: %.4f\n', lag_steps(selected_lag_indices(k))*dt, lambda_recon(k));
end

% 3. Plot the local decay rate in the tail
figure('Name', 'Tail Decay Rate', 'Position', [200 200 800 500], 'Color', 'w');
hold on;

% Measured decay slope
plot(f_meas, log_meas, 'ko', 'MarkerFaceColor', 'w', 'DisplayName', 'Measured Data');
plot(f_meas, polyval(p_meas, f_meas), 'k--', 'LineWidth', 2, 'DisplayName', sprintf('Measured Fit (\\lambda = %.2f)', lambda_meas));

% Reconstructed decay slopes
for k = 1:length(selected_lag_indices)
    f_rec = f_comb_all{k};
    P_rec = P_comb_all{k};
    rec_mask = (f_rec >= 10) & (f_rec <= 18) & (P_rec > 0);
    
    plot(f_rec(rec_mask), log(P_rec(rec_mask)), 'Color', line_colors{k}, 'LineWidth', 2, ...
        'DisplayName', sprintf('%s (\\lambda = %.2f)', lag_labels{k}, lambda_recon(k)));
end

xlabel('Force Magnitude \(f\)', 'Interpreter', 'latex', 'FontSize', 18);
ylabel('$\ln P(f)$', 'Interpreter', 'latex', 'FontSize', 18);
legend('Location', 'southwest', 'Interpreter', 'latex', 'FontSize', 12);
grid on; box on;
set(gca, 'FontName', 'Times New Roman', 'FontSize', 16, 'LineWidth', 1.5, 'TickDir', 'in');
title('Tail Decay of Measured vs Reconstructed PDF', 'Interpreter', 'latex', 'FontSize', 18);




%% ============================================================
% 16. FINAL PDF RECONSTRUCTION COMPARISON (With Peak Markers)
% =============================================================
fprintf('\nPlotting Final PDF Reconstruction Comparison...\n');

% 1. Define the specific lags to plot
selected_lag_indices = [1, 5, 8]; 
lag_labels = {'$\Delta t = 0.005$', '$\Delta t = 0.150$', '$\Delta t = 1.000$'};
line_colors = {'#0072BD', '#D95319', '#7E2F8E'}; % Blue, Orange, Purple

% 2. Calculate the measured PDF 
F_all = double(vertcat(F_mag_all{:}));
edges_meas = linspace(0, 20, 100);
[counts_meas, edges_out] = histcounts(F_all, edges_meas, 'Normalization', 'pdf');
centers_meas = 0.5 * (edges_out(1:end-1) + edges_out(2:end));

% Preallocate storage for the reconstructed curves and peak locations
f_comb_all = cell(length(selected_lag_indices), 1);
P_comb_all = cell(length(selected_lag_indices), 1);
f_peaks = zeros(length(selected_lag_indices), 1); % <--- NEW: Store peaks

% 3. Reconstruct the PDFs
for k = 1:length(selected_lag_indices)
    iLag = selected_lag_indices(k);
    
    % Extract valid data
    valid = ~isnan(K1_all(:, iLag)) & ~isnan(K2_all(:, iLag)) & K2_all(:, iLag) > 0;
    f_data = double(binCenter(valid));
    k1_data = double(K1_all(valid, iLag));
    k2_data = double(K2_all(valid, iLag));
    
    % Interpolate with smoothing splines
    f_fine = linspace(0.01, max(f_data), 1000)';
    fit_k2 = fit(f_data, log(k2_data), 'smoothingspline', 'SmoothingParam', 0.99);
    k2_fine = exp(fit_k2(f_fine));
    fit_k1 = fit(f_data, k1_data, 'smoothingspline', 'SmoothingParam', 0.99);
    k1_fine = fit_k1(f_fine);
    
    % Effective Drift
    dk2 = gradient(k2_fine, f_fine);
    k1_eff = 2 * k1_fine - dk2;
    
    % Find Peak
    idx_cross = find(k1_eff(1:end-1) > 0 & k1_eff(2:end) <= 0, 1);
    if isempty(idx_cross), [~, idx_cross] = min(abs(k1_eff)); end
    f_peak = double(f_fine(idx_cross));
    f_peaks(k) = f_peak; % <--- NEW: Save the peak location
    
    % Solve ODE
    odefun = @(f, P) double(interp1(f_fine, k1_eff ./ k2_fine, f, 'pchip')) * P;
    opts = odeset('RelTol', 1e-5, 'AbsTol', 1e-8);
    [f_right, P_right] = ode45(odefun, [f_peak, f_fine(end)], 1, opts);
    [f_left,  P_left]  = ode45(odefun, [f_peak, f_fine(1)],   1, opts);
    
    % Combine and Normalize
    f_comb = [flipud(f_left); f_right(2:end)];
    P_comb = [flipud(P_left); P_right(2:end)];
    P_comb = P_comb / trapz(f_comb, P_comb);
    
    % Store for plotting
    f_comb_all{k} = f_comb;
    P_comb_all{k} = P_comb;
end


% --- Log Scale Plot ---
figure('Name', 'Fokker-Planck Reconstruction', 'Position', [150 150 850 550], 'Color', 'w');
hold on;

% 1. Plot the Measured PDF (grey bars)
bar(centers_meas, counts_meas, 1, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'none', 'DisplayName', 'Measured');

set(gca, 'YScale', 'log');
xlim([0, 20]);
ylim([1e-4, 1]); 

% Get the y-axis limits for the vertical lines
ylims = ylim; 

% 2. Plot the Reconstructed PDFs and Vertical Peak Lines
for k = 1:length(selected_lag_indices)
    % Plot the curve
    plot(f_comb_all{k}, P_comb_all{k}, 'Color', line_colors{k}, ...
        'LineWidth', 2.5, 'DisplayName', lag_labels{k});
        
    % Plot the vertical line 
    plot([f_peaks(k), f_peaks(k)], ylims, '--', 'Color', line_colors{k}, ...
        'LineWidth', 2, 'HandleVisibility', 'off');
end

xlabel('\(f\)', 'Interpreter', 'latex', 'FontSize', 30);
ylabel('\(P(f)\)', 'Interpreter', 'latex', 'FontSize', 30);
legend('Location', 'northeast', 'Interpreter', 'latex', 'FontSize', 20, 'Box', 'off');
grid on; box on;
set(gca, 'FontName', 'Times New Roman', 'FontSize', 24, 'LineWidth', 1.5, 'TickDir', 'in');

hold off;
