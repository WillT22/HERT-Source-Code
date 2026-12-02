% Least Squares and Count Rate Analysis for HERT
% Last modified: 5/5/2026
% Added Weibull SEP Spectra
close all
cd 'C:\Users\wzt0020\Box\My_Box\Fall 26\AGU26'
%warning('off','last')

%% Inputs
% Initialize Variables
r_source = 8.5;
parttype = 0; % 0 = electron, 1 = proton
%mat_path = 'C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\HERTBe_Results_1000.mat';
mat_path = 'C:\Users\wzt0020\Box\HERT_Box\Matlab Main\Results\Electron_FS\electron_FS_31000_v2_noback_peakBowTie.mat';
mat_data = load(mat_path, 'energy_edges', 'energy_midpoints', 'energy_channels', 'E_eff', 'geo_EC');

% Extract vectors
energy_edges     = squeeze(mat_data.energy_edges);
energy_midpoints = squeeze(mat_data.energy_midpoints);
energy_channels  = squeeze(mat_data.energy_channels);
E_eff            = squeeze(mat_data.E_eff);

% Extract geometric factor (MATLAB arrays are already at least 2D)
geo_EC = mat_data.geo_EC;%./0.02;
geo_EC(isnan(geo_EC)) = 0;

% Sum down columns (Python axis=0 corresponds to dimension 1 in MATLAB)
total_geo_EC = sum(geo_EC, 1);

bins = size(total_geo_EC, 2);
bin_width = diff(energy_edges);

clear mat_data; % Clean up memory

%% Creating Test Fluxes %%
% --- Select Flux Model Here ---
% Options: 'Main1', 'Linear', 'Exponential', 'BOT1', 'BOT2', 'Power Law', 'Gaussian', 'Import'
flux_model = 'Import'; 
rng(42);
dt = 1;
%rng('shuffle');

% --- Flux Calculation Tree ---
switch flux_model  
    case 'Main1'
        % Calculating Flux from Main1
        flux = M_energy_bin ./ (4*pi^2*r_source^2) ./ bin_width_red;
        sigma_m = 1500;
        delta = 50;      
    case 'Linear'
        flux = ones(1, bins) * 10^3;
        sigma_m = 2000;
        delta = 50;      
    case 'Exponential'
        % Vary coefficient from 0.2 to 2
        coeff = 1; 
        flux = 10^5 * exp(-(energy_midpoints) / coeff);
        sigma_m = 2000;
        delta = 50;    
    case 'BOT1'
        % BOT/Inverse Option 1
        flux = (1/0.01) * exp(log(energy_midpoints.^-0.69)) + ...
               (1/0.001) .* exp(-(log(energy_midpoints) - log(2.365)).^2 ./ (2*0.14));
        sigma_m = 2000;
        delta = 6;         
    case 'BOT2'
        % BOT/Inverse Option 2
        flux = (1/0.001) * exp(log(energy_midpoints.^-1.2)) + ...
               (1/0.001) .* exp(-(log(energy_midpoints) - log(4)).^2 ./ (2*0.08));
        sigma_m = 2000;
        delta = 6;     
    case 'Power Law'
        % Power Law: alpha can be between 2 and 6
        % Note: use j0=10^2 and alpha=3.14 or j0=10^1 and alpha=4.73 from Hong's paper
        j0 = 10^3;
        alpha = 4;
        flux = j0 .* energy_midpoints.^-alpha;
        sigma_m = 2000;
        delta = 40;        
    case 'Gaussian'
        flux = (1/0.000001) .* exp(-(log(energy_midpoints) - log(2)).^2 ./ (2*0.004));
        sigma_m = 2000;
        delta = 50;    
    case 'Import'
        USE_CTRL = false;
        
        % Load .mat files
        mat_ctrl = load('C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\HERTSR90Test2_CTRL.mat');
        % mat = load('C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\HERTSR90Test2.mat');
        mat = load('C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\HERT_SR90_No_RejectChan.mat');
        
        % Flatten to 130x1 double column vectors (double avoids integer math errors)
        counts_ctrl = double(mat_ctrl.SummedBinCounts(:));
        counts_raw  = double(mat.SummedBinCounts(:));
        
        % Extract duration, 41 energy channels, and 8 detector counts (bins 121–128)
        dt = counts_raw(end);
        test_EC_counts_raw       = counts_raw(1:41);
        test_detector_counts_raw = counts_raw(end-9:end-2);
        
        if USE_CTRL
            duration_ctrl             = counts_ctrl(end);
            test_EC_counts_ctrl       = counts_ctrl(1:41);
            test_detector_counts_ctrl = counts_ctrl(end-9:end-2);
            
            % Subtract background counts (scaled if control duration differs)
            hits_whole_EC = max(test_EC_counts_raw - test_EC_counts_ctrl * (dt / duration_ctrl), 0);
            test_detector_countrate = max((test_detector_counts_raw / dt) - (test_detector_counts_ctrl / duration_ctrl), 0);
        else
            hits_whole_EC = test_EC_counts_raw;
            test_detector_countrate = test_detector_counts_raw / dt;
        end
        
        fprintf('Total count rate for test: %.4f #/s (dt = %.1f s)\n', test_detector_countrate(1), dt);
        
        % Real data already contains Poisson noise
        hits_whole_EC_mod = hits_whole_EC;
        
        % Set inversion parameters for imported data
        sigma_m = 100;
        delta = 2;
    otherwise
        error('Invalid flux model selected. Check your spelling in the flux_model variable.');
end

% --- Generate Synthetic Counts & Add Poisson Noise (Model Cases Only) ---
if ~strcmp(flux_model, 'Import')
    hits_whole_EC = sum(geo_EC * (flux' .* bin_width'), 2) * dt; 
    poisson_err = sqrt(hits_whole_EC);
    random_scatter = randn(size(hits_whole_EC));
    hits_whole_EC_mod = hits_whole_EC + (poisson_err .* random_scatter);
end

% --- Filter Valid Channels (Shared by Both Model and Import Cases) ---
idx_valid = hits_whole_EC_mod >= 1;
hits_whole_EC_red = round(hits_whole_EC_mod(idx_valid));

%% Generate Weibull Flux Spectra from Python Export
%{
% 1. Read the exported parameters from Python
param_file = 'D:\HERT_Drive\Matlab Main\Result\Proton_FS\Weibull_Parameters_Export.txt';
weibull_data = readtable(param_file);

% 2. Extract the parameters for 25%, 50%, and 75% dynamically
% Find the row index where the CI column matches the desired confidence interval
idx_25 = find(weibull_data.CI == 25);
k_25   = weibull_data.k(idx_25);
E0_25  = weibull_data.E_0(idx_25);
b_25   = weibull_data.b(idx_25);

idx_50 = find(weibull_data.CI == 50);
k_50   = weibull_data.k(idx_50);
E0_50  = weibull_data.E_0(idx_50);
b_50   = weibull_data.b(idx_50);

idx_75 = find(weibull_data.CI == 75);
k_75   = weibull_data.k(idx_75);
E0_75  = weibull_data.E_0(idx_75);
b_75   = weibull_data.b(idx_75);

% 3. Calculate the Differential Flux Spectra
% Equation: Phi(E) = k * E^(b-1) * exp(-(E/E_0)^b)
flux_25 = k_25 .* (E.^(b_25 - 1)) .* exp(-(E ./ E0_25).^b_25);
flux_50 = k_50 .* (E.^(b_50 - 1)) .* exp(-(E ./ E0_50).^b_50);
flux_75 = k_75 .* (E.^(b_75 - 1)) .* exp(-(E ./ E0_75).^b_75);

% 4. Plot to verify
%{
figure('Position', [100, 100, 800, 600]);
loglog(E, flux_25, 'b-', 'LineWidth', 2, 'DisplayName', '25% CI'); hold on;
loglog(E, flux_50, 'g-', 'LineWidth', 2, 'DisplayName', '50% CI');
loglog(E, flux_75, 'r-', 'LineWidth', 2, 'DisplayName', '75% CI');

grid on;
set(gca, 'XMinorGrid', 'on', 'YMinorGrid', 'on');
xlabel('Energy (MeV)', 'FontSize', 14);
ylabel('Average Flux (cm^{-2} sr^{-1} s^{-1} MeV^{-1})', 'FontSize', 14);
title('Weibull Flux Spectra by Confidence Interval', 'FontSize', 16);
legend('Location', 'southwest', 'FontSize', 12);
%}

% Find hits in each energy channel from simulated flux %
flux = flux_75;

% add noise to flux spectrum
noise_level = 0.15;
random_scatter = randn(size(flux));
flux_noisy = flux .* exp(noise_level .* random_scatter);
flux = flux_noisy;

dt = 600;
hits_whole_EC= sum(geo_EC * (flux' .* bin_width'),2)*dt; 
%}

%% Reducing equations to remove zero hit counts
energy_channels_red = energy_channels(hits_whole_EC_red>=1,:);
energy_edges = energy_edges(energy_edges<energy_channels_red(end,2)+1);
bounds = energy_midpoints<energy_edges(end);
energy_midpoints_red = energy_midpoints(bounds);
geo_EC_red = geo_EC(hits_whole_EC_red>=1,bounds);
bin_width_red = bin_width(bounds);
energy_max = max(energy_midpoints_red);
%bound_plot = energy_midpoints_red >= 0.5 & energy_midpoints_red<=7;
%indices = find(bound_plot);

%% Simple Multiple Linear Regression Method %%
%
A = geo_EC_red .* bin_width_red;            % Calculate known/"independent variable"
inv_A = pinv(A);                    % take pseudo inverse (not square matrix)
flux_lin = inv_A * hits_whole_EC_red;  % find flux from linear algebra

% Plot
%{
f = figure;
f.Position = [0 0 1200 900];
hold on

% bound to HERT's acceptable energy range
plot(energy_midpoints_red,flux, 'Color', 'black','LineWidth',4);
plot(energy_midpoints_red,flux_lin,'.', 'Color', 'r','MarkerSize',12);
xline(0.6, '--','color', [.5 .5 .5],'LineWidth',2);

% Plot Bowtie points
plot(E_eff,j_nom,'o', 'Color', '#0072BD','MarkerSize',10,'LineWidth',2);

legend({['Acutal Flux'],['Basic Linear Regression'],['Low Energy Threshold'],['Bowtie']},...
                 'Location', 'northeast','FontSize',18);

textsize = 24;
set(gca, 'FontSize', textsize)
xlim([0 7])
%ylim([10^0 10^5])
xticks((0:1:8))
%set(gca, 'XScale', 'log')
%set(gca, 'YScale', 'log')

ylabel('Flux  (# cm^{-2} sr^{-1} s^{-1} MeV^{-1})','FontSize',textsize)
xlabel('Energy (MeV)','FontSize',textsize)
hold off
%}

%% Least Squares Function for Energy Channels (Selesnick/Khoo) %%
if length(hits_whole_EC_red)>2
    % Initialize variables
    flux_lsqr = 0;
    jsig = 0;
    it_max = 100;   % maximum number of possible iterations 

    % FIX 1: Convert simulated total counts back to an observed count rate
    rate_obs = hits_whole_EC_red / dt; 

    % Setting up constant matrices
    Cd = zeros(size(energy_channels_red,1));
    sigma_d = zeros(size(energy_channels_red,1),1);
    for channel = 1:size(energy_channels_red,1)
        sigma_d(channel) = sqrt(rate_obs(channel)*dt+1)/dt; 
        Cd(channel,channel) = (sigma_d(channel)/(rate_obs(channel))).^2;
    end
    inv_Cd = inv(Cd); 

    Cm = sigma_m.^2 .* exp(-((energy_midpoints_red' - energy_midpoints_red).^2) ./ (2 * delta.^2));
    
    % Adds a tiny mathematical floor to the diagonal to prevent matrix singularity
    Cm = Cm + eye(length(energy_midpoints_red)) * 1e-4;
    
    inv_Cm = pinv(Cm);
    
    d_obs = log(rate_obs);

    % Find initial exponential guess via pre-fitting
    mn = zeros(it_max, length(energy_midpoints_red));

    cost_function = @(x) sum( (log(rate_obs) - log( sum(geo_EC_red .* bin_width_red .* (exp(x(1)) .* exp(-energy_midpoints_red ./ x(2))), 2) )) .^ 2 );
    
    % Initial guess for the optimizer [ln(j0), E0]
    % Based on your documentation, j0 ~ 10^6 and E0 ranges from 0.2 to 2.0 MeV
    guess_params = [log(1e6), 1.0];
    
    % Run the Nelder-Mead simplex optimizer silently
    options = optimset('Display', 'off');
    best_fit = fminsearch(cost_function, guess_params, options);
    
    % Extract the mathematically optimal parameters
    j0_opt = exp(best_fit(1));
    E0_opt = best_fit(2);
    mn(1,:) = log(j0_opt) - (energy_midpoints_red ./ E0_opt);
    %mn(1,:) = real(log(k_50) + (b_50 - 1).*log(energy_midpoints_red) - (energy_midpoints_red ./ E0_50).^b_50);

    x_edges = log(energy_edges);
    x = log(energy_midpoints_red);
    dx = x_edges(2:end)-x_edges(1:end-1);
    dx(dx>100) = 100;
    
    % initial count rate guess
    g_mn = zeros(it_max,size(energy_channels_red,1));
    g_mn(1,:) = log(sum(geo_EC_red .* dx .* exp(mn(1,:)+x),2)); 
    
    Gn = 1./exp(g_mn(1,:))' .* geo_EC_red .* dx .* exp(mn(1,:)+x);
   
    iteration = 2;
    convergence = false;
    Cmm = zeros(length(energy_midpoints_red));

%% Begin iterations %%
while convergence == false && iteration <= it_max
    Hessian = Gn'* inv_Cd' * Gn + inv_Cm';
    Gradient = Gn' * inv_Cd * (d_obs - g_mn(iteration-1,:)' + Gn * (mn(iteration-1,:)' - mn(1,:)'));
    
    mn(iteration,:) = (mn(1,:)' + pinv(Hessian) * Gradient)';
    
    g_mn(iteration,:) = log(sum(geo_EC_red .* dx .* exp(mn(iteration,:)+x),2));
    Gn = 1./exp(g_mn(iteration,:))' .* geo_EC_red .* dx .* exp(mn(iteration,:)+x);
    
    Cmm = pinv(Hessian);
    
    if max((mn(iteration,:)- mn(iteration-1,:)).^2) < 0.01
        convergence = true;
        disp("Converges")
    else
        iteration = iteration + 1;
    end
end

if convergence == true
    flux_lsqr = exp(mn(iteration,:));
    jsig = flux_lsqr.*sqrt(diag(Cmm))';
    fprintf("Iteration Number: %.0d \n",iteration)
end

else
    error('More than 2 energy channels must have counts!')
end

%% Plots calculated flux
% 0. Setup Publication Typography & Physical Dimensions
textsize = 14;              
fig_width_in  = 7.0;        
fig_height_in = 2.8;        

f = figure('Units', 'inches', ...
           'Position', [1, 1, fig_width_in, fig_height_in], ...
           'PaperUnits', 'inches', ...
           'PaperPosition', [0, 0, fig_width_in, fig_height_in], ...
           'PaperPositionMode', 'auto'); 
ax = axes(f);
hold(ax, 'on');

% 1. Plot simulated flux
% p1 = plot(ax, energy_midpoints_red, flux, 'LineWidth', 2, 'Color', 'black', 'DisplayName', 'Theoretical Flux');

% 2. Plot Bowtie points and error
ypos = j_nom_err;
yneg = j_nom_err;
lower_bound = j_nom - yneg;
below_zero_idx = lower_bound < 10^-4;
yneg(below_zero_idx) = j_nom(below_zero_idx) - 10^-4;
idx_valid(end) = false;
p2 = errorbar(ax, E_eff(idx_valid), j_nom(idx_valid), yneg(idx_valid), ypos(idx_valid), 'o', 'Color', '#0072BD', ...
    'MarkerSize', 5, 'MarkerFaceColor', '#0072BD', 'LineWidth', 1.5, 'CapSize', 10, 'DisplayName', 'Bowtie Analysis');

% 3. Plot LSQR Selesnick Method Fit
p3 = plot(ax, energy_midpoints_red, flux_lsqr, 'Color', 'r', 'LineWidth', 1.5, 'DisplayName', 'GNLSM Fit');

% 4. Plot standard deviation from fit (Hidden from legend)
plot(ax, energy_midpoints_red, flux_lsqr + jsig, 'r--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
plot(ax, energy_midpoints_red, flux_lsqr - jsig, 'r--', 'LineWidth', 1.5, 'HandleVisibility', 'off');

% Apply Legend
legend(ax, 'Location', 'southwest', 'FontSize', textsize - 2);

% --- SHARED FORMATTING ---
set(ax, 'FontSize', textsize, 'Layer', 'top');
set(ax, 'XScale', 'log', 'YScale', 'log');

set(ax, 'XTick', [0.5, 1, 1.5, 2, 3, 4, 5, 6, 7, 8, 9, 10]);
grid(ax, 'on'); 
ax.YMinorGrid = 'off';

ylabel(ax, 'Flux (cm^{-2} sr^{-1} s^{-1} MeV^{-1})', 'FontSize', textsize);
xlabel(ax, 'Energy (MeV)', 'FontSize', textsize);

% Dynamic Axis Limits
switch flux_model
    case 'BOT2'
        xlim(ax, [0.5, 10]); 
        ylim(ax, [40, max(flux_lsqr(energy_midpoints_red > 0.5) + jsig(energy_midpoints_red > 0.5)) * 2]);
    case 'Power Law'
        xlim(ax, [0.5, min(max(energy_midpoints_red), 10)]); 
        % 1. Calculate the highest power of 10 needed for the upper limit
        max_flux = max(flux_lsqr(energy_midpoints_red > 0.5) + jsig(energy_midpoints_red > 0.5));
        max_power = ceil(log10(max_flux));
        % 2. Set the Y-axis limits
        ylim(ax, [10^0, 10^max_power]);
        % 3. Force the Y-ticks to only appear on even powers (10^0, 10^2, 10^4...)
        set(ax, 'YTick', 10.^(0:2:max_power));
    otherwise
        xlim(ax, [0.5, 2.5]); 
        %ylim(ax, [10^0, max(flux_lsqr(energy_midpoints_red > 0.5) + jsig(energy_midpoints_red > 0.5)) * 2]);
end

hold(ax, 'off');

cd("C:\Users\wzt0020\Box\My_Box\Fall 26\AGU26");

% Determine File Name based on Selected Model
switch flux_model
    case 'Main1'
        base_filename = 'main1_noise_50_Emax';      
    case 'Linear'
        base_filename = 'linear_103_noise_50_Emax';       
    case 'Exponential'
        base_filename = 'exp_j0_105_E0_1_noise_50_Emax'; 
        title('Exponential Electron Flux Spectrum')
    case 'BOT1'
        base_filename = 'bot1_noise_50_Emax';
        title('Bump-on-Tail Electron Flux Spectrum')
    case 'BOT2'
        base_filename = 'bot2_noise_50_Emax';
        title('Bump-on-Tail Electron Flux Spectrum')
    case 'Power Law'
        base_filename = 'pow_j0_103_alpha_4_noise_50_Emax_reduced';
        title('Power Law Electron Flux Spectrum')
    case 'Gaussian'
        base_filename = 'gauss_noise_50_Emax';        
    otherwise
        base_filename = 'custom_flux_model_export';
end

% 1. Save the interactive MATLAB figure file (.fig)
savefig(f, base_filename);

% 2. Export High-Resolution PNG and Vector PDF
print(f, [base_filename, '.png'], '-dpng', '-r300');
exportgraphics(f, [base_filename, '.pdf'], 'ContentType', 'vector');

%% Chi Squared Goodness of Fit Test
%{
null = chi2inv(0.05,size(energy_channels,1)-2); %2 DOF stripped from sigma and delta?
chi_squared = sum(((d_obs - g_mn(iteration,:)')./sigma_d).^2);
chi_squared_bowtie = sum(((d_obs - log(j_nom))./sigma_d).^2);

if chi_squared < null
    fprintf("Chi Squared %.6f < Null %.6f \n",chi_squared,null)
    fprintf("Do Not Reject Null Hypotheses (fit is good) \n")
else
    fprintf("Chi Squared %.6f > Null %.6f \n",chi_squared,null)
    fprintf("Reject Null Hypotheses (fit is poor) \n")
end
if chi_squared_bowtie < null
    fprintf("Bowtie Chi Squared %.6f < Null %.6f \n",chi_squared_bowtie,null)
    fprintf("Do Not Reject Null Hypotheses (fit is good) \n")
else
    fprintf("Bowtie Chi Squared %.6f > Null %.6f \n",chi_squared_bowtie,null)
    fprintf("Reject Null Hypotheses (fit is poor) \n")
end
%}

%% Export data for plotting
EXPORT_BOOL = true;

if EXPORT_BOOL
    % Package p2 (Bowtie) and p3 (GNLSM Fit) data into column vectors
    bowtie_E    = reshape(E_eff(idx_valid), [], 1);
    bowtie_j    = reshape(j_nom(idx_valid), [], 1);
    bowtie_yneg = reshape(yneg(idx_valid), [], 1);
    bowtie_ypos = reshape(ypos(idx_valid), [], 1);
    
    gnlsm_E     = energy_midpoints_red(:);
    gnlsm_flux  = flux_lsqr(:);
    gnlsm_jsig  = jsig(:);  % Included in case you want the +/- 1-sigma dashed lines
    
    export_dir = "C:\Users\wzt0020\Box\My_Box\Fall 26\AGU26";
    if ~exist(export_dir, 'dir')
        mkdir(export_dir);
    end
    
    export_path = fullfile(export_dir, append(string(base_filename), "_plot_data.mat"));
    
    save(export_path, 'bowtie_E', 'bowtie_j', 'bowtie_yneg', 'bowtie_ypos', ...
                      'gnlsm_E', 'gnlsm_flux', 'gnlsm_jsig', '-v7');

    fprintf('Exported plot data to:\n%s\n', export_path);
end
