%% Authored by Skyler Krantz
% Edited by Will Teague 
% Updated: Nov. 13th, 2023

% This script is the main code for converting Geant4 results to derived
% count rate and geometric factor
% Requires MatPlotLib Perceptually Uniform Colormaps

% Resets all variables and values in MATLAB
clear all;
close all;
clc;
addpath 'D:\MATLAB Main'

% Initialization of User Manipulated Variables 
detector_threshold = 0.1; % Detector Threshold (MeV)
numDetect = 9;
textsize = 32;
titlesize = 36;
show_legend = false;

%% Calculate GEANT4 Results
% Read files from ./Results folder and store into a 1*C array
cd 'D:\MATLAB Main\Results'; % Main Results Directory

% Get Folder Names for User
topLevelFolder = pwd; % or whatever, such as 'C:\Users\John\Documents\MATLAB\work'
files = dir(topLevelFolder);
dirFlags = [files.isdir];
subFolders = files(dirFlags);
subFolderNames = {subFolders(3:end).name}; % Start at 3 to skip . and ..

FolderChoice = menu('HERT Loop: Choose an input folder', subFolderNames{:});
inputfolder = subFolderNames{FolderChoice};

% 6. Export Directory Setup
output_folder = fullfile('D:', 'Matlab Main', 'Results', inputfolder, 'PostProcess_Results');
if ~exist(output_folder, 'dir')
    mkdir(output_folder);
end

%% Geometric Factor- Theory
% This section solves for the theoretical geometric factor of the instrument
% assuming the collimator teeth are perfect.
% Calculation derived from Sullivan 1971 paper:
% https://www.sciencedirect.com/science/article/abs/pii/0029554X71900334

% Disc 1: First Collimator Tooth
% Disc 2: Last Collimator Tooth
% Disc 3: First Detector

% Assuming the Collimator Knife Edge Stops All Particles (Min GeoFactor)
L_12 = 6.0; % cm distance between first and last collimator teeth
L_23 = 0.3; % cm distance between last collimator tooth and first detector
L_13 = L_12 + L_23;
r1 = 0.9;   % cm radius of the first collimator tooth
r2 = 0.9;   % cm radius of the last collimator tooth
r3 = 1.0;   % cm radius of the first detector

G3_whole_min = findG3whole(L_12, L_23, L_13, r1, r2, r3);

% Menu to select particle type on which max geometric factor depends
parttype_choice = menu('Particle Type', 'Electron', 'Proton', 'Helium');
switch parttype_choice
    case 1
        parttype = 0;
        fprintf('Particle Type: Electron \n')
        % Assuming the Collimator Knife Edge Stops No Particles (Max GeoFactor)
        r1 = 1.0;   % cm radius of the first collimator tooth (larger than above)
        r2 = 1.0;   % cm radius of the last collimator tooth (larger than above)
        G3_whole_max = findG3whole(L_12, L_23, L_13, r1, r2, r3);
        back_threshold = Inf; % Back Detector Threshold (MeV)
        nucleons = 1;

    case 2
        parttype = 1;
        fprintf('Particle Type: Proton \n')
        % Protons penetrate entirety of collimator teeth
        r1 = 1.5;   % cm radius of the collimator tube interior
        G3_whole_max = 0.5*(pi^2)*((r1^2+r3^2+L_13^2)-(((r1^2+r3^2+L_13^2)^2-4*(r1^2)*(r3^2))^0.5));
        
        r1 = 1; % cm radius of the first detector
        r9 = 2; % cm radius of the last detector
        L_19 = 0.15 * 7 + 0.108 * 4 + 0.1 * 4; % distance between back of first detector and front of last detector
        G3_pen_theory = 0.5*(pi^2)*((r1^2+r9^2+L_19^2)-(((r1^2+r9^2+L_19^2)^2-4*(r1^2)*(r9^2))^0.5)) * 2;
        back_threshold = 0.1; % Back Detector Threshold (MeV)
        nucleons = 1;
        
    case 3
        parttype = 2;
        fprintf('Particle Type: Helium \n')
        back_threshold = 0.1; % Back Detector Threshold (MeV)
        nucleons = 4;

end

% r_source
r_source = 8.5; % 8.5 cm for HERT-CAD
% r_source = 6.45736; % 6.45736 cm for HERT_DARTBe
source_angle = 15; % 15 for spherical cap, 20.825/2 for HERT testing

%% Select Run Information
% Menu to select spherical cap or full spherical
source_label = sprintf('Spherical Cap (%.0f deg)', source_angle);
simtype_choice = menu('Simulation Type', 'Efficiency', source_label, 'Full Sphere');
switch simtype_choice
    case 1
        sim_type = 0;
        fprintf('Sim Type: %d.\n', simtype_choice)
        sim_type_name = 'Efficiency';
    case 2
        sim_type = 1;
        fprintf('Sim Type: %d.\n', simtype_choice)
        sim_type_name = 'SC';
    case 3
        sim_type = 2;
        fprintf('Sim Type: %d.\n', simtype_choice)
        sim_type_name = 'FS';
end

% Creates a search string for result .txt files
file_prefix = 'PostProcessHERT';
file_suffix = '.txt';
inputfiles = append(inputfolder, '/', file_prefix, '*', file_suffix);
% Lists all .txt files in the Results folder
list = dir(inputfiles);
% Grabs all the names of the files in a vector (nx1 matrix)
list_fileNames = {list.name};
% Gets the number of rows and columns in file names. Columns will indicate
% the number of files that can be loaded
file_number = size(list_fileNames, 2);

% Menu to determine energy channels
channel_path = 'channel_select';
channels = dir(fullfile(channel_path, '/*.txt'));
channel_names = {channels.name};
energy_channel_choice = menu('Choose Energy Channels', channel_names);
energy_channels = readmatrix(fullfile(channel_path, channels(energy_channel_choice).name));
fprintf('%.0f Energy Channels Selected \n', size(energy_channels, 1))
Selected_Channel_name = channels(energy_channel_choice).name;
tokens = regexp(Selected_Channel_name, '_channels_(.*?)\.txt$', 'tokens');
if ~isempty(tokens)
    channel_tag = tokens{1}{1};
end

% Display a menu and get a choice
choice = menu('Choose an option', 'Exit Program', 'Load one file', 'Load all files');
% Exit Program = 1 Load one file = 2 Load all files = 3 Start Run = 4
while choice ~= 1 % Choice 1 is to exit the program
    switch choice
        case 0
            disp('Error - please choose one of the options.')
        case 2 % Load One File
            % Displays all the files that can be loaded
            txt_file_choice = menu('Choose a file', list_fileNames{:});
            % If the menu button is closed, it will recycle to the initial menu
            if txt_file_choice == 0
                disp('Please select a file')
            % If the user selects a file, it will change the filename to reference that one file.
            elseif txt_file_choice > 0
                for i = 1:file_number
                    switch txt_file_choice
                        case i
                            filename = list_fileNames{i};
                    end
                end
                disp(filename); % Shows the file that was loaded
            end
        case 3 % Load all files
            filename = list_fileNames;
            fprintf('Number of files loaded: %.0f\n', length(list_fileNames))

%% Start Data Processing            
        case 4 % Start Run
            % Print detector threshold information
            fprintf('Detector Threshold: %.2f MeV\n', detector_threshold)

            % Print back threshold information
            fprintf('Back Detector Threshold: %.2f MeV\n', back_threshold)
                           
            % Finds energy edges and midpoints based off of bins
            if parttype == 0
                bins = 300;
                energy_min = 0.1;
                energy_max = 10;
                energy_edges = logspace(log10(energy_min),log10(energy_max),bins+1);
                energy_edges(end) = energy_max + 0.1;
                particle_name = 'Electron';
                plot_color = 'r'; 
                x_limits = [0.5, 10];
                x_ticks = [0.5, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10];
                x_label = 'Kinetic Energy (MeV)';
            elseif parttype == 1
                bins = 400;
                energy_min = 10;
                energy_max = 2000;
                energy_edges = logspace(log10(energy_min),log10(energy_max),bins+1);
                particle_name = 'Proton';
                plot_color = 'b'; 
                x_limits = [10, 10000];
                x_ticks = [10, 20, 30, 50, 100, 200, 300, 500, 1000, 2000, 5000, 10000];
                x_label = 'Kinetic Energy (MeV)';
            elseif parttype == 2
                bins = 600;
                energy_min = 10;
                energy_max = 100000;
                energy_edges = logspace(log10(energy_min),log10(energy_max),bins+1);
                particle_name = 'Helium';
                plot_color = 'g';
                x_limits = [10, 100000];
                x_ticks = [10, 20, 30, 50, 100, 200, 300, 500, 1000, 2000, 5000, 10000, 100000];
                x_label = 'Kinetic Energy (MeV/nuc)';
            else
                particle_name = 'Unknown';
                plot_color = 'k';
                x_limits = [min(energy_edges), max(energy_edges)];
                x_ticks = logspace(log10(x_limits(1)), log10(x_limits(2)), 5);
                x_label = 'Kinetic Energy (MeV)';
            end
            % finding midpoints
            energy_midpoints = (energy_edges(2:end) + energy_edges(1:end-1))/2;
            bin_width = diff(energy_edges);
            energy_edges(1) = 0.000001;

            % More than one file selected
            if iscell(filename)
                disp('Start to loop oneEnergyEffDist.m');
                
                % Creates matrix to store data
                M_hit_dep = [];
                M_hit_channels = [];
                M_hit_detectors = [];

                M_back_dep = [];
                M_back_channels = [];

                M_run_number = zeros(1,file_number);
                M_beam_number = zeros(1,file_number);
                M_energy_beam = [];
                M_non_energy_beam = [];
                M_run_number_back = zeros(1,file_number);
                M_beam_number_back = zeros(1,file_number);
                M_back_beam = [];
                M_energy_bin = zeros(1,bins);
                min_incident_energy = 1000;
                max_incident_energy = 0;
                run_interest = [];
                run_interest_back = [];

                % Nested For loops to create final matrix 1 and 2
                for i = 1:file_number
                    % For every .txt file in Results, it will run
                    % oneEnergyEffDist and add the results to finalMatrix
                    % and finalMatrix2
                    [hit_deposited_energy, hit_energy_channels, hit_detectors, energy_beam, run_number, beam_number, ...
                        back_deposited_energy, back_energy_channels, back_energy_beam, non_energy_beam]...
                        = oneEnergyEffDistWhole(filename{i}, inputfolder, energy_channels, nucleons, detector_threshold, back_threshold);
                        
                    % This will be Y in our plot
                    M_hit_dep = [M_hit_dep, hit_deposited_energy'];
                    M_hit_channels = [M_hit_channels, hit_energy_channels];
                    M_hit_detectors = [M_hit_detectors; hit_detectors];

                    M_back_dep = [M_back_dep, back_deposited_energy'];
                    
                    % Energy Channel x number of different energy levels tested
                    % This will be X in our plot
                    M_energy_beam = [M_energy_beam, energy_beam];
                    M_run_number(i) = run_number;
                    M_beam_number(i) = beam_number;
                    run_interest = [run_interest, ones(1,length(energy_beam))*run_number];
                    % This one takes a lot of memory
                    %M_non_energy_beam = [M_non_energy_beam, non_energy_beam];
                    M_back_beam = [M_back_beam,back_energy_beam];
                    M_run_number_back(i) = run_number;
                    M_beam_number_back(i) = beam_number;
                    run_interest_back = [run_interest_back, ones(1,length(back_energy_beam))*run_number];

                    % Bin the energy for every particle simulated (good hits, back hits, and misses)
                    pooled_energies = [energy_beam(:); back_energy_beam(:); non_energy_beam(:)];
                    [M_energy_bin_temp,~,~] = histcounts(pooled_energies, energy_edges);
                    M_energy_bin = M_energy_bin + M_energy_bin_temp;

                    % Find the indices that would sort M_output_energy
                    if min_incident_energy > min([energy_beam, back_energy_beam, non_energy_beam],[],"all");
                        min_incident_energy = min([energy_beam, back_energy_beam, non_energy_beam],[],"all");
                    end
                    if max_incident_energy < max([energy_beam, back_energy_beam, non_energy_beam],[],"all")
                        max_incident_energy = max([energy_beam, back_energy_beam, non_energy_beam],[],"all");
                    end
                    
                    clear energy_beam
                    clear non_energy_beam
                    clear back_energy_beam
                end

                particles = [M_energy_beam',run_interest'];
                back_particles = [M_back_beam',run_interest_back'];

                raw_M_energy_bin = M_energy_bin;
                if sim_type == 0
                elseif sim_type == 1
                    % Scales up simulated particles to the total number of particles
                    M_energy_bin = 2 .* M_energy_bin / (1 - cosd(source_angle));
                    M_energy_bin = M_energy_bin ./ (4 * (pi^2) * (r_source^2));
                elseif sim_type == 2
                    M_energy_bin = M_energy_bin ./ (4 * (pi^2) * (r_source^2));
                else
                    error('Error on Sim Type')
                end

%% Obtain Data for Plotting
                % Goes to Efficiency_Curves Directory in prep to save
                % Eff Curve Plot
                %cd ../Plots/Efficiency_Curves

                % Count the number of hits in each energy channel
                hits_whole_EC = histcounts(M_hit_channels,0.5:length(energy_channels)+0.5);
                back_whole_EC = histcounts(M_back_channels,0.5:length(energy_channels)+0.5);
 
                % Get bin indices for all energy beam values for hit counts
                [~,~,beam_bin_indices] = histcounts(M_energy_beam, energy_edges);
                
                % Find the bin number for each back hit
                [~,~,back_bin_indices] = histcounts(M_back_beam, energy_edges);

                back_counts = zeros(1,bins);
                for bin = 1:bins
                    back_counts(bin) = nnz(back_bin_indices==bin);
                end


                % Find the number of particles in each bin for each energy channel
                hits_log = zeros(size(energy_channels,1),bins);
                back_log = zeros(size(energy_channels,1),bins);
                geo_EC = zeros(size(energy_channels,1),bins);
                geo_back_EC = zeros(size(energy_channels,1),bins);
                low_bins_logic = zeros(size(energy_channels,1),bins);
                
                for channel = 1:size(energy_channels,1)
                    for particle_index = 1:length(M_hit_channels)
                        if M_hit_channels(particle_index) == channel
                            hits_log(channel,beam_bin_indices(particle_index))= hits_log(channel,beam_bin_indices(particle_index)) + 1;
                        end
                    end
                    for particle_index_back = 1:length(M_back_channels)
                        if M_back_channels(particle_index_back) == channel
                            back_log(channel,back_bin_indices(particle_index_back))= back_log(channel,back_bin_indices(particle_index_back)) + 1;
                        end
                    end
                    % Calculates the geometric factor for each channel
                    geo_EC(channel,:) = hits_log(channel,:) ./ M_energy_bin;
                    geo_back_EC(channel,:) = back_log(channel,:) ./ M_energy_bin;
                end       

                hits_log_total = sum(hits_log,1);
                back_log_total = sum(back_log,1);

                [low_bins(:,1),low_bins(:,2)] = find(low_bins_logic ~= 0);

                % Calculate and save the detector efficiency
                detector_hits_log = zeros(9, bins);
                detector_efficiency = zeros(9, bins);
                % Loop through all 9 detectors
                for det = 1:9
                    % Loop through all particles that produced a good hit
                    for particle_index = 1:length(M_energy_beam)
                        % If this specific particle hit this specific detector (logic == 1)
                        if M_hit_detectors(particle_index, det) == 1
                            % Add 1 to the corresponding energy bin for this detector
                            detector_hits_log(det, beam_bin_indices(particle_index)) = ...
                                detector_hits_log(det, beam_bin_indices(particle_index)) + 1;
                        end
                    end
                    % Calculate the geometric factor/efficiency for the individual detectors
                    detector_efficiency(det,:) = detector_hits_log(det,:) ./ M_energy_bin;
                end

                % Transpose geo_detector so it is [bins x 9] and prepend the energy midpoints
                export_eff_matrix = [energy_midpoints(:), detector_efficiency'];
                export_eff_filename = sprintf('%s_Detector_Efficiency.txt', particle_name);
                export_eff_filepath = fullfile(output_folder, export_eff_filename);
                % Create headers for the energy column and all 9 detectors
                var_names = {'Energy_MeV', 'Det1', 'Det2', 'Det3', 'Det4', 'Det5', 'Det6', 'Det7', 'Det8', 'Det9'};
                export_eff_table = array2table(export_eff_matrix, 'VariableNames', var_names);
                writetable(export_eff_table, export_eff_filepath, 'Delimiter', '\t');
                fprintf('Saved energy-dependent detector efficiency data to:\n%s\n', export_eff_filepath);

                %% Plot Detector Efficiency
                figure('Position', [100, 100, 800, 400]);
                hold on;
                
                % Loop through each of the 9 rows (detectors)
                for i = 1:size(detector_efficiency, 1)
                    plot(energy_midpoints, detector_efficiency(i, :), ...
                        'LineWidth', 2, ...
                        'DisplayName', sprintf('Detector %d', i));
                end
                
                hold off;
                
                % Apply formatting to match your Python plots
                xlabel('Kinetic Energy (MeV)', 'FontSize', 14);
                ylabel('Detector Efficiency', 'FontSize', 14);
                title('Detector Efficiency for DART Be Window', 'FontSize', 16);
                grid on;
                legend('show', 'Location', 'best', 'FontSize', 12);
                xlim([0, 3]); % Adjust based on your energy_midpoints max


%% Plot and Save Incident Energy (Publication Format)
bin_widths = diff(energy_edges);
Inc_hist_per_MeV = M_energy_bin ./ bin_widths;

% 1. Setup Publication Typography & Physical Dimensions
textsize = 14;              
fig_width_in  = 7.0;        
fig_height_in = 2.8;        

% 2. Initialize Figure
f = figure('Units', 'inches', ...
           'Position', [1, 1, fig_width_in, fig_height_in], ...
           'PaperUnits', 'inches', ...
           'PaperPosition', [0, 0, fig_width_in, fig_height_in], ...
           'PaperPositionMode', 'auto'); 
ax = axes(f);
hold(ax, 'on');

% 3. Plot the Data
histogram(ax, 'BinEdges', energy_edges, 'BinCounts', Inc_hist_per_MeV, ...
    'FaceColor', plot_color, 'EdgeColor', 'none');

% 4. Apply Publication Formatting
set(ax, 'FontSize', textsize, 'Layer', 'top');
set(ax, 'XScale', 'log', 'YScale', 'log');

xlim(ax, x_limits);
set(ax, 'XTick', x_ticks);

% Dynamic Y-Ticks for every order of magnitude and force limits
current_ylims = ylim(ax);
min_power = floor(log10(current_ylims(1)));
max_power = ceil(log10(current_ylims(2)));

set(ax, 'YTick', 10.^(min_power:max_power));
ylim(ax, [10.^(min_power), 10.^(max_power)]);

grid(ax, 'on'); 
ax.YMinorGrid = 'off';

ylabel(ax, 'Counts / MeV', 'FontSize', textsize);
xlabel(ax, x_label, 'FontSize', textsize);
title(ax, sprintf('Distribution of Incident Energy (%s)', particle_name), 'FontSize', textsize);

hold(ax, 'off');


% 5. Save Figures (.fig and .png)
timestamp = string(datetime("today"));
base_filename = fullfile(output_folder, sprintf('%s_Incident_Energy_Counts_%s', particle_name, timestamp));

savefig(f, base_filename);
print(f, [base_filename, '.png'], '-dpng', '-r300');
fprintf('Publication figures successfully saved to:\n%s\n', output_folder);

% 6. Save Data to Text File
export_matrix = [energy_edges(1:end-1)', energy_edges(2:end)', Inc_hist_per_MeV'];
export_filename = sprintf('%s_Incident_Energy_Histogram.txt', particle_name);
export_filepath = fullfile(output_folder, export_filename);

export_table = array2table(export_matrix, 'VariableNames', ...
    {'E_Lower_MeV', 'E_Upper_MeV', 'Counts_per_MeV'});

writetable(export_table, export_filepath, 'Delimiter', '\t');
fprintf('Saved histogram data to:\n%s\n', export_filepath);
                
%% Total Geometric Factor Comparison
back_bool = exist('geo_back_EC','var');

line_width = 2;
f1 = figure;
f1.Position = [0 0 2800 1000];

hold on
% Plot Theory Bands
%plot([0,min_incident_energy,max_incident_energy], G3_whole_min * ones(1,3), '--g', 'LineWidth', line_width);
%plot([0,min_incident_energy,max_incident_energy], G3_whole_max * ones(1,3), '--b', 'LineWidth', line_width);

% Plot Simulation Value
total_geo = sum(geo_EC,1);
total_geo(total_geo==0) = 1e-31;

plot([min_incident_energy,energy_midpoints], [1e-31,total_geo], 'LineWidth', line_width);

if back_bool
    back_total_geo = sum(geo_back_EC,1);
    back_total_geo(back_total_geo==0) = 1e-31;

    plot([min_incident_energy,energy_midpoints], [1e-31,back_total_geo], 'LineWidth', line_width);
end

%plot([min_incident_energy,energy_midpoints_noveto], [1e-31,total_geo_noveto], '-r', 'LineWidth', line_width);

% Put in Penetration Limits
if parttype == 0
    set(gca, 'XTick', [0,0.5,1,1.5,2,3,4,5,6,7,8,9,10]);
    xlim([0.5, max_incident_energy]); ylim([10^-4, 10^0]);
    xline([0.62, 5.71, 15.83, 37.41], '--', {'Be Penetration','D9 Penetration', 'Ta Penetration', 'Rear Penetration'}, ...
        'LineWidth', 1.5, 'FontSize', 16, 'LabelOrientation', 'aligned');
    title('Electron')
elseif parttype == 1
    %xline([14.15,52.29,107.06],'--',{'D1 Triggering','D9 Triggering', 'Rear Penetration'}, ...
    %    'LineWidth', 1.5,'FontSize', 16,'LabelOrientation','aligned','LabelVerticalAlignment','bottom')
    xline([14.15,52.29,68.09,107.06],'--',{'D1 Triggering','D9 Triggering', 'Ta Penetration', 'Rear Penetration'}, ...
        'LineWidth', 1.5,'FontSize', 16,'LabelOrientation','aligned','LabelVerticalAlignment','bottom')
    % Plot theory band
    yline([G3_pen_theory],'--',{'Proton Penetration Theory'}, ...
    'LineWidth', 1.5,'FontSize', 16,'LabelOrientation','aligned','LabelHorizontalAlignment', 'right', 'LabelVerticalAlignment','bottom')
    xlabel('Kinetic Energy (MeV)', 'FontSize', textsize)
    set(gca, 'XTick', [0,10,20,30,40,50,60,80,100,120,150,200,300,400,500,750,1000,1500,2000,3000,5000,7500,10000]);
    xlim([10,max_incident_energy])
    ylim([10^-4, 10^2])
    title('Proton')
elseif parttype == 2
    %xline([14.11,52.02,101.9825],'--',{'D1 Triggering','D9 Triggering', 'Rear Penetration'}, ...
    %    'LineWidth', 1.5,'FontSize', 16,'LabelOrientation','aligned','LabelVerticalAlignment','top')
    xline([14.11,52.02,68.00,101.9825],'--',{'D1 Triggering','D9 Triggering', 'Ta Penetration', 'Rear Penetration'}, ...
        'LineWidth', 1.5,'FontSize', 16,'LabelOrientation','aligned','LabelVerticalAlignment','top')
    xlabel('Kinetic Energy (MeV/nuc)', 'FontSize', textsize)
    %set(gca, 'XTick', [0,10,20,30,40,50,60,80,100,120,150,200,300,400,500,600,800,1000]);
    xlim([10,max_incident_energy])
    ylim([10^-3, 10^2])
    title('Helium')
end

legend({'Range','Penetrating'},'Location','northeast')
grid on
% Sets y-axis to log scale. Comment out to keep plot linear
set(gca, 'XScale', 'log')
set(gca, 'YScale', 'log')
set(gca, 'FontSize', textsize)

%title('Proton Total Geometric Factor', 'FontSize', titlesize-2);
%ylabel('Instrument Efficiency', 'FontSize', textsize)
ylabel('Geometric Factor (cm^2 sr)', 'FontSize', textsize)

% Changes legend depending on the Sim_Type
%{
if sim_type == 1
    legend_entries = {'Theoretical Min', 'Theoretical Max', 'GEANT4 Cap'};
elseif sim_type == 2
    legend_entries = {'Theoretical Min', 'Theoretical Max', 'GEANT4 Sphere'};
end

legend(legend_entries, 'FontSize', titlesize, 'Location', 'southeast');
%}
hold off

% Saving the figure as a jpg then returning to the main directory
effsave = sprintf('TotalGF_%s_%s_%d_%s.png', ...
    particle_name, sim_type_name, file_number, channel_tag);
saveas(f1, effsave)

%% Combined Geometric Factor by Energy Channel (Publication Ready)
geo_EC(geo_EC == 0 | isnan(geo_EC)) = 1e-31;
back_bool = exist('geo_back_EC','var');
if back_bool
    geo_back_EC(geo_back_EC == 0) = 1e-31;
end

% 0. Define Publication Typography & Physical Dimensions
textsize = 20;              % 14 pt font will render at true 14 pt on paper
fig_width_in  = 10.0;        % Full journal page width across 2 columns (inches)
fig_height_in = 3.3;        % ~1/3.5 of an 11-inch page height (inches)

% 1. Vectorized String Generation (Eliminates loops)
EngLegend_low  = string(compose('%.3f', energy_channels(:, 1)))';
EngLegend_high = string(compose('%.3f', energy_channels(:, 2)))';
EngLegend_high(end) = sprintf('%.0f', energy_channels(end, 2));

% 2. Create Plot Colors
Effplotcolor = plasma(size(geo_EC, 1)); 
if back_bool
    Effplotcolor_back = winter(size(geo_EC, 1));
end

% 3. Default Channel Selection & Setup Figure
%channel_select = [];
channel_select = [1, 5, 10, 15, 20, 25, 30, 35, 40];
label_channels = ~isempty(channel_select); 
if isempty(channel_select)
    channel_select = 1:size(geo_EC, 1); 
end

% Create figure sized physically in inches for publication
f_combo = figure('Units', 'inches', ...
            'Position', [1, 1, fig_width_in, fig_height_in], ...
            'PaperUnits', 'inches', ...
            'PaperPosition', [0, 0, fig_width_in, fig_height_in], ...
            'PaperPositionMode', 'auto'); 
hold on;

% 4. Consolidated Data Plotting (Both Range and Penetrating)
for i = 1:size(geo_EC, 1)
    is_sel = ismember(i, channel_select);
    
    % --- Plot Range Particles ---
    c_prim = [0.7 0.7 0.7 0.7]; 
    if is_sel, c_prim = Effplotcolor(i, :); end
    plot(energy_midpoints, geo_EC(i, :), 'Color', c_prim, 'LineWidth', 1.5);
    % add in /0.2*0.004101779190263207 after geo_EC for scaling to Sr90 source geometry
    
    % Label Selected Range Channels with Collision Protection
    if is_sel && label_channels
        if parttype == 1 || parttype == 2
            if i == 20
                [max_geo, max_idx] = max(geo_EC(i, energy_midpoints < 69.09));
                peak_energy = energy_midpoints(max_idx); place_x = peak_energy - 3; place_y = max_geo * 1.4;
            elseif i == 25
                [max_geo, max_idx] = max(geo_EC(i, :));
                peak_energy = energy_midpoints(max_idx); place_x = peak_energy + 28; place_y = max_geo * 0.04;
            else
                [max_geo, max_idx] = max(geo_EC(i, energy_midpoints < 69.09));
                peak_energy = energy_midpoints(max_idx); place_x = peak_energy; place_y = max_geo * 1.4;
            end
        else
            [max_geo, max_idx] = max(geo_EC(i, :));
            peak_energy = energy_midpoints(max_idx); place_x = peak_energy; place_y = max_geo * 1.5;
        end
        text(place_x, place_y, num2str(i), 'Color', c_prim, 'FontSize', textsize-2, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
            'BackgroundColor', [1 1 1 0.75], 'Margin', 1, 'EdgeColor', 'none');
    end
    
    % --- Plot Penetrating Particles ---
    if back_bool
        c_back = [0.7 0.7 0.7 0.7]; 
        if is_sel, c_back = Effplotcolor_back(i, :); end
        plot(energy_midpoints, geo_back_EC(i, :), 'Color', c_back, 'LineWidth', 1.5);
        
        % Label Selected Penetrating Channels with Collision Protection
        if is_sel && label_channels
            if parttype == 1 || parttype == 2
                if i == 25
                    [max_geo, max_idx] = max(geo_back_EC(i, :));
                    peak_energy = energy_midpoints(max_idx); place_x = peak_energy * 0.98; place_y = max_geo * 0.08;
                else
                    [max_geo, max_idx] = max(geo_back_EC(i, :));
                    peak_energy = energy_midpoints(max_idx); place_x = peak_energy; place_y = max_geo * 1.4;
                end
            else
                [max_geo, max_idx] = max(geo_back_EC(i, :));
                peak_energy = energy_midpoints(max_idx); place_x = peak_energy; place_y = max_geo * 1.5;
            end
            text(place_x, place_y, num2str(i), 'Color', c_back, 'FontSize', textsize-4, 'FontWeight', 'bold', ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                'BackgroundColor', [1 1 1 0.75], 'Margin', 1, 'EdgeColor', 'none');
        end
    end
end

% 5. Apply Formatting
set(gca, 'FontSize', textsize, 'XScale', 'log', 'YScale', 'log', 'Layer', 'top');
%ylh = ylabel('Geometric Factor (cm^2 sr)', 'FontSize', textsize);
ylh = ylabel('Channel Efficiency', 'FontSize', textsize);
ylh.Units = 'normalized'; ylh.Position(1) = -0.075;
grid on; ax = gca; ax.YMinorGrid = 'off';
xtickangle(0);

% Define line labels and target x-coordinates
line_labels = {'D1 Trigger','D9 Trigger', 'Front Pen', 'Back Pen'};

if parttype == 0
    set(gca, 'XTick', [0.5, 1, 2, 3, 5, 10]);
    xlim([0.5, 3]); 
    ylim([10^-5, 10^-2]);
    xlabel('Kinetic Energy (MeV)', 'FontSize', textsize);
    line_x = [0.62, 5.12, 15.83, 37.41];
    %title('Electron Energy Channels')
elseif parttype == 1
    set(gca, 'XTick', [10, 20, 30, 50, 100, 200, 300, 500, 1000, 2000]);
    xlim([10, 2000]);
    ylim([10^-4, 10^2]);
    xlabel('Kinetic Energy (MeV)', 'FontSize', textsize);
    line_x = [14.15, 52.29, 87.64, 102.59];
    title('Proton Energy Channels')
elseif parttype == 2
    xlim([10, 2000]);
    ylim([10^-3, 10^2]);
    xlabel('Kinetic Energy (MeV/nuc)', 'FontSize', textsize);
    line_x = [14.11, 52.02, 71.09, 106.585];
    title('Helium Energy Channels')
end

% --- Draw dashed vertical lines WITHOUT built-in labels ---
%xline(line_x, '--', 'LineWidth', 1.5, 'Color', [0.2 0.2 0.2]);

% --- Add custom rotated labels with semi-transparent white backgrounds ---
% yl = ylim;
% for k = 1:length(line_x)
%     text(line_x(k) * 1.01, yl(2), [' ' line_labels{k} ' '], ...
%         'Rotation', 90, ...
%         'FontSize', textsize-2, ...
%         'HorizontalAlignment', 'right', ...
%         'VerticalAlignment', 'top', ...
%         'BackgroundColor', [1 1 1 0.5], ...
%         'Margin', 1.6, ...
%         'EdgeColor', 'none');
% end
set(gca, 'YTick', 10.^(-10:1:10));
yl = ylim;
set(gca, 'YTick', 10.^(ceil(log10(yl(1))):floor(log10(yl(2)))));
hold off;

% 6. Custom Legend Positioning (Adjusted for physical publication proportions)
if show_legend == true
    % Force main plot to shrink to ~65% width to make room for legend
    ax_main = gca;
    set(ax_main, 'Position', [0.08, 0.18, 0.60, 0.73]); 
    
    % Create the legend axes in the newly opened space on the right
    ax_leg = axes('Position', [0.69, 0.18, 0.30, 0.73], 'Visible', 'off');
    hold(ax_leg, 'on'); 
    xlim(ax_leg, [0, 1]); ylim(ax_leg, [0, 1]);
    
    N_leg = length(channel_select);
    dy = min(0.08, 0.85 / max(1, N_leg - 1)); 
    y_rows = 0.90 - (0:(N_leg-1)) * dy;
    
    x_text = 0.50;         % Absolute center of the legend
    box_offset = 0.35;     % Pushes the squares to the far edges
    x_range = x_text - box_offset; 
    x_pen   = x_text + box_offset; 
    
    % Headers
    text(x_range, 0.98, 'Range', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', textsize-4);
    text(x_text, 0.98, 'Energy (MeV)', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', textsize-4);
    if back_bool
        text(x_pen, 0.98, 'Penetrating', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', textsize-4);
    end
    
    for i = 1:N_leg
        idx = channel_select(i); 
        if idx <= size(geo_EC, 1)
            plot(x_range, y_rows(i), 'sk', 'MarkerSize', 10, 'MarkerFaceColor', Effplotcolor(idx, :));
            
            fs = textsize - 4; % Readable legend text size
            offset = 0.05;     % Pull text tight to hyphen
            
            text(x_text - offset, y_rows(i), EngLegend_low(idx), 'HorizontalAlignment', 'right', 'FontSize', fs);
            text(x_text, y_rows(i), '-', 'HorizontalAlignment', 'center', 'FontSize', fs);
            text(x_text + offset, y_rows(i), EngLegend_high(idx), 'HorizontalAlignment', 'left', 'FontSize', fs);
        end
        
        if back_bool
            plot(x_pen, y_rows(i), 'sk', 'MarkerSize', 10, 'MarkerFaceColor', Effplotcolor_back(idx, :));
        end
    end
else
    % Standardized single-plot layout when legend is hidden
    set(gca, 'Units', 'normalized', 'Position', [0.11, 0.24, 0.86, 0.68]);
end

% 7. High-Resolution Output
plot_name = append('Combined_Geometric_Factor_by_EC_electrons_as_protons', string(datetime("today")));
print(gcf, [char(plot_name), '.png'], '-dpng', '-r300');
exportgraphics(gcf, [char(plot_name), '.pdf'], 'ContentType', 'vector');

%% Geometric Factor by Energy Channel (range particles)
geo_EC(geo_EC == 0) = 1e-31;

% 0. Define Publication Typography & Physical Dimensions
textsize = 14;              % 14 pt font will render at true 14 pt on paper
fig_width_in  = 7.0;        % Full journal page width across 2 columns (inches)
fig_height_in = 3.3;        % ~1/3.5 of an 11-inch page height (inches)

% 1. Vectorized String Generation (Eliminates loops)
EngLegend_low  = compose('%.3f', energy_channels(:, 1))';
EngLegend_high = compose('%.3f', energy_channels(:, 2))';

% 2. Create Plot Colors
Effplotcolor = plasma(size(geo_EC, 1)); 

% 3. Default Channel Selection & Setup Figure
channel_select = [];
channel_select = [5, 10, 15, 20, 25, 30, 35, 40];
label_channels = ~isempty(channel_select); 

if isempty(channel_select)
    channel_select = 1:size(geo_EC, 1); 
end

% Create figure sized physically in inches for publication
f4 = figure('Units', 'inches', ...
            'Position', [1, 1, fig_width_in, fig_height_in], ...
            'PaperUnits', 'inches', ...
            'PaperPosition', [0, 0, fig_width_in, fig_height_in], ...
            'PaperPositionMode', 'auto'); 
hold on;

% 4. Consolidated Data Plotting
for i = 1:size(geo_EC, 1)
    is_sel = ismember(i, channel_select);
    c_prim = [0.7 0.7 0.7 0.7]; 
    
    if is_sel 
        c_prim = Effplotcolor(i, :); 
    end
    
    % Plot the line
    plot(energy_midpoints, geo_EC(i, :), 'Color', c_prim, 'LineWidth', 1.5);
    
    % --- Label Selected Channels with Collision Protection ---
    if is_sel && label_channels
        if parttype == 1 || parttype == 2
            if i == 20
                [max_geo, max_idx] = max(geo_EC(i, energy_midpoints < 69.09));
                peak_energy = energy_midpoints(max_idx);
                place_x = peak_energy - 3;
                place_y = max_geo * 1.4;
            elseif i == 25
                [max_geo, max_idx] = max(geo_EC(i, :));
                peak_energy = energy_midpoints(max_idx);
                place_x = peak_energy + 68;
                place_y = max_geo * 0.02;
            else
                [max_geo, max_idx] = max(geo_EC(i, energy_midpoints < 69.09));
                peak_energy = energy_midpoints(max_idx);
                place_x = peak_energy;
                place_y = max_geo * 1.4;
            end
        else
            [max_geo, max_idx] = max(geo_EC(i, :));
            peak_energy = energy_midpoints(max_idx);
            place_x = peak_energy;
            place_y = max_geo * 1.5;
        end
        
        % BackgroundColor box prevents overlapping curves from masking labels
        text(place_x, place_y, num2str(i), ...
            'Color', c_prim, ...
            'FontSize', textsize, ...
            'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom', ...
            'BackgroundColor', [1 1 1 0.75], ...
            'Margin', 1, ...
            'EdgeColor', 'none');
    end
    %xline(E_max(i), '--', 'LineWidth', 1.5, 'Color', c_prim);
end

% 5. Apply Formatting
set(gca, 'FontSize', textsize, 'XScale', 'log', 'YScale', 'log', 'Layer', 'top');
ylh = ylabel('Geometric Factor (cm^2 sr)', 'FontSize', textsize);
ylh.Units = 'normalized'; ylh.Position(1) = -0.075;
grid on; ax = gca; ax.YMinorGrid = 'off';

% Define line labels and target x-coordinates
line_labels = {'D1 Trigger','D9 Trigger', 'Front Pen', 'Back Pen'};

if parttype == 0
    set(gca, 'XTick', [0, 0.5, 1, 1.5, 2, 3, 4, 5, 6, 7, 8, 9, 10]);
    xlim([0.5, 3]); 
    ylim([10^-4, 10^0]);
    xlabel('Kinetic Energy (MeV)', 'FontSize', textsize);
    line_x = [0.62, 5.12, 15.83, 37.41];
    title('Electron Energy Channels')

elseif parttype == 1
    set(gca, 'XTick', [10, 20, 30, 50, 100, 200, 300, 500, 1000, 2000]);
    xlim([10, 2000]);
    ylim([10^-4, 10^2]);
    xlabel('Kinetic Energy (MeV)', 'FontSize', textsize);
    line_x = [14.15,52.29,68.09,102.59];
    title('Range Proton Energy Channels')

elseif parttype == 2
    xlim([10, 2000]);
    ylim([10^-3, 10^2]);
    xlabel('Kinetic Energy (MeV/nuc)', 'FontSize', textsize);
    line_x = [14.11, 52.02, 71.09, 106.585];
    title('Range Helium Energy Channels')
end
xtickangle(0);

% --- 1. Draw dashed vertical lines WITHOUT built-in labels ---
xline(line_x, '--', 'LineWidth', 1.5, 'Color', [0.2 0.2 0.2]);

% --- 2. Add custom rotated labels with semi-transparent white backgrounds ---
yl = ylim;
for k = 1:length(line_x)
    % Adding trailing spaces ('  ') provides clean padding below the top plot border
    text(line_x(k) * 1.01, yl(2), [' ' line_labels{k} ' '], ...
        'Rotation', 90, ...
        'FontSize', textsize-2, ...
        'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'top', ...
        'BackgroundColor', [1 1 1 0.5], ...
        'Margin', 1.5, ...
        'EdgeColor', 'none');
end
set(gca, 'YTick', 10.^(-10:1:10));
hold off;

% 6. Custom Legend Positioning (Adjusted for publication proportions)
if show_legend == true
    ax_main = gca;
    set(ax_main, 'Position', [0.10, 0.18, 0.65, 0.78]); 
    
    ax_leg = axes('Position', [0.77, 0.18, 0.22, 0.78], 'Visible', 'off');
    hold(ax_leg, 'on'); 
    xlim(ax_leg, [0, 1]); 
    ylim(ax_leg, [0, 1]);
    
    N_leg = length(channel_select);
    dy = min(0.08, 0.85 / max(1, N_leg - 1)); 
    y_rows = 0.90 - (0:(N_leg-1)) * dy;
    
    x_text = 0.55;
    box_offset = 0.35;
    x_rng = x_text - box_offset; 
    
    text(x_rng, 0.98, 'Range', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', textsize);
    text(x_text, 0.98, 'Energy (MeV)', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', textsize);
    
    for i = 1:N_leg
        idx = channel_select(i); 
        plot(x_rng, y_rows(i), 'sk', 'MarkerSize', 10, 'MarkerFaceColor', Effplotcolor(idx, :));
        
        fs = textsize - 3; % Fixed: 11 pt readable legend text
        tl = text(x_text - 0.04, y_rows(i), EngLegend_low(idx), 'HorizontalAlignment', 'right', 'FontSize', fs);
        tm = text(x_text, y_rows(i), '-', 'HorizontalAlignment', 'center', 'FontSize', fs);
        tr = text(x_text + 0.04, y_rows(i), EngLegend_high(idx), 'HorizontalAlignment', 'left', 'FontSize', fs);
    end
else
    % Standardized single-plot layout when legend is hidden
    set(gca, 'Units', 'normalized', 'Position', [0.10, 0.18, 0.86, 0.78]);
end

% 7. High-Resolution Output
%plot_name = 'electron_FS_31000_v2_publishable';
%plot_name = 'proton_FS_17000_v6_rng_publishable';
plot_name = 'electrons_as_protons_FS_v6';

% Using bracket concatenation to join the strings
print(gcf, [plot_name, '.png'], '-dpng', '-r300');
exportgraphics(gcf, [plot_name, '.pdf'], 'ContentType', 'vector');

%% Geometric Factor by Energy Channel (penetrating particles)
if parttype == 1
    geo_back_EC(geo_back_EC == 0) = 1e-31;
    
    % 0. Define Publication Typography & Physical Dimensions
    textsize = 14;              % 14 pt font will render at true 14 pt on paper
    fig_width_in  = 7.0;        % Full journal page width across 2 columns (inches)
    fig_height_in = 3.3;        % ~1/3.5 of an 11-inch page height (inches)
    
    % 1. Vectorized String Generation (Eliminates loops)
    EngLegend_back_low  = compose('%.3f', energy_channels(:, 1))';
    EngLegend_back_high = compose('%.3f', energy_channels(:, 2))';
    
    % 2. Create Plot Colors (Shifted to match the combined channels)
    Effplotcolor_back = winter(size(energy_channels, 1)); 
    
    % 3. Default Channel Selection & Setup Figure
    back_select = [];
    %back_select = [5, 10, 15, 20, 25];
    label_channels = ~isempty(back_select); 
    
    if isempty(back_select)
        back_select = 1:size(geo_back_EC, 1); 
    end
    
    % Create figure sized physically in inches for publication
    f5 = figure('Units', 'inches', ...
                'Position', [1, 1, fig_width_in, fig_height_in], ...
                'PaperUnits', 'inches', ...
                'PaperPosition', [0, 0, fig_width_in, fig_height_in], ...
                'PaperPositionMode', 'auto'); 
    hold on;
    
% 4. Consolidated Data Plotting
for i = 1:size(geo_back_EC, 1)
    is_sel = ismember(i, back_select);
    c_prim = [0.7 0.7 0.7 0.7]; 
    
    if is_sel 
        c_prim = Effplotcolor_back(i, :); 
    end
    
    % Plot the line
    plot(energy_midpoints, geo_back_EC(i, :), 'Color', c_prim, 'LineWidth', 1.5);
    
    % --- Label Selected Channels with Collision Protection ---
    if is_sel && label_channels
        if parttype == 1 || parttype == 2
            if i == 25
                [max_geo, max_idx] = max(geo_back_EC(i, :));
                peak_energy = energy_midpoints(max_idx);
                place_x = peak_energy * 0.72;
                place_y = max_geo * 1.1;
            else
                [max_geo, max_idx] = max(geo_back_EC(i, :));
                peak_energy = energy_midpoints(max_idx);
                place_x = peak_energy;
                place_y = max_geo * 1.4;
            end
        else
            [max_geo, max_idx] = max(geo_back_EC(i, :));
            peak_energy = energy_midpoints(max_idx);
            place_x = peak_energy;
            place_y = max_geo * 1.5;
        end
        
        % BackgroundColor box prevents overlapping curves from masking labels
        text(place_x, place_y, num2str(i), ...
            'Color', c_prim, ...
            'FontSize', textsize, ...
            'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom', ...
            'BackgroundColor', [1 1 1 0.75], ...
            'Margin', 1, ...
            'EdgeColor', 'none');
    end
end
    
    
    % 5. Apply Formatting
    set(gca, 'FontSize', textsize, 'XScale', 'log', 'YScale', 'log', 'Layer', 'top');
    ylh = ylabel('Geometric Factor (cm^2 sr)', 'FontSize', textsize);
    ylh.Units = 'normalized'; ylh.Position(1) = -0.075;
    grid on; ax = gca; ax.YMinorGrid = 'off';
    
    % Define line labels and target x-coordinates
    line_labels = {'D1 Trigger','D9 Trigger', 'Front Pen', 'Back Pen'};
    
    if parttype == 0
        set(gca, 'XTick', [0, 0.5, 1, 1.5, 2, 3, 4, 5, 6, 7, 8, 9, 10]);
        xlim([0.5, max_incident_energy]); 
        ylim([10^-4, 10^0]);
        xlabel('Kinetic Energy (MeV)', 'FontSize', textsize);
        line_x = [0.62, 5.12, 15.83, 37.41];
        title('Electron Energy Channels')
    
    elseif parttype == 1
        set(gca, 'XTick', [10, 20, 30, 50, 100, 200, 300, 500, 1000, 2000]);
        xlim([10, 2000]);
        ylim([10^-4, 10^2]);
        xlabel('Kinetic Energy (MeV)', 'FontSize', textsize);
        line_x = [14.15,52.29,68.09,102.59];
        title('Penetrating Proton Energy Channels')
    
    elseif parttype == 2
        xlim([10, 2000]);
        ylim([10^-3, 10^2]);
        xlabel('Kinetic Energy (MeV/nuc)', 'FontSize', textsize);
        line_x = [14.11, 52.02, 71.09, 106.585];
        title('Penetrating Helium Energy Channels')
    end
    xtickangle(0);
        
    % --- 1. Draw dashed vertical lines WITHOUT built-in labels ---
    xline(line_x, '--', 'LineWidth', 1.5, 'Color', [0.2 0.2 0.2]);
    
    % --- 2. Add custom rotated labels with semi-transparent white backgrounds ---
    yl = ylim;
    for k = 1:length(line_x)
        % Adding trailing spaces ('  ') provides clean padding below the top plot border
        text(line_x(k) * 0.99, yl(2), [' ' line_labels{k} ' '], ...
            'Rotation', 90, ...
            'FontSize', textsize-2, ...
            'HorizontalAlignment', 'right', ...
            'VerticalAlignment', 'bottom', ...
            'BackgroundColor', [1 1 1 0.5], ...
            'Margin', 1.5, ...
            'EdgeColor', 'none');
    end
    set(gca, 'YTick', 10.^(-10:1:10));
    hold off;
    
    % 6. Custom Legend Positioning (Adjusted for publication proportions)
    if show_legend == true
        ax_main = gca;
        set(ax_main, 'Position', [0.10, 0.18, 0.65, 0.78]); 
        
        ax_leg = axes('Position', [0.77, 0.18, 0.22, 0.78], 'Visible', 'off');
        hold(ax_leg, 'on'); 
        xlim(ax_leg, [0, 1]); 
        ylim(ax_leg, [0, 1]);
        
        N_leg = length(back_select);
        dy = min(0.08, 0.85 / max(1, N_leg - 1)); 
        y_rows = 0.90 - (0:(N_leg-1)) * dy;
        
        x_text = 0.55;
        box_offset = 0.35;
        x_rng = x_text - box_offset; 
        
        text(x_rng, 0.98, 'Penetrating', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', textsize);
        text(x_text, 0.98, 'Energy (MeV)', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', textsize);
        
        for i = 1:N_leg
            idx = back_select(i); 
            plot(x_rng, y_rows(i), 'sk', 'MarkerSize', 10, 'MarkerFaceColor', Effplotcolor_back(idx, :));
            
            fs = textsize - 3; % Fixed: 11 pt readable legend text
            tl = text(x_text - 0.04, y_rows(i), EngLegend_back_low(idx), 'HorizontalAlignment', 'right', 'FontSize', fs);
            tm = text(x_text, y_rows(i), '-', 'HorizontalAlignment', 'center', 'FontSize', fs);
            tr = text(x_text + 0.04, y_rows(i), EngLegend_back_high(idx), 'HorizontalAlignment', 'left', 'FontSize', fs);
        end
    else
        % Standardized single-plot layout when legend is hidden
        set(gca, 'Units', 'normalized', 'Position', [0.10, 0.18, 0.86, 0.78]);
    end
    
    % 7. High-Resolution Output
    plot_name = 'electrons_as_protons_FS_v6_pen';
    
    % Using bracket concatenation to join the strings
    print(gcf, [plot_name, '.png'], '-dpng', '-r300');
    exportgraphics(gcf, [plot_name, '.pdf'], 'ContentType', 'vector');
end

%% Save Total Geometric Factor and Geofactor by EC
% Save total geometric factor for range particles
analysis_type = 'range_totalGF';
filename = sprintf('%s_%s_%s_%s_%s.txt', ...
    particle_name, sim_type_name, file_number, channel_tag, analysis_type);

filename = fullfile(output_folder, filename);
fileID = fopen(filename, 'w');
for i = 1:length(energy_midpoints)
    fprintf(fileID, '%.6f,%.6f\n', energy_midpoints(i), total_geo(i));
end
fclose(fileID);

% Save geometric factor by energy channel for range particles
analysis_type = 'range_GFbyEC';
filename = sprintf('%s_%s_%s_%s_%s.txt', ...
    particle_name, sim_type_name, file_number, channel_tag, analysis_type);

filename = fullfile(output_folder, filename);
fileID = fopen(filename, 'w');
num_geo_rows = size(geo_EC, 1);
% Comma-delimited format string
formatSpec = ['%.6f', repmat(',%.6f', 1, num_geo_rows), '\n'];
for i = 1:length(energy_midpoints)
    fprintf(fileID, formatSpec, energy_midpoints(i), geo_EC(:,i)');
end
fclose(fileID);

if parttype == 1 || parttype == 2
    % Save total geometric factor for penetrating particles
    analysis_type = 'pen_totalGF';
    filename = sprintf('%s_%s_%s_%s_%s.txt', ...
        particle_name, sim_type_name, file_number, channel_tag, analysis_type);
    
    filename = fullfile(output_folder, filename);
    fileID = fopen(filename, 'w');
    for i = 1:length(energy_midpoints)
        fprintf(fileID, '%.6f,%.6f\n', energy_midpoints(i), back_total_geo(i));
    end
    fclose(fileID);
    
    % Save geometric factor by energy channel for penetrating particles
    analysis_type = 'pen_GFbyEC';
    filename = sprintf('%s_%s_%s_%s_%s.txt', ...
        particle_name, sim_type_name, file_number, channel_tag, analysis_type);
    
    filename = fullfile(output_folder, filename);
    fileID = fopen(filename, 'w');
    num_geo_rows = size(geo_back_EC, 1);
    % Comma-delimited format string
    formatSpec = ['%.6f', repmat(',%.6f', 1, num_geo_rows), '\n'];
    for i = 1:length(energy_midpoints)
        fprintf(fileID, formatSpec, energy_midpoints(i), geo_back_EC(:,i)');
    end
    fclose(fileID);
end


%% Plot counts for each energy channeldetector_threshold
%{
                f4 = figure;
                f4.Position = [0 0 1920 1080];
                hold on

                plot(1:length(energy_channels),hits_whole_EC, 'LineWidth', line_width)

                hold off
                set(gca, 'FontSize', textsize)
                ylabel('Counts', 'FontSize', textsize)
                xlabel('Energy Channel', 'FontSize', textsize)
%}

%% One file selected?
            else
                disp('Start the oneEnergyEffDist.m');  
                % Runs oneEnergyEffDistWhole for the one .txt file
                [hit_deposited_energy, hit_energy_channels, run_number, beam_number, M_energy_beam, M_non_energy_beam, back_energy_beam]...
                    = oneEnergyEffDistWhole(filename, inputfolder, energy_channels, detector_threshold, back_threshold);
                      
                hits_whole_EC = histcounts(hit_energy_channels,0.5:length(energy_channels)+0.5);
                % Get bin indices for all energy beam values for hit counts
                [~,~,beam_bin_indices] = histcounts(M_energy_beam, energy_edges);

                [M_energy_bin,energy_edges_temp,M_energy_bin_indicies] = histcounts([M_energy_beam, M_non_energy_beam],energy_edges);
                    
                if sim_type == 1
                    % Scales up simulated particles to the total number of particles
                    M_energy_bin = 2 .* M_energy_bin / (1 - cosd(source_angle));
                    
                else
                    error('Error on Sim Type')
                end
                
                hits_log = zeros(size(energy_channels,1),bins);
                geo_EC = zeros(size(energy_channels,1),bins);
                
                for channel = 1:size(energy_channels,1)
                    for particle_index = 1:length(hit_energy_channels)
                        if hit_energy_channels(particle_index) == channel
                            hits_log(channel,beam_bin_indices(particle_index))= hits_log(channel,beam_bin_indices(particle_index)) + 1;
                        end
                    end
                    % Calculates the geometric factor for each channel
                    geo_EC(channel,:) = hits_log(channel,:) ./ M_energy_bin * (4 * (pi^2) * (r_source^2));
                 end
                 hits_log_total = sum(hits_log,1);

                 %{
                 save('output_singleParticleArray.mat','output_Mult')
                 disp('output_singleParticleArray.mat');
                 x= linspace(0,120,length(energy_channels));
                 figure
                 plot(x,output_Mult)
                 ylabel('Beam Counts')
                 xlabel('Incident Energy (MeV)')
                 %}
            end
    end
    choice = menu('Choose an option', 'Exit Program', 'Load one file','Load all files','Start Run');
end
cd 'D:\MATLAB Main\Results'