% Setup script for YALMIP and SeDuMi
% This script adds the necessary paths and installs SeDuMi.

% Define paths
baseDir = fileparts(mfilename('fullpath')); % Directory where this script is located
toolboxDir = fullfile(baseDir, 'Toolbox');
yalmipDir = fullfile(toolboxDir, 'YALMIP');
sedumiDir = fullfile(toolboxDir, 'SeDuMi');

fprintf('---------------------------------------------------\n');
fprintf('Setting up YALMIP and SeDuMi...\n');
fprintf('---------------------------------------------------\n');

% 1. Setup YALMIP
if exist(yalmipDir, 'dir')
    fprintf('[YALMIP] Directory found: %s\n', yalmipDir);
    addpath(genpath(yalmipDir));
    fprintf('[YALMIP] Paths added.\n');
else
    fprintf('[YALMIP] Error: Directory not found at %s\n', yalmipDir);
end

% 2. Setup SeDuMi
if exist(sedumiDir, 'dir')
    fprintf('[SeDuMi] Directory found: %s\n', sedumiDir);
    addpath(sedumiDir);
    fprintf('[SeDuMi] Path added.\n');
    
    % Check if SeDuMi is compiled/installed
    % We try to run install_sedumi if not already working
    currentDir = pwd;
    try
        cd(sedumiDir);
        if exist('install_sedumi.m', 'file')
            fprintf('[SeDuMi] Running install_sedumi (this may take a moment)...\n');
            install_sedumi;
            fprintf('[SeDuMi] Installation complete.\n');
        else
            fprintf('[SeDuMi] Warning: install_sedumi.m not found in %s\n', sedumiDir);
        end
    catch ME
        fprintf('[SeDuMi] Error during installation: %s\n', ME.message);
    end
    cd(currentDir); % Return to original directory
else
    fprintf('[SeDuMi] Error: Directory not found at %s\n', sedumiDir);
end

% Save paths
try
    savepath;
    fprintf('Paths saved permanently.\n');
catch
    fprintf('Warning: Could not save paths (permission denied?). You may need to run this script again after restart.\n');
end

fprintf('---------------------------------------------------\n');
fprintf('Setup Complete.\n');
fprintf('To verify, type "yalmiptest" in the Command Window.\n');
