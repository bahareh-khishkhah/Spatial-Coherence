% Reproduce the spatial-similarity figures in base MATLAB R2019b+.
root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'matlab'));
inputCSV=fullfile(root,'data','sensor_data_Linear_Top.csv');
if ~exist(inputCSV,'file')
    inputCSV=fullfile(root,'data','raw_sensor_data_Linear_Top.csv');
end
if ~exist(inputCSV,'file')
    error('Copy your 256x1207 CSV to data/ before running run_all.m');
end
R=run_analysis(inputCSV,fullfile(root,'results'));
disp('Finished. See results/figures and results/*.csv.');
