%% Add the source folders to the MATLAB path
root = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root, 'src')), fullfile(root, 'studies'), fullfile(root, 'examples'));
if ~exist('lambertMR', 'file')
    warning('setup:lambertMR', 'lambertMR.m is missing. Put it in src/core (see README).');
end
