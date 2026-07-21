%% Set up the Hayward fault geometry and H-matrix configuration
% Run this script from any directory. Variables are left in the workspace for
% run_Hayward_propagation.m.

project_root = fileparts(mfilename('fullpath'));
addpath(fullfile(project_root, 'tools'));
addpath(fullfile(project_root, 'hmmvp0.16'));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% User input

% Designate number of slip patches (elements)
nhe = 400;  % number of elements along strike
nve = 100;  % number of elements down dip


% Geometry -- standard Okada definitions
dip=90;  %dip angle (degrees)e
length_fault = 80;  %length of fault along strike
W = 25;  %down-dip width of fault (km)

strike = 0;  %strike of fault (degrees)
centerx = 0;  %x-position of center of bottom edge of fault
centery = 0;  %y-position of center of bottom edge of fault

% Build the H-matrix if it is not already available. This is expensive and
% only needs to be done once for a given patch/fault geometry.
build_hmatrix = false;


%% End of input
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%make rectangular fault patch geometry 
make_fault_patches

%build h-matrix file, if requested
prepare_Hmat
