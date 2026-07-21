

%% Run the eroding-asperity simulation
% First run setup_fault_geometry.m, or use run_all.m for the complete workflow.

if ~exist('project_root', 'var') || ~isfolder(project_root)
    project_root = fileparts(mfilename('fullpath'));
end
addpath(fullfile(project_root, 'tools'));
addpath(fullfile(project_root, 'hmmvp0.16'));

required_variables = {'pm', 'D_centers', 'centerz', 'gamb'};
missing_variables = {};
for variable_index = 1:numel(required_variables)
    if ~exist(required_variables{variable_index}, 'var')
        missing_variables{end + 1} = required_variables{variable_index}; %#ok<SAGROW>
    end
end
if ~isempty(missing_variables)
    error('HaywardFault:SetupRequired', ...
        'Run setup_fault_geometry.m first. Missing variables: %s', ...
        strjoin(missing_variables, ', '));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%  Input parameters for eroding asperity model

%% Asperity boundary points (add more asperities with additional entries in cell arrays Dasp, Zasp
%specify position of boundary points, Dasp is distance alopng strike (km) from the CENTER of the fault,
%and Zasp is depth

%Aspertity 1
Dasp{1} = 5+[-25 -22 -19 -15 -12 -10 -8  -6  -4 -2 0  0   -2  -4  -6 -8  -10  -12 -14 -16 -18 -20  -22 -24 -26 -32 -35 -36 -34 -32 -28 -26 -25] + 10 ;
Zasp{1} = [  3   3   3   4  4   4  6   8   14 16 18 20  21  22  21  20  20   20  21  21  22  23   22  21  20  20  18  12  11  10  7 5   3] -3;

%Aspertity 2
Dasp{2} = 5+[0   2   4  6 8 10 12 14 16 18 20 22 28 32 36 40 46 40 36 32 28 25 20 18 16 14 12 10  8  6  4  2   -1] - 7;
Zasp{2} = [13 12 11 10 8  5  5  4  3  3  3  4  6 8 10 15 18 20 20 21 22 22 22 22 22  21 20 19 18 18 18  16  14 ] - 2;

%Asperity 3
Dasp{3} = 5+[-20 -19 -15 -12 -10 -8  -6  -4 -2 0  0   -2  -4  -6 -8  -10  -12 -14 -16 -18 -20  -22 -22 ] - 15;
Zasp{3} = [ 11.5   11   11 11   12 12   13  14 16 18 20  20   20  21  21  22  23   22  21  20  20  18  14  ] - 6;


%Asperity 4
Dasp{4} = -40+[-2 2 4 6 8 12 14 12 8  6  4  2 -2];
Zasp{4} =    [12 8 6 6 6 8  10 12 15 17 17 16 13];


%% Starting size of asperities -- can scale the asperities defined above to change starting size
scale_asp(1) = 1; %scale the size of asperities defined by boundary points 
scale_asp(2) = 0.7;
scale_asp(3) = 1.25;
scale_asp(4) = 1.25;

%% Coseismic stress drop on asperities
deltaus(1) = 1.1*1.7e6;
deltaus(2) = 1.7*1.5e6;
deltaus(3) = 0.98*2.45e6;
deltaus(4) = 1.1*2.45e6;

%fault slip rate
srate = 0.008;  %m/yr

% Multiplicative factor applied to normalized asperity-radius evolution.
% A value of 1 uses the unmodified Cattania and Segall (2019) rule.
ratescale = 1;

% Number of CPU threads used for H-matrix products.
num_hmatrix_threads = 4;


%Specify calcultion times (times since earthquake)
dT = 5;
Ts = 30:dT:170;  %years


%%%%  END SETUP
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%number of asperities
num_asperities = length(Dasp);


% ---- Software configuration
% Make hmmvp available and initialize 
[gamb.hmat.id, hmatrix_nnz] = hm_mvp('init', gamb.hmat.savefn, ...
    num_hmatrix_threads);
hmatrix_cleanup = onCleanup(@() hm_mvp('cleanup', gamb.hmat.id));



%% smooth asperity boundaries to avoid weird kinks 
smooth_boundaries



%% compute coseismic slip -- assume uniform stress drop
 slip_index =  inpoly(patch_centers{1},asp_boundary{1});
 deltau = deltaus(1)*ones(size(pm,1),1);  %Pa
for k=2:num_asperities
    slip_index =  slip_index | inpoly(patch_centers{k},asp_boundary{k}); 
    deltau(inpoly(patch_centers{k},asp_boundary{k})) = deltaus(k);
end

%compute coseismic slip from imposed stress drop and rupture area
num = 1:size(pm,1);
rs = num(slip_index);
maxit = 200;
tol = 1e-6;
s = gmres(@(x)mvp(x,gamb.hmat.id,rs,rs,slip_index),-deltau(slip_index),[],tol,maxit); % solve system of equations, G*coslip = -deltau, with Generalized Minimum Residual Method (gmres)
coslip = zeros(size(pm,1),1);
coslip(slip_index)=s;

%coseismic stress change on fault
costress =  hm_mvp('mvp',gamb.hmat.id,coslip);



%coseismic moment and Mw
Mo = 3e10*sum(coslip)*pm(1,1)*pm(1,2)*10^6;
Mw = 2/3*log10(Mo*10^7) - 10.7;
fprintf('Equivalent moment magnitude: Mw %.2f\n', Mw);





%% Use Cattania rule for shrinking (Cattania and Segall, 2019)

%Cattania rule
dtau = deltaus(1);
mu = 3*10^10;  %pa
mup = mu/(1-0.25);
rc = pi*mup*srate./(4*dtau);  %m/yr

%% compute displacements due to coseismic stress change and steady loading




%plot radius of asperity as function of time (Cattania rule)
plot_Cattania
drawnow



%% Compute creep rates at time steps
compute_creep_rates

%% Save the reproducible model output used by the plotting scripts
results_dir = fullfile(project_root, 'results');
if ~isfolder(results_dir)
    mkdir(results_dir);
end
results_file = fullfile(results_dir, 'Hayward_propagation_results.mat');
save(results_file, 'Ts', 'dT', 'srate', 'nhe', 'nve', 'pm', ...
    'D_centers', 'centerz', 'Dasp', 'Zasp', 'asp_boundary', ...
    'asp_indices', 'coslip', 'costress', 'creep_rates', 'U_all', ...
    'Mo', 'Mw', 'rc', 'R', 'scale_asp', 'deltaus', 'ratescale', ...
    'num_hmatrix_threads', '-v7.3');
fprintf('Saved model results to:\n  %s\n', results_file);

clear hmatrix_cleanup

