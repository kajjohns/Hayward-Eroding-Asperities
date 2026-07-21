%%This script builds the h-matrix if requested and if the H-matrix file
%%does not already exist

% Use H-matrix compression as implemented in hmmvp
global gamb;
gamb.use = 1;
gamb.hmat.use = 1;


% Element-wise relative error of approximation. Should be ~ RelTol in the
% ODE integration.
gamb.hmat.rerr = 1e-2;


% Directory to which to save H-mat for future use:
dr = project_root;

% H-matrix file name. Probably should not modify.
fn_dec = sprintf('nhe%dnve%dhmat%drerr%3.2f',...
       nhe,nve,gamb.hmat.use,log10(gamb.hmat.rerr));

gamb.hmat.savefn = sprintf('%s/Hmat_%s.dat',dr,fn_dec);
% Determine if we already have an H-matrix file for this geometry and
% requested error.
makeG = isempty(dir(gamb.hmat.savefn));




if makeG && build_hmatrix
    % Make stress-slip matrix, stressG, such that stress = stressG*slip.
    CalcGss('Make',pm,nhe,nve,gamb.hmat.rerr,gamb.hmat.savefn);
elseif makeG
    error('HaywardFault:MissingHMatrix', ...
        ['Required H-matrix not found:\n  %s\n' ...
         'Obtain the precomputed file from the associated Zenodo record, ' ...
         'or set build_hmatrix = true in setup_fault_geometry.m.'], ...
        gamb.hmat.savefn);
end
