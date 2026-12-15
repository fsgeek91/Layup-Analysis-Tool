function [] = validate_moduli()
%   Regression checks for coupled and uncoupled laminate moduli.
%
%   RUN THIS FUNCTION FROM THE REPOSITORY ROOT:
%   >> addpath('validation'); validate_moduli
%
%   Analysis files are written to a temporary directory.
%
%   Layup Analysis Tool 5.2.1 Copyright Louis Vallance 2026
%
%% - DO NOT EDIT BELOW LINE
%__________________________________________________________________________
%%
originalPath = path;
pathCleanup = onCleanup(@() path(originalPath));
outputLocation = tempname;
mkdir(outputLocation)

%% USE CASE Ia: FREE TO BEND AND HELD FLAT
settings = struct('job_name', 'moduli_coupled', 'material', {{[2e5, 7e4, 5e3, 0.3, 1e-5, 1e-5, 2e-3, 2e-3]}},...
    'stacking_sequence', [45.0, 90.0], 'ply_thickness', 0.1, 'symmetric_layup', false, 'output_location', {{outputLocation, false}});
[moduli, report, A, B, D] = runAnalysis(settings);
t = 2.0*settings.ply_thickness;

% Apply unit average stresses, eliminating free curvatures by moment equilibrium.
free = getConstants((A - B*(D\B))\(t*eye(3.0)));
flat = getConstants(A\(t*eye(3.0)));
assert(free(1.0) < flat(1.0), 'The test layup must exhibit extension-bending coupling.');
assert(isequal(moduli{1.0}.Properties.RowNames, {'FREE_TO_BEND'; 'HELD_FLAT'}), 'Incorrect extensional row labels.');
checkValues(moduli{1.0}, [free; flat]);
assert(isempty(moduli{2.0}), 'Coupled layups must omit bending moduli.');
extFormat = '%s\nEXT = %g\nEYT = %g\nGXYT = %g\nNUXYT = %g\nNUYXT = %g\n';
assert(contains(report, sprintf(extFormat, 'Equivalent extensional moduli (free to bend, M = 0):', moduli{1.0}{1.0, :})), 'Incorrect free-to-bend report.');
assert(contains(report, sprintf(extFormat, 'Equivalent extensional moduli (held flat, kappa = 0):', moduli{1.0}{2.0, :})), 'Incorrect held-flat report.');
assert(contains(report, 'full ABD matrix'), 'The coupling note is missing.');

%% RETAIN THE ORIGINAL OUTPUT FOR A FULLY SPECIFIED SYMMETRIC LAYUP
settings.job_name = 'moduli_uncoupled';
settings.stacking_sequence = [45.0, 90.0, 90.0, 45.0];
[moduli, report, A, ~, D] = runAnalysis(settings);
t = 4.0*settings.ply_thickness;
assert(isequal(moduli{1.0}.Properties.RowNames, moduli{2.0}.Properties.RowNames, {'MODULUS'}), 'Incorrect symmetric row labels.');
assert(isequal(moduli{2.0}.Properties.VariableNames, {'E_X_B', 'E_Y_B', 'G_XY_B', 'NU_XY_B', 'NU_YX_B'}), 'Incorrect bending columns.');
checkValues(moduli{1.0}, getConstants(A\(t*eye(3.0))));
checkValues(moduli{2.0}, getConstants(D\((t^3.0/12.0)*eye(3.0))));
bendFormat = 'Equivalent bending moduli:\nEXB = %g\nEYB = %g\nGXYB = %g\nNUXYB = %g\nNUYXB = %g\n';
assert(contains(report, sprintf(extFormat, 'Equivalent extensional moduli:', moduli{1.0}{1.0, :})), 'Incorrect symmetric extensional report.');
assert(contains(report, sprintf(bendFormat, moduli{2.0}{1.0, :})), 'Incorrect symmetric bending report.');
assert(~contains(report, 'full ABD matrix'), 'Unexpected coupling note for a symmetric layup.');

fprintf('[PASS] Equivalent moduli: free to bend, held flat, symmetric layup, MAT file and text report\n');
fprintf('-> Validation output: %s\n', outputLocation);
end

%% CHECK BOTH PUBLIC OUTPUTS AND EXTRACT THE STIFFNESS MATRICES
function [moduli, report, A, B, D] = runAnalysis(settings)
result = abd.main(settings);
moduli = result.EQ_MODULI;
assert(isequal(size(moduli), [1.0, 2.0]), 'Incorrect equivalent moduli dimensions.');
assert(isequal(moduli{1.0}.Properties.VariableNames, {'E_X_T', 'E_Y_T', 'G_XY_T', 'NU_XY_T', 'NU_YX_T'}), 'Incorrect extensional columns.');
folder = fullfile(settings.output_location{1.0}, settings.job_name);
saved = load(fullfile(folder, 'output.mat'), 'EQ_MODULI');
assert(isequal(saved.EQ_MODULI, moduli), 'Saved and returned equivalent moduli differ.');
report = strrep(fileread(fullfile(folder, 'summary.log')), char(13.0), '');
A = result.ABD(1.0:3.0, 1.0:3.0);
B = result.ABD(1.0:3.0, 4.0:6.0);
D = result.ABD(4.0:6.0, 4.0:6.0);
end

%% GET ENGINEERING CONSTANTS FROM THREE UNIT LOAD CASES
function [values] = getConstants(response)
values = [1.0./diag(response)', -response(2.0, 1.0)/response(1.0, 1.0), -response(1.0, 2.0)/response(2.0, 2.0)];
end

%% COMPARE EACH MODULUS AND POISSON'S RATIO
function [] = checkValues(actual, expected)
actual = table2array(actual);
assert(isequal(size(actual), size(expected)), 'Incorrect moduli table dimensions.');
assert(all(abs(actual(:) - expected(:)) <= 1e-10*max(1.0, abs(expected(:)))), 'Incorrect equivalent moduli.');
end
