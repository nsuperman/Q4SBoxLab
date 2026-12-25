
clear;
clc;
close all;

%% ============================================================
% Experiment: Searching for S-boxes with Equal LAP
% and Maximally Different Gamma Values
%
% The purpose of this experiment is to find two random S-boxes
% having the same LAP value but substantially different Gamma
% values.
%
% Such a pair demonstrates that LAP and Gamma characterize
% different aspects of the cryptographic properties of an S-box.
%
% Gamma is computed using the quaternary linear approximation
% framework, whereas LAP is computed using the conventional
% linear approximation criterion implemented in LAP(S).
%% ============================================================

%% ============================================================
% Parameters
%% ============================================================

N = 16;                   % Number of elements in each S-box
Ntests = 5000;            % Number of random S-boxes to generate

% Initialize the random number generator to ensure reproducibility.
rng(1);

% Preallocate arrays for the calculated cryptographic criteria.
Gamma = zeros(Ntests, 1);
Lap   = zeros(Ntests, 1);

% Each cell stores one randomly generated S-box.
Boxes = cell(Ntests, 1);

fprintf('Generating %d random S-boxes of size %d...\n', ...
        Ntests, N);

%% ============================================================
% Generate Random S-boxes
%% ============================================================

% Generate all random permutations before entering the parallel
% loop. This makes the experiment reproducible independently
% of the parallel execution order.

for k = 1:Ntests
    Boxes{k} = randperm(N) - 1;
end

fprintf('Random S-box generation completed.\n');

%% ============================================================
% Compute Gamma and LAP
%% ============================================================

% Evaluate both criteria for every generated S-box.
% The calculations are performed in parallel.

parfor k = 1:Ntests

    S = Boxes{k};

    % Compute the maximum magnitude of the nontrivial
    % quaternary linear approximation coefficients.
    Gamma(k) = computeGamma(S);

    % Compute the conventional linear approximation criterion.
    Lap(k) = LAP(S);

end

fprintf('Cryptographic criteria computed successfully.\n');

%% ============================================================
% Search for the Best Counterexample
%% ============================================================

% Identify all distinct LAP values observed in the experiment.
vals = unique(Lap);

% Initialize variables used to store the best pair of S-boxes.
bestDiff = -inf;

bestLap = NaN;

bestGammaMin = NaN;
bestGammaMax = NaN;

bestBoxMin = [];
bestBoxMax = [];

% For each LAP value, find the minimum and maximum Gamma values
% among all S-boxes having that LAP value.

for i = 1:length(vals)

    % Find all S-boxes with the current LAP value.
    idx = find(abs(Lap - vals(i)) < 1e-12);

    % At least two S-boxes are required to form a pair.
    if numel(idx) < 2
        continue;
    end

    % Determine the minimum and maximum Gamma values.
    [gmin, p1] = min(Gamma(idx));
    [gmax, p2] = max(Gamma(idx));

    % Calculate the difference between the two Gamma values.
    currentDiff = gmax - gmin;

    % Update the best pair if a larger difference is found.
    if currentDiff > bestDiff

        bestDiff = currentDiff;

        bestLap = vals(i);

        bestGammaMin = gmin;
        bestGammaMax = gmax;

        % Store the corresponding S-boxes.
        bestBoxMin = Boxes{idx(p1)};
        bestBoxMax = Boxes{idx(p2)};

    end

end

%% ============================================================
% Display the Results
%% ============================================================

fprintf('\n');
fprintf('===============================================================\n');
fprintf('BEST COUNTEREXAMPLE\n');
fprintf('===============================================================\n');

if isempty(bestBoxMin)

    fprintf('No pair of S-boxes with a common LAP value was found.\n');

else

    fprintf('Common LAP       : %.6f\n', bestLap);
    fprintf('Minimum Gamma    : %.6f\n', bestGammaMin);
    fprintf('Maximum Gamma    : %.6f\n', bestGammaMax);
    fprintf('Gamma difference : %.6f\n', bestDiff);

    fprintf('\n');
    fprintf('===============================================================\n');
    fprintf('S-box with MINIMUM Gamma\n');
    fprintf('===============================================================\n');

    disp(bestBoxMin);

    fprintf('\n');
    fprintf('===============================================================\n');
    fprintf('S-box with MAXIMUM Gamma\n');
    fprintf('===============================================================\n');

    disp(bestBoxMax);

    %% ========================================================
    % Independent Recalculation of the Selected Criteria
    %% ========================================================

    % Recalculate LAP and Gamma for both selected S-boxes.
    % This step checks that the stored results are consistent
    % with direct evaluation of the corresponding functions.

    fprintf('\n');
    fprintf('===============================================================\n');
    fprintf('VERIFICATION\n');
    fprintf('===============================================================\n');

    fprintf('\nS-box with MINIMUM Gamma:\n');
    fprintf('LAP   = %.6f\n', LAP(bestBoxMin));
    fprintf('Gamma = %.6f\n', computeGamma(bestBoxMin));

    fprintf('\nS-box with MAXIMUM Gamma:\n');
    fprintf('LAP   = %.6f\n', LAP(bestBoxMax));
    fprintf('Gamma = %.6f\n', computeGamma(bestBoxMax));

    fprintf('\n');
    fprintf('===============================================================\n');

end
