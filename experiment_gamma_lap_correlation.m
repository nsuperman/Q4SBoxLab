
clear;
clc;
close all;

%% ============================================================
% Experiment parameters
%% ============================================================

Ntests = 1000;          % Number of random S-boxes
N = 256;                % S-box size: 256 = 4^4

% Preallocate arrays for the computed metrics.
Gamma = zeros(Ntests, 1);
Lap = zeros(Ntests, 1);

% Cell array for storing the generated S-boxes.
Boxes = cell(Ntests, 1);

% Initialize the random number generator to ensure reproducibility.
% The same sequence of random S-boxes will be generated on each run.
rng(1);

%% ============================================================
% Generation of random S-boxes
%% ============================================================

fprintf('Generating %d random S-boxes...\n', Ntests);

% Generate all random permutations before entering the parallel loop.
% This ensures that the generated data do not depend on the
% configuration of the parallel computing environment.
for k = 1:Ntests

    % Generate a random permutation of integers from 0 to N-1.
    % Subtracting 1 converts MATLAB's 1-based permutation values
    % into the required S-box representation.
    Boxes{k} = randperm(N) - 1;

end

fprintf('S-box generation completed.\n');

%% ============================================================
% Computation of Gamma and LAP
%% ============================================================

fprintf('Computing Gamma and LAP for all random S-boxes...\n');

% Evaluate the two metrics independently for each S-box.
% Parallel execution is used to reduce the computation time.
parfor k = 1:Ntests

    S = Boxes{k};

    % Compute the maximum modulus of the nontrivial
    % quaternary linear approximation coefficients.
    Gamma(k) = computeGamma(S);

    % Compute the Linear Approximation Probability (LAP).
    Lap(k) = LAP(S);

end

fprintf('Metric computation completed.\n');

%% ============================================================
% Correlation analysis
%% ============================================================

% Compute the Pearson correlation coefficient.
% Rpearson is a 2-by-2 correlation matrix; its off-diagonal
% element represents the correlation between Gamma and LAP.
Rpearson = corrcoef(Gamma, Lap);

% Compute the Spearman rank correlation coefficient.
% This measures the strength of a monotonic relationship
% between the two metrics.
Rspearman = corr(Gamma, Lap, 'Type', 'Spearman');

fprintf('\n');
fprintf('=============================================\n');
fprintf('Pearson correlation  = %.4f\n', Rpearson(1, 2));
fprintf('Spearman correlation = %.4f\n', Rspearman);
fprintf('=============================================\n');

%% ============================================================
% Scatter plot: Gamma versus LAP
%% ============================================================

figure;

% Each point corresponds to one randomly generated S-box.
% The horizontal axis represents LAP, while the vertical axis
% represents the proposed metric Gamma.
scatter(Lap, Gamma, 10, 'filled');

xlabel('LAP');
ylabel('\Gamma');

grid on;
box on;

title('Relationship between LAP and the proposed metric');

%% ============================================================
% Search for identical LAP values with different Gamma values
%% ============================================================

% Identify distinct LAP values in the experimental sample.
vals = unique(Lap);

fprintf('\n');
fprintf('Examples having identical LAP but different Gamma:\n');
fprintf('=============================================================\n');
fprintf('%10s %12s %12s\n', 'LAP', 'Gamma min', 'Gamma max');
fprintf('=============================================================\n');

shown = 0;

% Examine each distinct LAP value.
for i = 1:length(vals)

    % Find all S-boxes whose LAP values coincide with the
    % current value, allowing for a small numerical tolerance.
    idx = find(abs(Lap - vals(i)) < 1e-12);

    % At least two S-boxes are required for a comparison.
    if numel(idx) >= 2

        % Extract the corresponding Gamma values.
        g = Gamma(idx);

        % Report cases where the range of Gamma values
        % exceeds the prescribed threshold.
        if max(g) - min(g) > 0.05

            fprintf('%10.4f %12.4f %12.4f\n', ...
                vals(i), min(g), max(g));

            shown = shown + 1;

            % Display no more than 15 examples.
            if shown >= 15
                break;
            end

        end

    end

end

%% ============================================================
% Distribution of Gamma values
%% ============================================================

figure;

% Plot the empirical distribution of the proposed metric.
histogram(Gamma, 30);

xlabel('\Gamma');
ylabel('Frequency');

grid on;
box on;

title('Distribution of \Gamma');

%% ============================================================
% Distribution of LAP values
%% ============================================================

figure;

% Plot the empirical distribution of LAP.
histogram(Lap, 30);

xlabel('LAP');
ylabel('Frequency');

grid on;
box on;

title('Distribution of LAP');
