clear;
clc;

%% ============================================================
%  Random S-box Experiments: Evaluation of Gamma
% =============================================================
% This script performs experiments with randomly generated
% bijective S-boxes of different sizes.
%
% For each S-box, the maximum magnitude of the complex
% quaternary linear approximation coefficient is computed
% using the function computeGamma().
%
% The experiment is repeated several times for each S-box
% size. The resulting Gamma values are then summarized using
% descriptive statistics and visualized as histograms.
% =============================================================

% Initialize the random number generator using the current time.
rng('shuffle');

%% ============================================================
%  Experiment Parameters
% =============================================================

% S-box sizes.
% For quaternary S-boxes, these sizes correspond to:
% N = 4^n, where n = 2, 3, and 4, respectively.
sizes = [16 64 256];

% Number of independent experiments for each S-box size.
numExperiments = 10;

%% ============================================================
%  Parallel Pool Initialization
% =============================================================

% Start a parallel pool if one is not already running.
% Parallel execution is used to accelerate the experiments.
if isempty(gcp('nocreate'))
    parpool;
end

%% ============================================================
%  Main Experimental Loop
% =============================================================

% Perform experiments for each specified S-box size.
for s = 1:length(sizes)

    N = sizes(s);

    fprintf('\n');
    fprintf('=====================================\n');
    fprintf('S-box size = %d\n', N);
    fprintf('Experiments = %d\n', numExperiments);
    fprintf('=====================================\n');

    % Preallocate the array for storing Gamma values.
    Gamma = zeros(numExperiments, 1);

    %% --------------------------------------------------------
    %  Random S-box Generation and Gamma Evaluation
    % ---------------------------------------------------------

    % Each parallel iteration generates an independent random
    % permutation and evaluates its Gamma value.
    parfor k = 1:numExperiments

        % Generate a uniformly random permutation of
        % the integers 0, 1, ..., N-1.
        %
        % Subtracting 1 converts MATLAB's indexing convention
        % (1, ..., N) to the required S-box representation
        % (0, ..., N-1).
        S = randperm(N) - 1;

        % Compute the maximum magnitude of the complex
        % quaternary linear approximation coefficient.
        Gamma(k) = computeGamma(S);

        % Display the current experiment index.
        disp(k);

    end

    %% ========================================================
    %  Statistical Analysis
    % =========================================================

    % Calculate descriptive statistics of the obtained
    % Gamma values.
    meanGamma = mean(Gamma);
    stdGamma  = std(Gamma);
    minGamma  = min(Gamma);
    maxGamma  = max(Gamma);

    fprintf('\nResults:\n');
    fprintf('Mean = %.6f\n', meanGamma);
    fprintf('Std  = %.6f\n', stdGamma);
    fprintf('Min  = %.6f\n', minGamma);
    fprintf('Max  = %.6f\n', maxGamma);

    %% --------------------------------------------------------
    %  Approximate 95% Confidence Interval
    % ---------------------------------------------------------

    % Estimate the 95% confidence interval for the population
    % mean using the normal approximation.
    %
    % The standard error is calculated as:
    % SE = std(Gamma) / sqrt(numExperiments).
    %
    % The factor 1.96 corresponds to the 97.5th percentile
    % of the standard normal distribution.
    ci = 1.96 * stdGamma / sqrt(numExperiments);

    fprintf('95%% CI = [%.6f ; %.6f]\n', ...
        meanGamma - ci, meanGamma + ci);

    %% ========================================================
    %  Histogram Visualization
    % =========================================================

    % Plot the empirical distribution of Gamma values.
    figure;

    histogram(Gamma, 30);

    grid on;

    title(sprintf('Random %d-element S-boxes (%d experiments)', ...
        N, numExperiments));

    xlabel('\Gamma(S)');
    ylabel('Frequency');

end
