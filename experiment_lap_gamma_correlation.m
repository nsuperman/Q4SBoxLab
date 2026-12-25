clear;
clc;
close all;

%% ============================================================
% Experiment: Statistical Correlation Between LAP and Gamma
%
% The purpose of this experiment is to investigate the
% statistical relationship between the conventional linear
% approximation probability (LAP) and the quaternary
% linear approximation criterion Gamma.
%
% A sample of random S-boxes is generated, and both criteria
% are calculated for each S-box.
%
% The following statistical characteristics are evaluated:
%   1. Pearson correlation coefficient;
%   2. Spearman rank correlation coefficient;
%   3. Mean Gamma values for each distinct LAP value.
%
% A scatter plot is used to visualize the relationship
% between LAP and Gamma.
%% ============================================================

%% ============================================================
% Parameters
%% ============================================================

N = 64;                  % S-box size: 4^3 = 64 (6-bit S-box)
Ntests = 5000;           % Number of random S-boxes

% Initialize the random number generator to ensure
% reproducibility of the experiment.
rng(1);

% Preallocate arrays for the calculated criteria.
Gamma = zeros(Ntests, 1);
Lap   = zeros(Ntests, 1);

% Store all generated S-boxes.
Boxes = cell(Ntests, 1);

%% ============================================================
% Generate Random S-boxes
%% ============================================================

fprintf('Generating %d random S-boxes of size %d...\n', ...
        Ntests, N);

% Generate all random permutations before the parallel loop.
% This ensures that the generated sample is reproducible
% independently of the parallel execution order.

for k = 1:Ntests
    Boxes{k} = randperm(N) - 1;
end

fprintf('Random S-box generation completed.\n');

%% ============================================================
% Compute Gamma and LAP
%% ============================================================

% Calculate the two cryptographic criteria for every
% generated S-box.
%
% Gamma is the maximum magnitude of the nontrivial
% quaternary linear approximation coefficients.
%
% LAP is the conventional linear approximation criterion
% implemented in the function LAP(S).

parfor k = 1:Ntests

    S = Boxes{k};

    Gamma(k) = computeGamma(S);
    Lap(k)   = LAP(S);

end

fprintf('Cryptographic criteria computed successfully.\n');

%% ============================================================
% Calculate Correlation Coefficients
%% ============================================================

% Pearson correlation measures the strength of the
% linear relationship between Gamma and LAP.

R = corrcoef(Gamma, Lap);

Pearson = R(1, 2);

% Spearman correlation measures the strength of the
% monotonic relationship between the two criteria.
%
% It is based on the ranks of the observations rather
% than their original numerical values.

Spearman = corr(Gamma, Lap, 'Type', 'Spearman');

% Display the calculated correlation coefficients.

fprintf('\n');
fprintf('=================================================\n');
fprintf('STATISTICAL CORRELATION\n');
fprintf('=================================================\n');

fprintf('Pearson correlation  = %.4f\n', Pearson);
fprintf('Spearman correlation = %.4f\n', Spearman);

fprintf('=================================================\n');

%% ============================================================
% Calculate Statistics for Each LAP Value
%% ============================================================

% Identify all distinct LAP values observed in the sample.
vals = unique(Lap);

% Preallocate arrays for the group statistics.
meanGamma = zeros(size(vals));
count     = zeros(size(vals));

% Calculate the mean Gamma value and the number of
% observations for each distinct LAP value.

for i = 1:length(vals)

    % Find all S-boxes having the current LAP value.
    idx = abs(Lap - vals(i)) < 1e-12;

    % Calculate the mean Gamma for the selected group.
    meanGamma(i) = mean(Gamma(idx));

    % Store the number of S-boxes in the group.
    count(i) = sum(idx);

end

%% ============================================================
% Prepare Figure
%% ============================================================

figure('Color', 'w', ...
       'Position', [100 100 900 620]);

hold on;

%% ============================================================
% Scatter Plot of Random S-boxes
%% ============================================================

% Each point represents one randomly generated S-box.
%
% The horizontal coordinate corresponds to LAP,
% and the vertical coordinate corresponds to Gamma.
%
% Transparency helps visualize regions with a high
% concentration of observations.

scatter(Lap, ...
        Gamma, ...
        16, ...
        'filled', ...
        'MarkerFaceColor', [0.15 0.55 0.90], ...
        'MarkerFaceAlpha', 0.25, ...
        'MarkerEdgeAlpha', 0.25);

%% ============================================================
% Mean Gamma Values
%% ============================================================

% Plot the mean Gamma value for each distinct LAP value.
% These points summarize the average behavior of Gamma
% within each LAP group.

scatter(vals, ...
        meanGamma, ...
        90, ...
        'k', ...
        'filled');

%% ============================================================
% Horizontal Bars Indicating Group Means
%% ============================================================

% Add short horizontal bars at the positions of the
% group mean values to improve their visual identification.

if numel(vals) > 1
    dx = 0.15 * min(diff(vals));
else
    dx = 0.004;
end

for i = 1:length(vals)

    plot([vals(i)-dx, vals(i)+dx], ...
         [meanGamma(i), meanGamma(i)], ...
         'k', ...
         'LineWidth', 2);

end

%% ============================================================
% Display the Number of Observations in Each Group
%% ============================================================

% Annotate each LAP group with the number of S-boxes
% belonging to that group.

for i = 1:length(vals)

    text(vals(i), ...
         max(Gamma) + 0.015, ...
         sprintf('n=%d', count(i)), ...
         'HorizontalAlignment', 'center', ...
         'FontSize', 11);

end

%% ============================================================
% Figure Formatting
%% ============================================================

xlabel('Linear approximation probability (LAP)', ...
       'FontSize', 14);

ylabel('\Gamma', ...
       'FontSize', 14);

grid on;
box on;

set(gca, ...
    'FontSize', 13, ...
    'LineWidth', 1.2);

% Set axis limits based on the observed data.
xlim([min(vals)-0.015, max(vals)+0.015]);

ylim([min(Gamma)-0.03, max(Gamma)+0.05]);

%% ============================================================
% Legend
%% ============================================================

legend({'Random S-boxes', ...
        'Mean \Gamma'}, ...
        'Location', 'northwest');

%% ============================================================
% Display Correlation Coefficients on the Figure
%% ============================================================

% Add a text box containing the Pearson and Spearman
% correlation coefficients.

txt = sprintf(['Pearson = %.3f\n' ...
               'Spearman = %.3f'], ...
               Pearson, ...
               Spearman);

annotation('textbox', ...
          [0.73 0.14 0.18 0.10], ...
          'String', txt, ...
          'FitBoxToText', 'on', ...
          'BackgroundColor', 'white', ...
          'EdgeColor', [0.6 0.6 0.6], ...
          'FontSize', 12);

hold off;

%% ============================================================
% Export Figure
%% ============================================================

% Save the figure as a vector PDF file suitable for
% inclusion in a scientific publication.

exportgraphics(gcf, ...
    'LAP_vs_Gamma.pdf', ...
    'ContentType', 'vector');

% Save a high-resolution PNG version.

exportgraphics(gcf, ...
    'LAP_vs_Gamma.png', ...
    'Resolution', 600);

fprintf('\nFigures successfully exported.\n');
fprintf('  LAP_vs_Gamma.pdf\n');
fprintf('  LAP_vs_Gamma.png\n');
