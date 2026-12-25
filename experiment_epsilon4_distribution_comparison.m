
clear;
clc;
close all;

%% ============================================================
% Experiment: Comparison of Empirical Distributions of
% Quaternary Linear Approximation Coefficients
%
% This experiment compares the empirical cumulative distribution
% functions (ECDFs) of the magnitudes of quaternary linear
% approximation coefficients for two S-boxes.
%
% Unlike Gamma, which characterizes only the maximum coefficient
% magnitude, the empirical distribution provides information
% about the entire set of nontrivial coefficients.
%
% The zero masks are excluded:
%       a = 0, b = 0.
%
% Therefore, each S-box contributes (N - 1)^2 coefficient
% magnitudes to the empirical distribution.
%% ============================================================

%% ============================================================
% Define Two S-boxes
%% ============================================================

% First S-box.
S1 = [...
     0 10  1 12  9 13  6  2 ...
    15  8  3 14  5 11  7  4];

% Second S-box.
S2 = [...
     7 12  5  3  2  6  8  4 ...
     0 11 15 14 10  9 13  1];

%% ============================================================
% Validate the S-boxes
%% ============================================================

% Both S-boxes must have the same size and represent
% permutations of the set {0, 1, ..., N-1}.

N = numel(S1);

assert(numel(S2) == N, ...
    'The two S-boxes must have the same size.');

assert(isequal(sort(S1), 0:N-1), ...
    'S1 must be a permutation of 0:N-1.');

assert(isequal(sort(S2), 0:N-1), ...
    'S2 must be a permutation of 0:N-1.');

% The quaternary representation requires the S-box size
% to be an integer power of four.

n = round(log(N) / log(4));

assert(4^n == N, ...
    'The S-box size must be an integer power of four.');

%% ============================================================
% Compute All Nontrivial |epsilon_4(a,b)| Values
%% ============================================================

% Calculate the magnitudes of all nontrivial quaternary
% linear approximation coefficients for each S-box.

E1 = allEpsilon4(S1);
E2 = allEpsilon4(S2);

%% ============================================================
% Calculate the Maximum Coefficient Magnitudes
%% ============================================================

% Gamma is the maximum magnitude among all nontrivial
% quaternary linear approximation coefficients.

Gamma1 = max(E1);
Gamma2 = max(E2);

fprintf('S-box 1:\n');
fprintf('Gamma = %.6f\n', Gamma1);
fprintf('Number of coefficients = %d\n\n', numel(E1));

fprintf('S-box 2:\n');
fprintf('Gamma = %.6f\n', Gamma2);
fprintf('Number of coefficients = %d\n\n', numel(E2));

%% ============================================================
% Compute Empirical Cumulative Distribution Functions
%% ============================================================

% The empirical cumulative distribution function describes
% the proportion of coefficient magnitudes not exceeding
% a given threshold.

[x1, f1] = ecdf(E1);
[x2, f2] = ecdf(E2);

%% ============================================================
% Plot the Empirical Cumulative Distribution Functions
%% ============================================================

figure;
hold on;

% Plot the ECDF of the first S-box.
plot(x1, f1, 'LineWidth', 2);

% Plot the ECDF of the second S-box.
plot(x2, f2, 'LineWidth', 2);

grid on;
box on;

xlabel('|\epsilon_4(a,b)|');
ylabel('Empirical cumulative probability');

title('Distribution of Quaternary Linear Approximation Coefficients');

legend(...
    sprintf('S-box 1 (\\Gamma = %.2f)', Gamma1), ...
    sprintf('S-box 2 (\\Gamma = %.2f)', Gamma2), ...
    'Location', 'southeast');

hold off;


%% ============================================================
% Local Function: Compute All |epsilon_4(a,b)| Values
%% ============================================================

function E = allEpsilon4(S)

    % Determine the number of elements in the S-box.
    N = numel(S);

    % Determine the number of quaternary coordinates.
    n = round(log(N) / log(4));

    % Construct the set Z_4^n.
    % Each integer from 0 to N-1 is represented by an n-digit
    % base-4 vector, with the most significant digit first.

    Z4 = zeros(N, n);

    for x = 0:N-1

        t = x;

        for k = n:-1:1
            Z4(x+1, k) = mod(t, 4);
            t = floor(t / 4);
        end

    end

    % Preallocate the vector of coefficient magnitudes.
    % The zero input and output masks are excluded.
    E = zeros((N-1)^2, 1);

    cnt = 1;

    % Iterate over all nonzero input masks a.
    for a = 1:N-1

        av = Z4(a+1, :);

        % Iterate over all nonzero output masks b.
        for b = 1:N-1

            bv = Z4(b+1, :);

            % Count the occurrences of each possible value
            % of the quaternary expression r(x).
            counts = zeros(1, 4);

            % Evaluate:
            %
            % r(x) = <a,x>_4 + <b,S(x)>_4 (mod 4),
            %
            % where the scalar products are calculated
            % modulo four.

            for x = 0:N-1

                xv = Z4(x+1, :);
                sv = Z4(S(x+1)+1, :);

                ax = mod(sum(av .* xv), 4);
                bs = mod(sum(bv .* sv), 4);

                r = mod(ax + bs, 4);

                counts(r+1) = counts(r+1) + 1;

            end

            % Convert the occurrence counts into probabilities:
            %
            % P(j) = Pr[r(x) = j], j = 0,1,2,3.

            P = counts / N;

            % Calculate the complex quaternary coefficient:
            %
            % epsilon_4(a,b) =
            % P(0) + i*P(1) - P(2) - i*P(3).
            %
            % This corresponds to the fourth root of unity
            % representation:
            % 1, i, -1, -i.

            eps4 = P(1) ...
                 + 1i * P(2) ...
                 - P(3) ...
                 - 1i * P(4);

            % Store the magnitude of the coefficient.
            E(cnt) = abs(eps4);

            cnt = cnt + 1;

        end

    end

end
