
clear;
clc;
close all;

%% ============================================================
% Experiment: Visual Comparison of LAT and QLAT Matrices
%
% This experiment compares the structures of conventional
% linear approximation tables (LAT) and quaternary linear
% approximation tables (QLAT) for two S-boxes.
%
% Four heatmaps are constructed:
%   1. LAT of S-box S1;
%   2. QLAT of S-box S1;
%   3. LAT of S-box S2;
%   4. QLAT of S-box S2.
%
% The trivial input and output masks are excluded from
% all four matrices.
%
% A common color scale is used to facilitate visual
% comparison of the absolute values of the corresponding
% coefficients.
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

% Both S-boxes must have the same size.
N = numel(S1);

assert(numel(S2) == N, ...
    'The two S-boxes must have the same size.');

% Verify that both S-boxes are permutations of {0,...,N-1}.
assert(isequal(sort(S1), 0:N-1), ...
    'S1 must be a permutation of 0:N-1.');

assert(isequal(sort(S2), 0:N-1), ...
    'S2 must be a permutation of 0:N-1.');

% Verify that N is a power of two for the binary LAT.
nBinary = round(log2(N));

assert(2^nBinary == N, ...
    'The S-box size must be a power of two.');

% Verify that N is a power of four for the quaternary QLAT.
nQuaternary = round(log(N) / log(4));

assert(4^nQuaternary == N, ...
    'The S-box size must be a power of four.');

%% ============================================================
% Compute LAT and QLAT Matrices
%% ============================================================

% Calculate the conventional linear approximation tables.
LAT1 = LATmatrix(S1);
LAT2 = LATmatrix(S2);

% Calculate the quaternary linear approximation tables.
%
% QLATmatrix returns the magnitudes of the complex
% quaternary linear approximation coefficients.

QLAT1 = QLATmatrix(S1);
QLAT2 = QLATmatrix(S2);

%% ============================================================
% Remove Trivial Input and Output Masks
%% ============================================================

% The first row and first column correspond to zero masks.
% Remove them to retain only nontrivial mask combinations.

LAT1  = LAT1(2:end, 2:end);
LAT2  = LAT2(2:end, 2:end);

QLAT1 = QLAT1(2:end, 2:end);
QLAT2 = QLAT2(2:end, 2:end);

%% ============================================================
% Determine a Common Color Scale
%% ============================================================

% Find the maximum coefficient magnitude across all four
% matrices.
%
% The same color scale is used in every heatmap to make
% the visual comparison consistent.

mx = max([...
    LAT1(:);
    LAT2(:);
    QLAT1(:);
    QLAT2(:)]);

%% ============================================================
% Create Figure and Tiled Layout
%% ============================================================

figure('Color', 'w', ...
       'Position', [100 100 1200 850]);

% Arrange the four heatmaps in a 2-by-2 layout.
t = tiledlayout(2, 2, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

%% ============================================================
% LAT of S-box S1
%% ============================================================

nexttile;

imagesc(LAT1);

axis image;

title('LAT ($S_1$)', ...
    'Interpreter', 'latex');

xlabel('Output mask');
ylabel('Input mask');

set(gca, ...
    'XTick', 1:N-1, ...
    'YTick', 1:N-1, ...
    'FontSize', 11);

caxis([0 mx]);

%% ============================================================
% QLAT of S-box S1
%% ============================================================

nexttile;

imagesc(QLAT1);

axis image;

title('QLAT ($S_1$)', ...
    'Interpreter', 'latex');

xlabel('Output mask');
ylabel('Input mask');

set(gca, ...
    'XTick', 1:N-1, ...
    'YTick', 1:N-1, ...
    'FontSize', 11);

caxis([0 mx]);

%% ============================================================
% LAT of S-box S2
%% ============================================================

nexttile;

imagesc(LAT2);

axis image;

title('LAT ($S_2$)', ...
    'Interpreter', 'latex');

xlabel('Output mask');
ylabel('Input mask');

set(gca, ...
    'XTick', 1:N-1, ...
    'YTick', 1:N-1, ...
    'FontSize', 11);

caxis([0 mx]);

%% ============================================================
% QLAT of S-box S2
%% ============================================================

nexttile;

imagesc(QLAT2);

axis image;

title('QLAT ($S_2$)', ...
    'Interpreter', 'latex');

xlabel('Output mask');
ylabel('Input mask');

set(gca, ...
    'XTick', 1:N-1, ...
    'YTick', 1:N-1, ...
    'FontSize', 11);

caxis([0 mx]);

%% ============================================================
% Add a Common Colorbar
%% ============================================================

% Place one colorbar on the right-hand side of the tiled layout.
cb = colorbar;

cb.Layout.Tile = 'east';

cb.Label.String = 'Coefficient magnitude';
cb.Label.FontSize = 12;

%% ============================================================
% Figure Title
%% ============================================================

title(t, ...
    'Comparison of LAT and QLAT Matrices', ...
    'FontSize', 15);

%% ============================================================
% Local Function: Compute the Conventional LAT Matrix
%% ============================================================

function M = LATmatrix(S)

    % Determine the S-box size and the number of binary
    % coordinates used to represent its elements.

    N = numel(S);
    n = round(log2(N));

    % Construct binary representations of all integers
    % from 0 to N-1.
    %
    % The most significant bit is placed first.

    B = zeros(N, n);

    for x = 0:N-1

        for k = 1:n

            B(x+1, k) = bitget(x, n-k+1);

        end

    end

    % Initialize the LAT matrix.
    M = zeros(N, N);

    % Iterate over all input masks a.
    for a = 0:N-1

        av = B(a+1, :);

        % Iterate over all output masks b.
        for b = 0:N-1

            bv = B(b+1, :);

            % Count the number of inputs satisfying
            % the binary linear approximation condition:
            %
            % <a,x>_2 = <b,S(x)>_2 (mod 2).

            count = 0;

            for x = 0:N-1

                xv = B(x+1, :);
                yv = B(S(x+1)+1, :);

                % Calculate the binary scalar products.
                ax = mod(sum(av .* xv), 2);
                by = mod(sum(bv .* yv), 2);

                if ax == by
                    count = count + 1;
                end

            end

            % Calculate the normalized absolute bias:
            %
            % LAT(a,b) = |Pr[<a,x>_2 = <b,S(x)>_2] - 1/2|.
            %
            % This is equivalent to |count - N/2| / N.

            M(a+1, b+1) = abs(count - N/2) / N;

        end

    end

end


%% ============================================================
% Local Function: Compute the Quaternary QLAT Matrix
%% ============================================================

function M = QLATmatrix(S)

    % Determine the S-box size and the number of quaternary
    % coordinates used to represent its elements.

    N = numel(S);
    n = round(log(N) / log(4));

    % Construct the base-4 representations of all integers
    % from 0 to N-1.
    %
    % Each integer is represented by an n-digit vector
    % over Z_4, with the most significant digit first.

    Z4 = zeros(N, n);

    for x = 0:N-1

        t = x;

        for k = n:-1:1

            Z4(x+1, k) = mod(t, 4);
            t = floor(t / 4);

        end

    end

    % Initialize the QLAT matrix.
    %
    % Each entry stores the magnitude of the corresponding
    % complex quaternary linear approximation coefficient.

    M = zeros(N, N);

    % Iterate over all input masks a.
    for a = 0:N-1

        av = Z4(a+1, :);

        % Iterate over all output masks b.
        for b = 0:N-1

            bv = Z4(b+1, :);

            % Count the occurrences of the four possible
            % values of the quaternary expression r(x).

            counts = zeros(1, 4);

            % Evaluate:
            %
            % r(x) = <a,x>_4 + <b,S(x)>_4 (mod 4),
            %
            % where the scalar products are calculated
            % modulo four.

            for x = 0:N-1

                xv = Z4(x+1, :);
                yv = Z4(S(x+1)+1, :);

                % Calculate the quaternary scalar products.
                ax = mod(sum(av .* xv), 4);
                by = mod(sum(bv .* yv), 4);

                % Calculate the value of the quaternary
                % expression.
                r = mod(ax + by, 4);

                % Update the corresponding occurrence count.
                counts(r+1) = counts(r+1) + 1;

            end

            % Convert occurrence counts into probabilities:
            %
            % P(j) = Pr[r(x) = j], j = 0,1,2,3.

            P = counts / N;

            % Calculate the complex quaternary coefficient:
            %
            % epsilon_4(a,b) =
            % P(0) + i*P(1) - P(2) - i*P(3).
            %
            % This representation corresponds to the
            % fourth roots of unity: 1, i, -1, -i.

            epsilon4 = P(1) ...
                     + 1i * P(2) ...
                     - P(3) ...
                     - 1i * P(4);

            % Store the magnitude of the coefficient.
            M(a+1, b+1) = abs(epsilon4);

        end

    end

end
