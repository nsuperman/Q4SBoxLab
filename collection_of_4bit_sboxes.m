
clear;
clc;

%% ============================================================
%  Collection of 4-bit S-boxes
% =============================================================
% This section defines a collection of 4-bit S-boxes taken
% from the PRESENT, Serpent, and Magma block ciphers.
%
% Each S-box is represented as a permutation of the integers
% 0, 1, ..., 15.
%
% Names and Boxes are cell arrays containing the corresponding
% S-box names and substitution tables.
% =============================================================

Names = {};
Boxes = {};

%% ============================================================
%  PRESENT S-box
% =============================================================

Names{end+1} = 'PRESENT';

Boxes{end+1} = [...
    12 5 6 11 9 0 10 13 ...
    3 14 15 8 4 7 1 2];

%% ============================================================
%  SERPENT S-boxes
% =============================================================

Names{end+1} = 'Serpent S0';
Boxes{end+1} = [...
    3 8 15 1 10 6 5 11 14 13 4 2 7 0 9 12];

Names{end+1} = 'Serpent S1';
Boxes{end+1} = [...
    15 12 2 7 9 0 5 10 1 11 14 8 6 13 3 4];

Names{end+1} = 'Serpent S2';
Boxes{end+1} = [...
    8 6 7 9 3 12 10 15 13 1 14 4 0 11 5 2];

Names{end+1} = 'Serpent S3';
Boxes{end+1} = [...
    0 15 11 8 12 9 6 3 13 1 2 4 10 7 5 14];

Names{end+1} = 'Serpent S4';
Boxes{end+1} = [...
    1 15 8 3 12 0 11 6 2 5 4 10 9 14 7 13];

Names{end+1} = 'Serpent S5';
Boxes{end+1} = [...
    15 5 2 11 4 10 9 12 0 3 14 8 13 6 7 1];

Names{end+1} = 'Serpent S6';
Boxes{end+1} = [...
    7 2 12 5 8 4 6 11 14 9 1 15 13 3 10 0];

Names{end+1} = 'Serpent S7';
Boxes{end+1} = [...
    1 13 15 0 14 8 2 11 7 4 12 10 9 3 5 6];

%% ============================================================
%  MAGMA S-boxes
% =============================================================

MagmaNames = {...
    'Magma1', 'Magma2', 'Magma3', 'Magma4', ...
    'Magma5', 'Magma6', 'Magma7', 'Magma8'};

MagmaBoxes = {

    [12 4 6 2 10 5 11 9 14 8 13 7 0 3 15 1]

    [6 8 2 3 9 10 5 12 1 14 4 7 11 13 0 15]

    [11 3 5 8 2 15 10 13 14 1 7 4 12 9 6 0]

    [12 8 2 1 13 4 15 6 7 0 10 5 3 14 9 11]

    [7 15 5 10 8 1 6 13 0 9 3 14 11 4 2 12]

    [5 13 15 6 9 2 12 10 11 7 8 1 4 3 14 0]

    [8 14 2 5 6 9 1 12 15 4 11 0 13 10 3 7]

    [1 7 14 13 0 5 8 3 4 15 10 6 9 12 11 2]

};

% Append all Magma S-boxes to the main collection.
for i = 1:length(MagmaNames)

    Names{end+1} = MagmaNames{i};
    Boxes{end+1} = MagmaBoxes{i};

end

%% ============================================================
%  Evaluation of Gamma and Lambda
% =============================================================

% Print the table header.
fprintf('\n');
fprintf('===============================================================\n');
fprintf('%-12s   %-8s   %-8s\n', ...
    'S-box', 'Gamma', 'Lambda');
fprintf('===============================================================\n');

% Evaluate all S-boxes in the collection.
for i = 1:length(Boxes)

    % Retrieve the current S-box.
    S = Boxes{i};

    % Compute the maximum magnitude of the complex
    % quaternary linear approximation coefficient.
    Gamma = computeGamma(S);

    % Construct the Quaternary Linear Approximation Table (QLAT).
    QLAT = buildQLAT(S);

    % Count the perfect nontrivial quaternary linear
    % approximations using the QLAT.
    Lambda = computeLambda(QLAT);

    % Display the results.
    fprintf('%-12s   %.6f     %3d\n', ...
        Names{i}, Gamma, Lambda);

end

%% ============================================================
%  Local Function: QLAT Construction
% =============================================================

function QLAT = buildQLAT(S)
% buildQLAT constructs the Quaternary Linear Approximation Table
% for a given S-box.
%
% INPUT:
%   S    - S-box represented as a permutation of
%          the integers 0, 1, ..., N-1, where N = 4^n.
%
% OUTPUT:
%   QLAT - N-by-N cell array. Each cell QLAT{a+1,b+1}
%          contains the probability distribution
%          [P0, P1, P2, P3] of the corresponding
%          quaternary linear approximation.
%
% The approximation is defined by:
%
%   <a,x>_4 + <b,S(x)>_4 mod 4,
%
% where a, b, x belong to Z_4^n.
%
% MATLAB indexing starts at 1, whereas the masks are
% represented by integers starting at 0. Therefore,
% the cell corresponding to masks (a,b) is stored at
% QLAT{a+1,b+1}.

    % Determine the S-box size.
    N = length(S);

    % Determine the number of quaternary coordinates.
    n = log(N) / log(4);

    % Check that N is a valid power of 4.
    if abs(n - round(n)) > 1e-12
        error('The S-box size must be a power of 4.');
    end

    n = round(n);

    % Check that S is a permutation of 0, 1, ..., N-1.
    if ~isequal(sort(S(:))', 0:N-1)
        error('S must be a permutation of 0, 1, ..., N-1.');
    end

    % Powers of 4 used to convert integer representations
    % into vectors over Z_4.
    powers = 4.^(n-1:-1:0);

    % Convert all input values into their base-4 vectors.
    % Each row of X contains one vector from Z_4^n.
    X = mod(floor((0:N-1)' ./ powers), 4);

    % Convert all S-box output values into base-4 vectors.
    Y = mod(floor(S(:) ./ powers), 4);

    % Initialize the QLAT cell array.
    QLAT = cell(N, N);

    % Iterate over all input masks a and output masks b.
    for a = 0:N-1

        % Convert the input mask into a vector over Z_4.
        aVec = mod(floor(a ./ powers), 4);

        for b = 0:N-1

            % Convert the output mask into a vector over Z_4.
            bVec = mod(floor(b ./ powers), 4);

            % Evaluate the quaternary linear expression:
            %
            % <a,x>_4 + <b,S(x)>_4 mod 4.
            %
            % Each element of r belongs to {0,1,2,3}.
            r = mod(X * aVec' + Y * bVec', 4);

            % Count the occurrences of each residue.
            counts = [
                sum(r == 0), ...
                sum(r == 1), ...
                sum(r == 2), ...
                sum(r == 3)
            ];

            % Convert the counts into probabilities.
            P = counts / N;

            % Store the probability distribution.
            % The +1 offset accounts for MATLAB indexing.
            QLAT{a+1, b+1} = P;

        end
    end

end
