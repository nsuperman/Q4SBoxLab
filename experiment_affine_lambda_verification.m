clear;
clc;

%% ============================================================
% Experiment parameters
%% ============================================================

n = 2;                  % Dimension of the Z_4 vector space
N = 4^n;                % S-box size: N = 4^n

numExperiments = 1000;  % Number of random affine mappings

%% ============================================================
% Construction of all vectors in Z_4^n
%% ============================================================

% Each integer from 0 to N-1 is represented by an n-dimensional
% vector whose components belong to Z_4 = {0, 1, 2, 3}.
%
% The most significant base-4 digit is stored in the first column.
% This representation is used consistently for input and output
% values of the S-box.

Z4 = zeros(N, n);

for x = 0:N-1

    t = x;

    for k = n:-1:1
        Z4(x+1, k) = mod(t, 4);
        t = floor(t / 4);
    end

end

%% ============================================================
% Initialization of experimental statistics
%% ============================================================

% Store the number of perfect nontrivial approximations
% obtained in each experiment.
LambdaValues = zeros(numExperiments, 1);

% This flag indicates whether the expected property
% holds for all generated affine mappings.
allPassed = true;

%% ============================================================
% Main experimental loop
%% ============================================================

for experiment = 1:numExperiments

    %% --------------------------------------------------------
    % Generation of a random invertible matrix over Z_4
    %% --------------------------------------------------------

    % A matrix over Z_4 is invertible if and only if its
    % determinant is an odd element modulo 4, i.e., 1 or 3.
    %
    % Therefore, random matrices are generated until an
    % invertible matrix is obtained.

    while true

        A = randi([0, 3], n, n);

        % An integer matrix has an odd determinant modulo 4
        % exactly when its determinant is odd.
        detA = det(double(A));

        if mod(round(detA), 2) == 1
            break;
        end

    end

    % Generate a random translation vector over Z_4^n.
    d = randi([0, 3], 1, n);

    %% --------------------------------------------------------
    % Construction of the affine S-box
    %% --------------------------------------------------------

    % The affine mapping is defined as
    %
    %       S(x) = A*x + d (mod 4),
    %
    % where A is invertible over Z_4 and d belongs to Z_4^n.
    %
    % Since A is invertible, this mapping is a permutation
    % of the elements of Z_4^n.

    S = zeros(1, N);

    for x = 1:N

        % Apply the affine transformation to the current input.
        y = mod(Z4(x, :) * A' + d, 4);

        % Convert the resulting base-4 vector into
        % its corresponding integer representation.
        value = 0;

        for k = 1:n
            value = value * 4 + y(k);
        end

        S(x) = value;

    end

    %% --------------------------------------------------------
    % Computation of the number of perfect approximations
    %% --------------------------------------------------------

    % Lambda counts the number of nontrivial mask pairs (a,b)
    % for which the corresponding QLAT cell has probability 1
    % in one of its four components.
    %
    % The trivial pair (a,b) = (0,0) is excluded.

    Lambda = 0;

    % Display the parameters and perfect approximations
    % for the first generated affine mapping.
    if experiment == 1

        fprintf('\nExample affine matrix A:\n');
        disp(A);

        fprintf('Translation vector d:\n');
        disp(d);

        fprintf('\nPerfect nontrivial approximations:\n');

    end

    % Enumerate all nontrivial input masks.
    for a = 0:N-1

        % Convert the integer mask into its Z_4^n representation.
        av = Z4(a+1, :);

        % Enumerate all nontrivial output masks.
        for b = 0:N-1

            % Exclude the trivial mask pair (0,0).
            if a == 0 && b == 0
                continue;
            end

            bv = Z4(b+1, :);

            % Initialize the frequency counts for the four
            % possible values of the quaternary expression.
            cnt = zeros(1, 4);

            % Evaluate the expression for every input x.
            for x = 0:N-1

                xv = Z4(x+1, :);
                sv = Z4(S(x+1)+1, :);

                % Compute the input-mask contribution:
                % <a,x>_4 = sum(a_i*x_i) mod 4.
                ax = mod(sum(double(av) .* double(xv)), 4);

                % Compute the output-mask contribution:
                % <b,S(x)>_4 = sum(b_i*S(x)_i) mod 4.
                bs = mod(sum(double(bv) .* double(sv)), 4);

                % Evaluate the complete quaternary expression.
                r = mod(ax + bs, 4);

                % Update the frequency of the corresponding
                % residue class r in {0,1,2,3}.
                cnt(r+1) = cnt(r+1) + 1;

            end

            % Normalize the frequency counts to obtain
            % the probability distribution of the QLAT cell.
            P = cnt / N;

            % A perfect approximation occurs when one of the
            % four residue classes has probability equal to 1.
            if max(P) > 1 - 1e-12

                Lambda = Lambda + 1;

                % Display all perfect approximations
                % for the first experiment.
                if experiment == 1

                    fprintf('a=%2d  b=%2d   ', a, b);
                    disp(P);

                end

            end

        end

    end

    % Save the result of the current experiment.
    LambdaValues(experiment) = Lambda;

    %% --------------------------------------------------------
    % Verification of Corollary 1
    %% --------------------------------------------------------

    % Check whether the computed number of perfect nontrivial
    % approximations agrees with the expected value.
    %
    % For n = 2, the expected value is N - 1 = 15.

    if Lambda ~= N - 1

        allPassed = false;

        fprintf('\nCounterexample found!\n');
        fprintf('Experiment = %d\n', experiment);
        fprintf('Lambda = %d\n', Lambda);
        fprintf('Expected Lambda = %d\n', N - 1);

        break;

    end

end

%% ============================================================
% Final experimental statistics
%% ============================================================

% Number of experiments actually completed.
numPerformed = experiment;

% Consider only the completed experiments.
completedValues = LambdaValues(1:numPerformed);

fprintf('\n=========================================\n');
fprintf('Experiments performed : %d\n', numPerformed);

if allPassed

    fprintf('Corollary 1 : VERIFIED\n');

else

    fprintf('Corollary 1 : FAILED\n');

end

fprintf('Expected Lambda : %d\n', N - 1);
fprintf('Minimum Lambda  : %d\n', min(completedValues));
fprintf('Maximum Lambda  : %d\n', max(completedValues));
fprintf('Average Lambda  : %.2f\n', mean(completedValues));

fprintf('=========================================\n');
