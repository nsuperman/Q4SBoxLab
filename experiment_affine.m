
% EXPERIMENT_AFFINE
%
% Experimental verification of the existence of perfect quaternary
% linear approximations for affine S-boxes over Z_4.
%
% The experiment consists of the following stages:
%
%   1. Construction of the quaternary vector space Z_4^n.
%   2. Generation of a random invertible matrix over Z_4.
%   3. Generation of a random translation vector.
%   4. Construction of the corresponding affine S-box.
%   5. Computation of the complete Quaternary Linear Approximation
%      Table (QLAT).
%   6. Identification and counting of perfect nontrivial
%      quaternary linear approximations.
%
% The experiment verifies the theoretical property that every
% affine mapping over Z_4 admits at least one perfect nontrivial
% quaternary linear approximation.
%
%-------------------------------------------------------------

clear
clc

%% ============================================================
% Experiment parameters
% =============================================================
%
% n determines the number of quaternary symbols processed by
% the S-box.
%
% For n = 2, the input and output spaces are Z_4^2, containing
% 4^2 = 16 possible elements.
%
% Consequently, the resulting S-box is a permutation of
% the set {0,1,...,15}.

n = 2;
N = 4^n;

%% ============================================================
% Construct all vectors over Z_4
% =============================================================
%
% Generate the complete set of n-dimensional vectors over Z_4.
%
% Each integer x in the range 0,...,N-1 is represented by its
% n-digit base-4 expansion.
%
% The resulting matrix Z4 contains all possible input/output
% vectors, with each row representing one element of Z_4^n.
%
% This representation is used throughout the experiment to
% convert between integer S-box values and quaternary vectors.

Z4 = zeros(N,n);

for x = 0:N-1

    % Temporary variable for base-4 conversion.
    t = x;

    % Extract the quaternary digits of x.
    for k = n:-1:1
        Z4(x+1,k) = mod(t,4);
        t = floor(t/4);
    end

end

%% ============================================================
% Generate a random invertible matrix over Z_4
% =============================================================
%
% Construct a random n-by-n matrix A with entries in Z_4.
%
% The matrix must be invertible over Z_4 to ensure that the
% resulting affine mapping is bijective and therefore defines
% a valid permutation S-box.
%
% A matrix over Z_4 is invertible if and only if its determinant
% is a unit in Z_4. The only units are 1 and 3.
%
% Therefore, the invertibility condition is:
%
%       det(A) = 1 or 3 (mod 4).
%
% Random matrices are generated until this condition is satisfied.

while true

    % Generate a random matrix with entries from 0 to 3.
    A = randi([0 3],n,n);

    % Calculate the determinant modulo 4.
    detA = mod(round(det(double(A))),4);

    % Accept the matrix only if its determinant is invertible
    % in Z_4.
    if detA == 1 || detA == 3
        break
    end

end

% Generate a random translation vector d over Z_4.
%
% The vector d determines the constant component of the
% affine transformation.

d = randi([0 3],1,n);

%% Display the generated affine transformation parameters

disp('Affine matrix A')
disp(A)

disp('Translation vector d')
disp(d)

%% ============================================================
% Construct the affine S-box
% =============================================================
%
% Define the affine transformation:
%
%       S(x) = A*x + d (mod 4).
%
% Since the implementation uses row vectors, the transformation
% is evaluated as:
%
%       y = x*A' + d (mod 4).
%
% The invertibility of A guarantees that this mapping is a
% permutation of Z_4^n.
%
% The resulting quaternary output vector is subsequently
% converted into its integer representation in the range
% 0,...,N-1, which is used to store the S-box.

S = zeros(1,N);

for x = 1:N

    % Apply the affine transformation to the current input vector.
    y = mod(Z4(x,:)*A' + d,4);

    % Convert the resulting quaternary vector into an integer.
    %
    % The conversion uses positional notation in base 4:
    %
    %       y = [y_1,...,y_n]
    %
    %       value = y_1*4^(n-1) + ... + y_n*4^0.

    value = 0;

    for k = 1:n
        value = value*4 + y(k);
    end

    % Store the integer representation of the S-box output.
    S(x) = value;

end

%% ============================================================
% Compute the complete Quaternary Linear Approximation Table
% =============================================================
%
% Construct the QLAT for the generated affine S-box.
%
% Each entry QLAT{a+1,b+1} stores the probability distribution:
%
%       [P_0, P_1, P_2, P_3],
%
% associated with the quaternary linear approximation:
%
%       <a,x>_4 + <b,S(x)>_4 = c (mod 4).
%
% Here, a and b are input and output masks belonging to Z_4^n.
%
% For every mask pair, all possible inputs are examined and
% classified according to the resulting residue c.
%
% The occurrence counts are normalized by N to obtain the
% corresponding probability distribution.

QLAT = cell(N,N);

% Iterate over all possible input masks.
for a = 0:N-1

    % Convert the current input mask into its Z_4 vector.
    av = Z4(a+1,:);

    % Iterate over all possible output masks.
    for b = 0:N-1

        % Convert the current output mask into its Z_4 vector.
        bv = Z4(b+1,:);

        % Initialize counters for the four possible residues.
        %
        % cnt(1), cnt(2), cnt(3), cnt(4) correspond to
        % residues 0, 1, 2, and 3, respectively.

        cnt = zeros(1,4);

        % Evaluate the quaternary linear approximation over
        % the complete input space.
        for x = 0:N-1

            % Quaternary representation of the current input.
            xv = Z4(x+1,:);

            % Quaternary representation of the corresponding
            % S-box output.
            sv = Z4(S(x+1)+1,:);

            % Calculate the input-mask scalar product modulo 4.
            ax = mod(sum(double(av).*double(xv)),4);

            % Calculate the output-mask scalar product modulo 4.
            bs = mod(sum(double(bv).*double(sv)),4);

            % Evaluate the complete quaternary linear expression.
            r = mod(ax+bs,4);

            % Increment the counter for the obtained residue.
            cnt(r+1) = cnt(r+1)+1;

        end

        % Normalize the occurrence counts to obtain the
        % probability distribution associated with (a,b).
        QLAT{a+1,b+1} = cnt/N;

    end

end

%% ============================================================
% Identify and count perfect nontrivial approximations
% =============================================================
%
% A quaternary linear approximation is considered perfect
% if one of the four possible residues occurs with probability
% equal to one.
%
% Equivalently, its probability distribution is a cyclic
% permutation of:
%
%       (1, 0, 0, 0).
%
% Only nontrivial input/output mask pairs are considered:
%
%       a ~= 0, b ~= 0.
%
% This is consistent with the mathematical definition of
% Lambda(S) used in the accompanying paper.
%
% A numerical tolerance of 1e-12 is used to account for
% floating-point rounding errors.

Lambda = 0;

fprintf('\nPerfect nontrivial quaternary linear approximations:\n')

% MATLAB index 1 corresponds to the zero mask.
% Therefore, indices 2,...,N represent nonzero masks.

for a = 2:N

    for b = 2:N

        % Retrieve the probability distribution for the
        % current nontrivial mask pair.
        P = QLAT{a,b};

        % Check whether the approximation is perfect.
        if max(P) > 1-1e-12

            % Increment the total number of perfect approximations.
            Lambda = Lambda+1;

            % Display the corresponding masks and probability vector.
            %
            % Subtracting 1 converts MATLAB indices back to the
            % mathematical mask representation starting from zero.

            fprintf('a=%2d  b=%2d   ',a-1,b-1)
            disp(P)

        end

    end

end

%% ============================================================
% Display the experimental result
% =============================================================
%
% Lambda represents the total number of perfect nontrivial
% quaternary linear approximations found in the generated S-box.
%
% For an invertible affine mapping over Z_4, the theoretical
% result predicts:
%
%       Lambda = 4^n - 1.
%
% The experimental result is displayed for comparison with
% this theoretical prediction.

fprintf('\nLambda = %d\n',Lambda)

fprintf('Theoretical value = %d\n',N-1)

