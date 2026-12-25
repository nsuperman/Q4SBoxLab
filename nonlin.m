function dis = nonlin(a)
% NONLIN Computes the nonlinearity of a Boolean function.
%
%   DIS = NONLIN(A) calculates the minimum Hamming distance
%   between the Boolean function represented by A and all
%   affine Boolean functions of the same number of variables.
%
%   The nonlinearity is defined as:
%
%       NL(f) = min_{g in Aff_n} d_H(f,g),
%
%   where:
%       f     - the input Boolean function;
%       Aff_n - the set of all affine Boolean functions
%               of n variables;
%       d_H   - the Hamming distance.
%
%   An affine Boolean function has the form:
%
%       g(x) = c_1*x_1 + ... + c_n*x_n + c_0 (mod 2),
%
%   where c_0, c_1, ..., c_n belong to {0,1}.
%
%   Input:
%       A - Binary vector of length N = 2^n representing
%           the truth table of a Boolean function.
%
%   Output:
%       DIS - Nonlinearity of the input Boolean function,
%             i.e., its minimum Hamming distance from
%             all affine Boolean functions.
%
%   Note:
%       The function supports Boolean functions represented
%       by vectors containing only zeros and ones.

    %% ========================================================
    % Validate Input
    %% ========================================================

    % Ensure that the input is a nonempty binary vector.
    if ~isvector(a) || isempty(a)
        error('Input must be a nonempty vector.');
    end

    % Convert the input into a row vector.
    a = a(:).';

    % Determine the length of the truth table.
    N = numel(a);

    % Check that N is an integer power of two.
    n = round(log2(N));

    if 2^n ~= N
        error('The truth table length must be a power of two.');
    end

    % Verify that all entries are binary values.
    if any(a ~= 0 & a ~= 1)
        error('The input vector must contain only binary values.');
    end

    %% ========================================================
    % Generate All Input Vectors
    %% ========================================================

    % Construct the binary representation of all inputs
    % x in {0,1}^n.
    %
    % Each row corresponds to one input vector.

    X = zeros(N, n);

    for i = 0:N-1

        for j = 1:n

            X(i+1, j) = bitget(i, n-j+1);

        end

    end

    %% ========================================================
    % Compute Nonlinearity
    %% ========================================================

    % Initialize the minimum Hamming distance.
    dis = N;

    % Enumerate all possible linear coefficient vectors.
    %
    % There are 2^n possible vectors c = (c_1,...,c_n).

    for mask = 0:N-1

        % Construct the binary representation of the
        % coefficient vector c.

        c = zeros(1, n);

        for j = 1:n
            c(j) = bitget(mask, n-j+1);
        end

        % Evaluate the corresponding linear Boolean function:
        %
        % g(x) = <c,x>_2.

        g = mod(X * c.', 2).';

        % Calculate the Hamming distance to the linear function.
        %
        % Both affine functions g(x) and g(x)+1 are considered.
        % Their distances from f are complementary:
        %
        % d_H(f,g+1) = N - d_H(f,g).
        %
        % Therefore, the smaller of these two distances
        % is the distance to the corresponding affine class.

        d = sum(a ~= g);

        d = min(d, N-d);

        % Update the minimum distance.
        dis = min(dis, d);

        % Stop if the theoretical minimum has been reached.
        if dis == 0
            return;
        end

    end

end
