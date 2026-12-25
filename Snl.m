function out = Snl(in)
% SNL Computes the minimum coordinate-function nonlinearity
% of a binary S-box.
%
%   OUT = SNL(IN) calculates the nonlinearity of each output
%   coordinate function of a binary S-box and returns the
%   minimum value.
%
%   Input:
%       IN - Binary S-box represented as a permutation
%            of integers from 0 to N-1, where N = 2^n.
%
%   Output:
%       OUT - Minimum nonlinearity among all coordinate
%             Boolean functions of the S-box.
%
%   The output coordinate functions are defined by the
%   binary representation of the S-box values.
%
%   Note:
%       This implementation considers only individual
%       coordinate functions, not all nonzero linear
%       combinations of output coordinates.

    %% ========================================================
    % Validate Input
    %% ========================================================

    % Ensure that the input is a nonempty vector.
    if ~isvector(in) || isempty(in)
        error('Input must be a nonempty vector.');
    end

    % Convert the S-box into a row vector.
    in = in(:).';

    % Determine the S-box size.
    s = numel(in);

    % Check that the S-box size is a power of two.
    n = round(log2(s));

    if 2^n ~= s
        error('The S-box size must be a power of two.');
    end

    % Verify that the input is a permutation of 0,...,s-1.
    if ~isequal(sort(in), 0:s-1)
        error('Input must be a permutation of integers from 0 to N-1.');
    end

    %% ========================================================
    % Extract Output Coordinate Functions
    %% ========================================================

    % Convert each S-box output into its n-bit representation.
    %
    % Each row corresponds to one S-box input.
    % Each column corresponds to one output coordinate.

    outputBits = zeros(s, n);

    for i = 1:s
        for j = 1:n
            outputBits(i,j) = bitget(in(i), n-j+1);
        end
    end

    %% ========================================================
    % Compute Coordinate-Function Nonlinearities
    %% ========================================================

    % Calculate the nonlinearity of each output coordinate
    % using the NONLIN function.

    coordinateNL = zeros(1, n);

    for j = 1:n

        % Extract the truth table of the j-th coordinate function.
        f = outputBits(:,j).';

        % Compute its Boolean nonlinearity.
        coordinateNL(j) = nonlin(f);

    end

    %% ========================================================
    % Determine the Minimum Nonlinearity
    %% ========================================================

    % Return the minimum nonlinearity among all output
    % coordinate functions.

    out = min(coordinateNL);

end
