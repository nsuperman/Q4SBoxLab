function N = nonlin4box(S)
% NONLIN4BOX Computes the nonlinearity of a 4x4 quaternary S-box.
%
%   N = NONLIN4BOX(S) calculates the nonlinearity of a
%   quaternary S-box of size 16 using a complex-valued
%   transform over Z_4.
%
%   The input S must be a permutation of the integers
%   from 0 to 15.
%
%   The output N is the minimum nonlinearity value obtained
%   from the two nontrivial transform components considered
%   in the original implementation.
%
%   The method uses the mapping:
%
%       0 ->  1
%       1 ->  i
%       2 -> -1
%       3 -> -i
%
%   and a 16x16 complex transform matrix.

    %% ========================================================
    % Validate Input
    %% ========================================================

    % Ensure that S is a vector of length 16.
    if ~isvector(S) || numel(S) ~= 16
        error('S must be a vector of length 16.');
    end

    % Convert S into a row vector.
    S = S(:).';

    % Verify that S is a permutation of 0,...,15.
    if ~isequal(sort(S), 0:15)
        error('S must be a permutation of integers from 0 to 15.');
    end

    %% ========================================================
    % Convert S-box Values to Base-4 Representation
    %% ========================================================

    % Represent each S-box output as a two-digit base-4 vector.
    %
    % The digits are ordered from the most significant
    % to the least significant digit.

    F4 = zeros(2, 16);

    for j = 1:16

        digits = dec2base(S(j), 4, 2) - '0';

        F4(:, j) = digits(:);

    end

    %% ========================================================
    % Construct the Quaternary Transform Matrix
    %% ========================================================

    % Basic 4x4 matrix over Z_4.
    VV4 = [0 0 0 0;
           0 3 2 1;
           0 2 0 2;
           0 1 2 3];

    % Construct the 16x16 matrix over Z_4.
    V16 = mod([VV4       VV4       VV4       VV4;
               VV4       VV4+3     VV4+2     VV4+1;
               VV4       VV4+2     VV4       VV4+2;
               VV4       VV4+1     VV4+2     VV4+3], 4);

    % Convert the matrix entries into complex fourth roots
    % of unity:
    %
    %       0 ->  1
    %       1 ->  i
    %       2 -> -1
    %       3 -> -i

    V16 = four2im(V16);

    %% ========================================================
    % Compute the Complex-Valued Transform
    %% ========================================================

    % Convert the quaternary S-box output representation
    % into complex fourth roots of unity.
    F4 = four2im(F4);

    % Calculate the absolute values of the transform.
    W = abs(F4 * V16);

    %% ========================================================
    % Calculate Nonlinearity
    %% ========================================================

    % Determine the maximum transform magnitude
    % for each of the two rows.
    N1 = zeros(1, 2);

    N1(1) = 16 - max(W(1, :));
    N1(2) = 16 - max(W(2, :));

    % The final nonlinearity is the minimum value.
    N = min(N1);

end
