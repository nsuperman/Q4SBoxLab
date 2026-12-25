function b = four2im(a)
% FOUR2IM Converts a matrix over Z_4 into complex fourth roots of unity.
%
%   B = FOUR2IM(A) replaces every element of A according to the
%   following mapping:
%
%       0 ->  1
%       1 ->  i
%       2 -> -1
%       3 -> -i
%
%   where i is the imaginary unit.
%
%   The function is applied element-wise and preserves the
%   dimensions of the input matrix.
%
%   Input:
%       A - Numeric matrix containing only elements of Z_4,
%           i.e., integers from 0 to 3.
%
%   Output:
%       B - Complex matrix containing the corresponding
%           fourth roots of unity.
%
%   Mathematical representation:
%
%       B(i,j) = exp(2*pi*1i*A(i,j)/4).
%
%   This transformation is useful in the computation of
%   quaternary linear approximation coefficients, where
%   the four possible values of a quaternary expression
%   are represented by the complex numbers 1, i, -1, -i.

    % Validate the input.
    % All matrix elements must be integers belonging to Z_4.

    validateattributes(a, {'numeric'}, ...
        {'real', 'finite', 'integer', '>=', 0, '<=', 3}, ...
        mfilename, 'a');

    % Map the elements of Z_4 to the corresponding
    % complex fourth roots of unity.
    %
    % The mapping is performed element-wise:
    % 0 -> 1, 1 -> i, 2 -> -1, 3 -> -i.

    b = 1i .^ a;

end
