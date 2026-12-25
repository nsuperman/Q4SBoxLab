function a = n2s(b)
% N2S Converts a numeric matrix into a character matrix.
%
%   A = N2S(B) converts each element of the input matrix B
%   into its corresponding alphanumeric character.
%
%   The following mapping is used:
%
%       0-9   -> '0'-'9'
%       10-31 -> 'A'-'V'
%
%   Each element of B is replaced by a single character,
%   and the dimensions of the resulting matrix A are
%   the same as those of B.
%
%   Input:
%       B - Numeric matrix containing integer values
%           from 0 to 31.
%
%   Output:
%       A - Character matrix containing the corresponding
%           alphanumeric symbols.
%
%   Examples:
%       n2s([0 1 9 10 11 15])
%       returns '019ABF'.
%
%       n2s([16 17 18 31])
%       returns 'GHI V' without the space, i.e. 'GHIV'.

    %% ========================================================
    % Validate Input
    %% ========================================================

    % Ensure that all elements are integers in the range [0,31].
    validateattributes(b, {'numeric'}, ...
        {'real', 'finite', 'integer', '>=', 0, '<=', 31}, ...
        mfilename, 'b');

    %% ========================================================
    % Define the Symbol Mapping
    %% ========================================================

    % Define the complete set of supported symbols.
    %
    % Character positions correspond to numeric values:
    % position 1  -> 0
    % position 2  -> 1
    % ...
    % position 10 -> 9
    % position 11 -> 10 (A)
    % ...
    % position 32 -> 31 (V).

    symbols = '0123456789ABCDEFGHIJKLMNOPQRSTUV';

    %% ========================================================
    % Convert Numbers into Characters
    %% ========================================================

    % MATLAB uses one-based indexing.
    % Therefore, add 1 to each numeric value before
    % indexing the symbol string.

    a = symbols(b + 1);

end
