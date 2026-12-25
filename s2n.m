function a = s2n(b)
% S2N Converts a character matrix into a numeric matrix.
%
%   A = S2N(B) converts each character in B into its
%   corresponding numeric value using the following alphabet:
%
%       '0'-'9' -> 0-9
%       'A'-'V' -> 10-31
%
%   Input:
%       B - Character array containing symbols from '0' to '9'
%           and from 'A' to 'V'.
%
%   Output:
%       A - Numeric matrix containing values from 0 to 31.
%
%   The conversion preserves the dimensions of the input.

    %% ========================================================
    % Validate Input
    %% ========================================================

    if ~ischar(b)
        error('Input must be a character array.');
    end

    % Define the conversion alphabet.
    symbols = '0123456789ABCDEFGHIJKLMNOPQRSTUV';

    %% ========================================================
    % Convert Characters to Numeric Values
    %% ========================================================

    % Find the position of each character in the alphabet.
    % Subtracting 1 converts MATLAB indices (1,...,32)
    % into numeric values (0,...,31).

    [~, a] = ismember(b, symbols);

    % Check whether all input characters belong to the alphabet.
    if any(a(:) == 0)
        error('Input contains unsupported characters.');
    end

    % Convert the result to a double-precision numeric matrix.
    a = double(a) - 1;

end
