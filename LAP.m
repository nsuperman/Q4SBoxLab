function u = LAP(S)
% LAP Computes the maximum linear approximation probability
% for a binary substitution box (S-box).
%
%   U = LAP(S) calculates the maximum absolute bias of all
%   nontrivial binary linear approximations of the S-box.
%
%   The linear approximation condition is:
%
%       <a, x>_2 = <b, S(x)>_2,
%
%   where:
%       a - nonzero input mask;
%       b - nonzero output mask;
%       x - input value;
%       S(x) - corresponding S-box output;
%       <.,.>_2 - binary scalar product modulo 2.
%
%   For each pair of nonzero masks (a,b), the probability
%   of satisfying the approximation is calculated as:
%
%       P(a,b) = #{x : <a,x>_2 = <b,S(x)>_2} / N.
%
%   The absolute approximation bias is:
%
%       LAP(a,b) = |P(a,b) - 1/2|.
%
%   The function returns the maximum value:
%
%       U = max_{a ~= 0, b ~= 0} LAP(a,b).
%
%   Input:
%       S - Binary S-box represented as a permutation
%           of the integers 0, 1, ..., N-1, where N = 2^n.
%
%   Output:
%       U - Maximum absolute linear approximation bias.
%
%   Note:
%       The zero input and output masks are excluded.
%
%   This implementation does not require the Communications
%   Toolbox or the Statistics and Machine Learning Toolbox.

    %% ========================================================
    % Validate the S-box
    %% ========================================================

    % Determine the number of elements in the S-box.
    N = numel(S);

    % Check that the S-box is represented by a nonempty vector.
    if ~isvector(S) || isempty(S)
        error('S must be a nonempty vector.');
    end

    % Check that N is an integer power of two.
    n = round(log2(N));

    if 2^n ~= N
        error('The S-box size must be an integer power of two.');
    end

    % Verify that S is a permutation of {0, 1, ..., N-1}.
    if ~isequal(sort(S(:).'), 0:N-1)
        error('S must be a permutation of 0:N-1.');
    end

    %% ========================================================
    % Construct Binary Representations
    %% ========================================================

    % Represent all integers from 0 to N-1 as n-bit vectors.
    %
    % The most significant bit is placed first to maintain
    % a consistent binary representation.

    B = zeros(N, n);

    for x = 0:N-1

        for k = 1:n

            B(x+1, k) = bitget(x, n-k+1);

        end

    end

    %% ========================================================
    % Compute Linear Approximation Biases
    %% ========================================================

    % Initialize the matrix of absolute linear approximation
    % biases for all nonzero input and output masks.
    %
    % The matrix has dimensions (N-1) x (N-1), since
    % the zero masks are excluded.

    mx = zeros(N-1, N-1);

    % Iterate over all nonzero input masks a.
    for a = 1:N-1

        a1 = B(a+1, :);

        % Iterate over all nonzero output masks b.
        for b = 1:N-1

            b1 = B(b+1, :);

            % Initialize the number of inputs satisfying
            % the linear approximation condition.

            count = 0;

            % Evaluate the approximation for every input x.
            for x = 0:N-1

                x1 = B(x+1, :);

                % Obtain the corresponding S-box output.
                y = S(x+1);

                y1 = B(y+1, :);

                % Calculate the binary scalar products:
                %
                % <a,x>_2 = sum(a .* x) mod 2,
                % <b,S(x)>_2 = sum(b .* S(x)) mod 2.

                ax = mod(sum(a1 .* x1), 2);
                by = mod(sum(b1 .* y1), 2);

                % Count the inputs for which the two
                % binary scalar products are equal.

                if ax == by
                    count = count + 1;
                end

            end

            % Calculate the absolute approximation bias:
            %
            % |P(a,b) - 1/2| = |count - N/2| / N.

            mx(a, b) = abs(count - N/2) / N;

        end

    end

    %% ========================================================
    % Determine the Maximum LAP
    %% ========================================================

    % Return the maximum absolute bias over all nontrivial
    % input and output mask combinations.

    u = max(mx(:));

end
