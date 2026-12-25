
function Lambda = computeLambda(QLAT)
% COMPUTELAMBDA Counts perfect nontrivial quaternary linear approximations.
%
%   Lambda = computeLambda(QLAT) determines the number of perfect
%   quaternary linear approximations represented in the Quaternary
%   Linear Approximation Table (QLAT).
%
%   A perfect approximation is characterized by a probability
%   distribution in which one residue occurs with probability one,
%   while all other residues have zero probability.
%
%   Mathematically, a mask pair (a,b) defines a perfect approximation
%   if its probability distribution satisfies:
%
%       max(P_0, P_1, P_2, P_3) = 1.
%
%   Equivalently, the corresponding QLAT entry is a cyclic permutation
%   of:
%
%       (1, 0, 0, 0).
%
%   The characteristic is defined as the number of perfect
%   approximations over all nontrivial pairs of input and output masks:
%
%       Lambda = #{(a,b) : a ~= 0, b ~= 0, max(P) = 1}.
%
%   INPUT:
%       QLAT   - Quaternary Linear Approximation Table stored as an
%                N-by-N cell array. Each entry QLAT{a,b} contains
%                the probability vector [P_0, P_1, P_2, P_3].
%
%   OUTPUT:
%       Lambda - Number of perfect nontrivial quaternary linear
%                approximations.
%
%   NOTE:
%       The zero input and output masks are excluded from the count.
%       A numerical tolerance is used to account for floating-point
%       rounding errors when identifying probabilities equal to one.
%
%-------------------------------------------------------------

%% Initialize the counter
%
% Lambda stores the total number of perfect nontrivial
% quaternary linear approximations found in the QLAT.

Lambda = 0;

%% Determine the number of possible masks
%
% The QLAT is an N-by-N cell array, where N = 4^n.
% Rows correspond to input masks, while columns correspond
% to output masks.

N = size(QLAT,1);

%% Examine all nontrivial mask pairs
%
% MATLAB indexing starts from 1, whereas the mathematical
% mask representation starts from 0.
%
% Therefore:
%
%   MATLAB index 1 corresponds to the zero mask;
%   MATLAB indices 2,...,N correspond to nonzero masks.
%
% Both zero masks are excluded from the search.

for a = 2:N

    for b = 2:N

        %% Retrieve the QLAT probability distribution
        %
        % Each cell contains the probability distribution:
        %
        %       P = [P_0, P_1, P_2, P_3],
        %
        % associated with the current mask pair (a,b).

        P = QLAT{a,b};

        %% Identify perfect quaternary linear approximations
        %
        % A perfect approximation occurs when one of the four
        % residue classes has probability equal to one.
        %
        % This means that the corresponding quaternary linear
        % expression produces the same residue for every input.
        %
        % Since probabilities are represented using floating-point
        % arithmetic, a small tolerance is introduced:
        %
        %       max(P) > 1 - 1e-12.
        %
        % This avoids potential numerical errors when comparing
        % probability values with exactly one.

        if max(P) > 1-1e-12

            % Increment the counter for each perfect approximation.
            Lambda = Lambda + 1;

        end

    end

end

end
