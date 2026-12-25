function Gamma = computeGamma(S)
% COMPUTEGAMMA Computes the maximum quaternary correlation of an S-box.
%
%   Gamma = computeGamma(S) returns the maximum absolute value of the
%   quaternary correlation coefficient over all nontrivial pairs of
%   input and output masks.
%
%   The metric is defined as:
%
%       Gamma(S) = max |epsilon_4(a,b)|,   a ~= 0, b ~= 0
%
%   where epsilon_4(a,b) is the complex-valued quaternary correlation
%   coefficient associated with the approximation:
%
%       <a,x>_4 + <b,S(x)>_4 = c (mod 4).
%
%   The coefficient is calculated from the probability distribution:
%
%       epsilon_4(a,b) = P_0 + i*P_1 - P_2 - i*P_3,
%
%   where P_c denotes the probability that the corresponding quaternary
%   linear expression equals residue c, and i is the imaginary unit.
%
%   INPUT:
%       S     - S-box represented as a permutation/vector of integer
%               values in the range 0,...,N-1, where N = 4^n.
%
%   OUTPUT:
%       Gamma - Maximum quaternary correlation coefficient, satisfying
%               0 <= Gamma <= 1.
%
%   NOTE:
%       Each pair of binary bits is interpreted as one quaternary symbol.
%       All scalar products are therefore evaluated modulo 4.
%
%   The computation follows the probabilistic definition of the
%   Quaternary Linear Approximation Table (QLAT).
%
%-------------------------------------------------------------

% Determine the number of possible S-box input/output values.
N = length(S);

% Determine the number of quaternary symbols.
% Since N = 4^n, the corresponding S-box operates on n quaternary
% symbols at both its input and output.
n = round(log(N)/log(4));

% Verify that the S-box size is a power of four.
if 4^n ~= N
    error('S-box size must be a power of 4.');
end

%% Generate quaternary representations of all possible values
%
% Each integer x in the range 0,...,N-1 is represented by an
% n-dimensional vector over Z_4.
%
% For example, when n = 2:
%
%       0  -> [0 0]
%       1  -> [0 1]
%       2  -> [0 2]
%       3  -> [0 3]
%       4  -> [1 0]
%
% The most significant quaternary digit is stored in the first
% column, while the least significant digit is stored in the last.

Z4 = zeros(N,n);

for x = 0:N-1

    % Temporary variable used for base-4 conversion.
    t = x;

    % Extract the quaternary digits from right to left.
    for k = n:-1:1
        Z4(x+1,k) = mod(t,4);
        t = floor(t/4);
    end

end

%% Initialize the maximum correlation value
%
% Gamma stores the largest absolute quaternary correlation
% coefficient encountered during the exhaustive search.

Gamma = 0;

%% Exhaustive search over all nontrivial mask pairs
%
% Both input and output masks belong to Z_4^n.
%
% The zero masks are excluded because they correspond to trivial
% approximations and are not considered in the definition of Gamma.
%
% Each pair (a,b) defines a quaternary linear expression:
%
%       L(x) = <a,x>_4 + <b,S(x)>_4 (mod 4).
%
% The objective is to determine the probability distribution of
% L(x) over the four possible residue classes.

for a = 1:N-1

    % Convert the current integer representation of the input mask
    % into its corresponding n-dimensional Z_4 vector.
    av = Z4(a+1,:);

    for b = 1:N-1

        % Convert the current integer representation of the output
        % mask into its corresponding n-dimensional Z_4 vector.
        bv = Z4(b+1,:);

        % Initialize counters for the four possible residue classes:
        %
        %   counts(1) - number of occurrences of residue 0;
        %   counts(2) - number of occurrences of residue 1;
        %   counts(3) - number of occurrences of residue 2;
        %   counts(4) - number of occurrences of residue 3.
        %
        % These counters are used to construct the corresponding
        % QLAT probability distribution.

        counts = zeros(1,4);

        %% Evaluate the quaternary linear approximation
        %
        % Iterate over the complete input space and evaluate:
        %
        %       L(x) = <a,x>_4 + <b,S(x)>_4 (mod 4).
        %
        % The scalar products are calculated modulo 4.

        for x = 0:N-1

            % Quaternary representation of the current input.
            xv = Z4(x+1,:);

            % Quaternary representation of the corresponding output.
            sv = Z4(S(x+1)+1,:);

            % Calculate the input-mask scalar product:
            %
            %       <a,x>_4 = sum(a_i*x_i) mod 4.
            ax = mod(sum(double(av).*double(xv)),4);

            % Calculate the output-mask scalar product:
            %
            %       <b,S(x)>_4 = sum(b_i*S(x)_i) mod 4.
            bs = mod(sum(double(bv).*double(sv)),4);

            % Evaluate the complete quaternary linear expression.
            % Its value belongs to Z_4 = {0,1,2,3}.
            r = mod(ax+bs,4);

            % Update the counter corresponding to the obtained
            % residue class. MATLAB indexing starts from 1,
            % therefore residue r is stored at position r+1.
            counts(r+1) = counts(r+1)+1;

        end

        %% Construct the QLAT probability distribution
        %
        % Normalize the occurrence counters by the total number
        % of possible inputs.
        %
        % The resulting vector is:
        %
        %       P = [P_0, P_1, P_2, P_3],
        %
        % where P_c is the probability of obtaining residue c.
        %
        % The four probabilities satisfy:
        %
        %       P_0 + P_1 + P_2 + P_3 = 1.

        P = counts/N;

        %% Calculate the quaternary correlation coefficient
        %
        % Assign the fourth roots of unity to the four residue classes:
        %
        %       0 ->  1
        %       1 ->  i
        %       2 -> -1
        %       3 -> -i
        %
        % The resulting complex-valued coefficient is:
        %
        %       epsilon_4(a,b) = P_0 + i*P_1 - P_2 - i*P_3.
        %
        % Its absolute value characterizes the strength of the
        % corresponding quaternary linear approximation.

        eps4 = P(1) + 1i*P(2) - P(3) - 1i*P(4);

        %% Update the maximum quaternary correlation
        %
        % Retain the largest absolute correlation coefficient
        % found among all nontrivial input/output mask pairs.
        %
        % The final value corresponds to:
        %
        %       Gamma(S) = max |epsilon_4(a,b)|,
        %                  a ~= 0, b ~= 0.

        Gamma = max(Gamma,abs(eps4));

    end

end

end
