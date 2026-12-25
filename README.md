# Q4SBoxLab

Q4SBoxLab: MATLAB Code for Binary and Quaternary S-Box Analysis

Q4SBoxLab is a collection of MATLAB functions, datasets, and
experimental scripts for the analysis and comparison of binary and
quaternary substitution boxes (S-boxes).

The project focuses on linear and nonlinear properties, including the
quaternary linear approximation table (QLAT), the parameters Gamma and
Lambda, and comparisons with classical binary characteristics such as
linear approximation probability (LAP) and Boolean-function
nonlinearity.

## Contents

### Core functions

  -----------------------------------------------------------------------
  File                                Description
  ----------------------------------- -----------------------------------
  `computeGamma.m`                    Computes the quaternary parameter
                                      Gamma of an S-box using its QLAT.

  `computeLambda.m`                   Computes Lambda from a previously
                                      constructed QLAT.

  `LAP.m`                             Computes the maximum absolute
                                      linear-approximation bias of a
                                      binary S-box.

  `nonlin.m`                          Computes the nonlinearity of a
                                      Boolean function from its truth
                                      table.

  `Snl.m`                             Computes the minimum nonlinearity
                                      among the individual coordinate
                                      functions of a binary S-box.

  `nonlin4box.m`                      Computes the quaternary
                                      nonlinearity measure implemented
                                      for a 4-by-4 quaternary S-box.

  `four2im.m`                         Maps elements of Z4 to complex
                                      fourth roots of unity: 0 -\> 1, 1
                                      -\> i, 2 -\> -1, 3 -\> -i.

  `s2n.m`                             Converts symbols `0`--`9` and
                                      `A`--`V` to integers from 0 to 31.

  `n2s.m`                             Converts integers from 0 to 31 to
                                      symbols `0`--`9` and `A`--`V`.
  -----------------------------------------------------------------------

Important: computeLambda.m expects a QLAT as its input, not an
S-box directly. Construct or obtain the QLAT first, then pass it to
computeLambda.

### S-box collections

  -------------------------------------------------------------------------------
  File                                        Description
  ------------------------------------------- -----------------------------------
  `collection_of_4bit_sboxes.m`               Collection of standard 4-bit
                                              S-boxes used in the experiments.

  `experiment_standard_sboxes_comparison.m`   Compares the selected standard
                                              S-boxes using the implemented
                                              characteristics.
  -------------------------------------------------------------------------------

### Experimental scripts

  -------------------------------------------------------------------------------------
  File                                              Description
  ------------------------------------------------- -----------------------------------
  `random_sbox_experiment.m`                        Runs experiments with randomly
                                                    generated S-boxes.

  `experiment_affine.m`                             Studies affine S-boxes over the
                                                    quaternary domain.

  `experiment_affine_lambda_verification.m`         Checks the expected behavior of
                                                    Lambda for affine S-boxes.

  `experiment_walsh_vilenkin_verification.m`        Checks the implementation of the
                                                    quaternary transform against the
                                                    Walsh--Vilenkin formulation.

  `experiment_gamma_lap_correlation.m`              Investigates the relationship
                                                    between Gamma and LAP.

  `experiment_lap_gamma_correlation.m`              Performs a further statistical
                                                    study of LAP and Gamma.

  `experiment_best_lap_gamma_counterexample.m`      Searches for S-boxes with equal LAP
                                                    values but different Gamma values.

  `experiment_epsilon4_distribution_comparison.m`   Compares distributions of the
                                                    magnitudes of quaternary
                                                    approximation coefficients.

  `experiment_lat_qlat_visual_comparison.m`         Visualizes and compares binary LAT
                                                    and quaternary QLAT
                                                    representations.
  -------------------------------------------------------------------------------------

The repository also contains example output figures:

-   `LAP_vs_Gamma.pdf`
-   `LAP_vs_Gamma.png`

## Mathematical conventions

For a quaternary S-box of size (N=4\^n), each input and output value is
represented by an (n)-digit base-4 vector. The quaternary scalar
products and the corresponding approximation expression are evaluated
modulo 4.

For masks (a) and (b), the approximation coefficient is represented as

\[ `\varepsilon`{=tex}\_4(a,b) = P_0+iP_1-P_2-iP_3, \]

where (P_j) is the proportion of inputs for which the corresponding
quaternary expression takes the value (j).

The parameter Gamma is the maximum magnitude of this coefficient over
the nontrivial mask pairs:

\[ `\Gamma`{=tex}(S) = `\max`{=tex}\_{a`\ne 0`{=tex},;b`\ne 0`{=tex}}
\|`\varepsilon`{=tex}\_4(a,b)\|. \]

The parameter Lambda is computed from the QLAT and counts nontrivial
mask pairs satisfying the perfect-approximation condition implemented in
`computeLambda.m`.

For binary S-boxes, `LAP.m` computes the maximum absolute bias from one
half:

\[ `\operatorname{LAP}`{=tex}(S) =
`\max`{=tex}\_{a`\ne0`{=tex},;b`\ne0`{=tex}} `\left`{=tex}\|
`\Pr`{=tex}\_x\[`\langle `{=tex}a,x`\rangle`{=tex}\_2=`\langle `{=tex}b,S(x)`\rangle`{=tex}\_2\]
-`\frac12`{=tex} `\right`{=tex}\|. \]

The precise definitions implemented by individual functions should be
consulted when comparing results with other publications or software
packages.

## Requirements

-   MATLAB.
-   Some experimental scripts may require additional MATLAB toolboxes or
    features, depending on the operations they use. In particular:
    -   Parallel Computing Toolbox may be required for scripts using
        `parfor`.
    -   Statistics and Machine Learning Toolbox may be required for
        statistical functions such as `corr` with rank correlations or
        `ecdf`.
    -   Recent MATLAB releases may be required for functions such as
        `exportgraphics` and for local functions in scripts.

If a script reports that a function is unavailable, check the MATLAB
release and the installed toolboxes. Core functions that do not use
these optional features can be run independently.

## Usage

1.  Download or clone the repository.
2.  Open MATLAB and set the repository directory as the current folder,
    or add it to the MATLAB path.
3.  Call the required function or run an experimental script.

For example, to evaluate a binary S-box:

matlab
S = [ ... ];              % S-box permutation, values 0,...,N-1
value = LAP(S);


To evaluate a quaternary S-box, use the project's QLAT construction
workflow and pass the resulting QLAT to `computeLambda`:

matlab
S = [ ... ];              % Quaternary S-box permutation
QLAT = buildQLAT(S);      % If buildQLAT.m is included in your copy
Gamma = computeGamma(S);
Lambda = computeLambda(QLAT);

The `buildQLAT` example assumes that the corresponding function is
available in the MATLAB path. If it is not included as a separate file
in the repository, use the QLAT construction code provided in the
relevant experiment script.

To run an experiment, execute its script from the MATLAB command window.
Check the comments at the beginning of each script for its parameters,
expected inputs, and outputs.

## Notes on interpretation

-   Binary and quaternary characteristics are defined over different
    algebraic domains. Their numerical values should not be treated as
    interchangeable.
-   `Snl.m` returns the minimum nonlinearity among the individual output
    coordinate functions. It does **not** compute the minimum over all
    nonzero linear combinations of output coordinates.
-   `nonlin4box.m` implements the specific 4-by-4 quaternary measure
    encoded in that function. Its scope should not be assumed to cover
    larger S-boxes or a different definition of quaternary nonlinearity.
-   Experimental correlations and counterexamples illustrate observed
    relationships in the tested data; they do not, by themselves,
    establish general mathematical theorems.
-   Results may depend on experiment parameters, random seeds, MATLAB
    version, and available toolboxes.

## Reproducibility

Where random experiments use a fixed random-number seed, the seed and
experiment parameters are specified in the corresponding script. To
reproduce a result, use the same MATLAB release, parameters, random
seed, and toolbox configuration.

## Citation

If you use this code in academic work, please cite the repository and
the associated publication, if applicable.
