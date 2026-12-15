%ABD.MAIN    Analyse a user-defined composite layup.
%   [<output-structure>] = ABD.MAIN(<input-structure>) computes the ABD
%   matrix from an n-layer composite layup, performs a stress analysis
%   based on a user-defined load, and evaluates the layup strength from
%   stress and strain-based failure and damage initiation criteria.
%
%   A summary of the analysis is written to a text file:
%     <output-folder>\<job-name>\summary.log
%
%   Detailed output is written to a MATLAB binary file:
%     <output-folder>\<job-name>\output.mat
%
%   The input structure is written to a MATLAB binary file:
%     <output-folder>\<job-name>\settings.mat
%
%   Note: This file contains the settings of the previously completed
%   analysis. It can be resubmitted directly using the following syntax:
%     >> [S] = abd.main('settings.mat');
%
%   Results plots are written to MATLAB figure files:
%     <output-folder>\<job-name>\figure\<figure-name>.fig
%
%   THE USER IS NOT REQUIRED TO RUN THIS FUNCTION. SEE USER_DEFINITIONS.M
%   FOR A LAYUP ANALYSIS TEMPLATE.
%
%   The following output is produced:
%   - A, B and D matrices (and their inverses)
%   - Induced midspan strains and curvatures
%   - X-Y stresses and strains based on specified forces and moments
%   - Ply stresses and strains based on specified forces and moments
%   - Equivalent extensional moduli for all layups
%   - Equivalent bending moduli for layups without extension-bending coupling
%   - Stress and strain-based failure criterion:
%     - Maximum Stress, Tsai-Hill, 2D Hoffman, Tsai-Wu, Azzi-Tsai-Hill,
%       Maximum Strain
%   - Stress-based damage initiation criteria
%     - Hashin's Theory, LaRC05
%   - Stacking sequence optimisation
%
%   Notes:
%   - Support for unidirectional fibre-reinforced composites only
%   - Strains are assumed to vary linearly through the layup thickness
%     (z-direction)
%   - Linear, orthotropic elasticity is assumed
%   - n: Number of plies defined in the layup
%   - The included 2D Hoffman failure theory criterion is a two-dimensional
%     version of the triaxial Hoffman criterion. The following simplifying
%     assumptions are made:
%       I: ZT = XT; ZC = XC
%       II: SHR12 = SHR13 = SHR23 = S
%       III: S3 = S23 = S13 = 0
%
%   Units:
%   Force [N]
%   Length [mm]
%   Angle [degrees]
%   Moment [N.mm]
%   Stress [N/mm2]
%   Temperature [degC]
%   Thermal expansion [1/degC]
%   Moisture [%/100 moisture weight content change]
%   Moisture expansion [1/mm]
%
%   Theory References:
%   Python code (GitHub): https://tinyurl.com/48phdvv8
%   Coefficient of Hydroscopic Expansion: https://tinyurl.com/2p9b4mvp
%   Definition of Laminate Plane Element Behaviour:
%   https://tinyurl.com/suwrhfcs
%
%   Resources:
%   Interactive Composite Laminate Calculator: https://tinyurl.com/2nww8yft
%   Finding Stiffness Matrices A, B and D (eFunda):
%   https://tinyurl.com/4tvscjk7
%
%==========================================================================
%__________________________________________________________________________
%   USE CASE I - Stiffness calculation only (ABD matrix output):
%
%   [..] = ABD.MAIN(struct(...
%                          'material', {<1xn>},...
%                          'stacking_sequence', [<1xn>],...
%                          'ply_thickness', [<1xn>],...
%                          'symmetric_layup', [<1x1>],...
%                          'output_location', {<1x2>}),...
%                          ).
%
%   MATERIAL. A 1xn cell array specifying the mechanical material
%   properties:
%     {[E11, E22, G12, V12, A11, A22, B11, B22]}(1),
%     ...
%     {[E11, E22, G12, V12, A11, A22, B11, B22]}(n)
%
%     Note: MATERIAL(1) = Bottom; MATERIAL(n) = Top.
%
%     E11/22: Modulus of Elasticity (longitudinal/transverse)
%     G12: In-plane Shear Modulus
%     V12: In-plane Poisson's Ratio
%     A11/22: Coefficient of Thermal Expansion (longitudinal/transverse)
%     B11/22: Coefficient of Hydroscopic Expansion
%     (longitudinal/transverse)
%
%   STACKING_SEQUENCE. A 1xn array defining the layup stacking sequence
%   angles, THETA:
%     [THETA(1), ... , THETA(n)]
%
%     Note: THETA(1) = Bottom; THETA(n) = Top.
%
%   PLY_THICKNESS. A 1xn array containing the ply thickness values, T:
%     [T(1), ..., T(n)]
%
%     Note: T(1) = Bottom; T(n) = Top.
%
%   SYMMETRIC_LAYUP. A flag to make the calculated section symmetric:
%     true: Mirror the layup definition after the last ply in the stacking
%     sequence (positive-z side)
%     false: Do not mirror the layup
%
%   Note: When the symmetric layup definition is specified, material, layup
%   stacking and ply thickness definitions are automatically reflected on
%   the other side of the symmetry plane. During stacking sequence
%   optimisation, this also restricts candidates to mirrored ply angles.
%
%   OUTPUT_LOCATION. A 1x2 cell array specifying the results location:
%     {'<parameter>', [true | false]}
%
%   OUTPUT_LOCATION(1) is a string specifying the results location:
%     DEFAULT: Save results under the output folder in the current working
%     directory
%     <path>: User-defined results location
%
%   OUTPUT_LOCATION(2) is a flag to enable or disable opening of the
%   summary file after the analysis has been completed:
%     true: Open summary file after analysis
%     false: Do not open summary file after analysis
%__________________________________________________________________________
%   USE CASE II - Stress analysis:
%
%   [..] = ABD.MAIN(struct(...
%                          'material', {<1xn>},...
%                          'stacking_sequence', [<1xn>],...
%                          'ply_thickness', [<1xn>],...
%                          'symmetric_layup', [<1x1>],...
%                          'section_points', ['DEFAULT' | sp],...
%                          'load_mech', [<2x3>],...
%                          'load_therm', [<1x1>],...
%                          'load_hydro', [<1x1>],...
%                          'output_ply', [<'param'> | [SP1,..., SPn]],...
%                          'output_figure', {<1x3>},...
%                          'output_location', {<1x2>}),...
%                          ).
%
%   SECTION_POINTS. The number of stress/strain section points per ply:
%     DEFAULT: Program controlled
%     sp: User-defined number of section points
%
%   Note: The layup section is integrated once before the stress analysis;
%   section points are thus treated as sample points.
%
%   Note: Section points are evenly distributed over the layup. The total
%   number of section points is SECTION_POINTS*length(STACKING_SEQUENCE).
%
%   LOAD_MECH. A 2x3 array specifying the forces and moments:
%     [NXX, NYY, NXY; MXX, MYY, MXY]
%
%     NXX/YY: Direct forces along the x and y directions
%     NXY: Shear force in the x-y plane
%     MXX/YY: Moments about the x and y directions
%     MXY: Out-of-plane shear moment
%
%   LOAD_THERM. A 1x1 array specifying the thermal load, DELTA_T.
%
%   LOAD_HYDRO. A 1x1 array specifying the hydroscopic load, DELTA_M.
%
%   OUTPUT_PLY. The section output request:
%     DEFAULT: Program controlled
%       If SECTION_POINTS = 1: Midspans only
%       Else: Top and bottom faces
%     TOP: Top faces only
%     MIDDLE: Midspans only
%     BOTTOM: Bottom faces only
%     ALL: All section points in all plies
%     ENVELOPEABSMAX: The largest (+ve/-ve) value for the layup
%     ENVELOPEMAX: The largest (+ve) value for the layup
%     ENVELOPEMIN: The largest (-ve) value for the layup
%     [SP1,..., SPn]: User-defined section point list
%     (SP1 = Bottom; SPn = Top)
%
%   OUTPUT_FIGURE. A 1x3 cell array specifying settings for MATLAB figure
%   output:
%     {['DEFAULT' | 'SMOOTH'], ['POINTS'], ['SPLIT' | 'COMPACT']}
%
%   OUTPUT_FIGURE(1) is a parameter specifying the figure type:
%     []: Do not output MATLAB figures
%     DEFAULT: Create MATLAB figures from the raw stress/strain data
%     SMOOTH: Use the built-in MATLAB SMOOTHDATA function to smooth the
%     output at the ply boundaries
%
%   OUTPUT_FIGURE(2) is a parameter specifying the visualisation of the
%   section points:
%     []: Do not plot section points
%     POINTS: Plot the section points over the stress/strain MATLAB
%     figures. If a strength analysis is performed with OUTPUT_STRENGTH,
%     then the section points are coloured green or red for points which
%     are safe or unsafe, respectively
%
%   Note: A section point is coloured red if it failed according to at
%   least on failure/damage initiation criterion).
%
%   OUTPUT_FIGURE(3) is a parameter specifying the figure layout:
%     SPLIT: Create a single MATLAB figure (separate plot for each tensor
%     component)
%     COMPACT: Create a single MATLAB figure (one plot for all tensor
%     components)
%     DETACHED: Create a separate MATLAB figure for each tensor component
%     (one plot for each MATLAB figure)
%__________________________________________________________________________
%   USE CASE III - Strength analysis:
%
%   [..] = ABD.MAIN(struct(...
%                          'material', {<1xn>},...
%                          'fail_stress', {<1xn>},...
%                          'fail_strain', {<1xn>},...
%                          'hashin', {<1xn>},...
%                          'larc05', {<1xn>},...
%                          'stacking_sequence', [<1xn>],...
%                          'ply_thickness', [<1xn>],...
%                          'symmetric_layup', [<1x1>],...
%                          'section_points', ['DEFAULT' | sp],...
%                          'load_mech', [<2x3>],...
%                          'load_therm', [<1x1>],...
%                          'load_hydro', [<1x1>],...
%                          'output_ply', [<'param'> | [SP1,..., SPn]],...
%                          'output_figure', {<1x3>},...
%                          'output_strength', {<1x3>},...
%                          'output_location', {<1x2>}),...
%                          ).
%
%   FAIL_STRESS. A 1xn cell array specifying the strength properties for
%   stress-based failure criteria:
%     {[XT, XC, YT, YC, S, C, B]}(1),
%     ...
%     {[XT, XC, YT, YC, S, C, B]}(n)
%
%   Note: FAIL_STRESS(1) = Bottom; FAIL_STRESS(n) = Top.
%
%     XT/C: Tensile/compressive stress limit (longitudinal)
%     YT/C: Tensile/compressive stress limit (transverse)
%     S: Shear strength in the XY-plane
%     C: Cross-product coefficient {-1 <= C <= 1}
%     B: Biaxial stress limit {B > 0}
%
%   Note: If B = 0, the coupling term is computed from C.
%
%   FAIL_STRAIN. A 1xn cell array specifying the strength properties for
%   strain-based failure criterion:
%     {[XET, XEC, YET, YEC, SE]}(1),
%     ...
%     {[XET, XEC, YET, YEC, SE]}(n)
%
%   Note: FAIL_STRAIN(1) = Bottom; FAIL_STRAIN(n) = Top.
%
%     XET/C: Tensile/compressive strain limit (longitudinal)
%     YET/C: Tensile/compressive strain limit (transverse)
%     SE: Shear strain limit in the XY-plane
%
%   HASHIN. A 1xn cell array specifying the strength properties for the
%   Hashin damage initiation criteria:
%     {[ALPHA, XHT, XHC, YHT, YHC, SHX, SHY]}(1),
%     ...
%     {[ALPHA, XHT, XHC, YHT, YHC, SHX, SHY]}(n)
%
%   Note: HASHIN(1) = Bottom; HASHIN(n) = Top.
%
%     ALPHA: Shear influence parameter {0 <= ALPHA <= 1}
%     XHT/C: Lamina tensile/compressive strength (longitudinal)
%     YHT/C: Lamina tensile/compressive strength (transverse)
%     SHX/Y: Lamina in-plane/transverse shear strength
%
%   LARC05. A 1xn cell array specifying the strength properties for the
%   LaRC05 damage initiation criteria:
%     {[XLT, XLC, YLT, YLC, SLX, SLY, GL12, NL, NT, A0, PHI0]}(1),
%     ...
%     {[XLT, XLC, YLT, YLC, SLX, SLY, GL12, NL, NT, A0, PHI0]}(n)
%
%   Note: LARC05(1) = Bottom; LARC05(n) = Top.
%
%     XLT/C: Tensile/compressive strength (longitudinal)
%     YLT/C: Tensile/compressive strength (transverse)
%     SLX/Y: In-plane/transverse shear strength
%     GL12: Shear modulus in the 12-plane
%     NL/T: Longitudinal/transverse shear friction coefficient
%     {0 <= NL/T <= 1}
%     A0: Fracture plane angle for pure compression {0 <= A0 <= 180}
%     PHI0: Misalignment angle at failure for pure compression {PHI0 > 0}
%
%   Note: The parameters YLC, SLY, NL, NT, A0 and PHI0 are derived if a
%   value of -1 is specified. Unspecified criteria are left empty ( [] ).
%   Derivation of PHI0 requires the Symbolic Math Toolbox.
%
%   OUTPUT_STRENGTH. A 1x3 cell array specifying settings for the strength
%   assessment:
%     {{[false | true] | [@<ucrt>, '<file-name>']}, '<parameter>', <step-size>}
%
%   OUTPUT_STRENGTH(1) is a flag to enable or disable the strength
%   assessment:
%     true: Enable strength assessment
%     false: Disable strength assessment
%     @<ucrt>: Function handle of user routine containing user-defined
%     failure criterion
%     '<file-name>': User routine file name containing user-defined failure
%     criterion
%
%   Note: When the strength assessment is a user-defined failure criterion,
%   the user criterion is evaluated in addition to all previously evaluated
%   criteria. Run the following command to generate a template user routine
%   file: >> abd.createUcrt('<criterion-name>').
%
%   OUTPUT_STRENGTH(2) is the failure assessment parameter:
%     RESERVE: Strength reserve factor, R. For stress-based and
%     strain-based failure criterion, the inverse of the strength reserve
%     factor [1/R] is the scaling factor by which the load matrix must be
%     multiplied to hit the failure surface.
%     VALUE: Criterion value, V. The value of the index obtained directly
%     from the failure criterion.
%   
%   Note: The strength assessment is performed on the basis of the
%   available material data given by FAIL_STRESS, FAIL_STRAIN, HASHIN and
%   LARC05.
%
%   Note: The Tsai-Hill, 2D Hoffman, Tsai-Wu and Azzi-Tsai-Hill failure
%   criteria can be expressed in terms of the strength reserve factor or
%   the criterion value; for all other failure criteria, the criterion
%   value is identical to the strength reserve factor.
%
%   Note: For Hashin's theory and LaRC05, R is not evaluated; output for
%   these criteria is quoted as the damage initiation criterion index.
%
%   OUTPUT_STRENGTH(3) is the angular step size for the critical plane
%   search algorithm (LaRC05 only).
%     DEFAULT: Program controlled
%       If stacking sequence optimisation: 15 degrees
%       Else: 5 degrees
%     THETA: User-defined angular step size (degrees)
%__________________________________________________________________________
%   USE CASE IV - Stacking sequence optimisation:
%
%   [..] = ABD.MAIN(struct(...
%                          'material', {<1xn>},...
%                          'fail_stress', {<1xn>},...
%                          'fail_strain', {<1xn>},...
%                          'hashin', {<1xn>},...
%                          'larc05', {<1xn>},...
%                          'stacking_sequence', [<1xn>],...
%                          'ply_thickness', [<1xn>],...
%                          'symmetric_layup', [<1x1>],...
%                          'section_points', ['DEFAULT' | sp],...
%                          'load_mech', [<2x3>],...
%                          'load_therm', [<1x1>],...
%                          'load_hydro', [<1x1>],...
%                          'output_ply', [<'param'> | [SP1,..., SPn]],...
%                          'output_figure', {<1x3>},...
%                          'output_strength', {<1x3>},...
%                          'output_optimised', {<1x4>},...
%                          'optimiser_settings', {<1x3>},...
%                          'output_location', {<1x2>}),...
%                          ).
%
%   OUTPUT_OPTIMISED. A 1x4 cell array specifying settings for the stacking
%   sequence optimiser:
%     {'<criterion>', '<parameter>', '<fun>', STEP}
%
%   OUTPUT_OPTIMISED(1) is the failure criterion for the optimisation:
%     <criterion>: Mstrs (Maximum stress); Tsaih (Tsai-Hill);
%     Hoffman; Tsaiw (Tsai-Wu); Azzit (Azzi-Tsai-Hill);
%     Mstrn (Maximum strain); Hashin; LaRC05; Ucrt (User-defined failure
%     criterion)
%
%   OUTPUT_OPTIMISED(2) is the failure assessment parameter:
%     <parameter>: Reserve (strength reserve factor); Value (criterion
%     value)
%
%   OUTPUT_OPTIMISED(3) is the objective function:
%     <fun>: MinMax (minimise the maximum criterion value); MinMean
%     (minimise the average criterion value) 
%
%   OUTPUT_OPTIMISED(4) is the angular step size for the stacking sequence
%   permutations, STEP.
%
%   OPTIMISER_SETTINGS. A 1x3 cell array specifying the solver settings for
%   the stacking sequence optimiser:
%     {'<solver>', '<chunk-size>', '<constant>'}
%
%   OPTIMISER_SETTINGS(1) is the solver type:
%     FULL MATRIX: This method computes all stacking sequence combinations
%     before the start of the optimisation. This method is not recommended.
%     For large stacking sequences, the optimisation may exit with an
%     error.
%     MIXED-RADIX: This method uses index-based generation to compute the
%     stacking sequence combinations dynamically. This method has a much
%     lower memory cost than the FULL MATRIX method and can handle very
%     large stacking sequences. It is the recommended method in most cases.
%     CHUNKS: This method uses chunking and worker looping to distribute
%     the stacking sequence combinations between workers. It scales better
%     than the MIXED-RADIX method for large problems, but requires a chunk
%     size to be specified. This method provides no benefit over the
%     MIXED-RADIX method if no parallel pool is connected.
%
%   OPTIMISER_SETTINGS(2) is the chunk size when the CHUNKS method is
%   specified:
%     DEFAULT: Compute the chunk size automatically based on a heuristic
%     algorithm
%     s: User-defined chunk size
%
%   OPTIMISER_SETTINGS(3) is the tuning constant for the chunk size when
%   the CHUNKS method is specified:
%     DEFAULT: Program controlled
%     k: User-defined constant (typically in the range 2-10)
%
%   Note: The stacking sequence optimiser solver settings are intended for
%   advanced users only. The use of non-standard settings may result in an
%   increase in the analysis time, or the analysis may crash.
%__________________________________________________________________________
%   Optional output arguments:
%
%   [S] = ABD.MAIN(..).
%
%   S. A structure containing the same output as 'output_variables.mat'.
%
%   ABD. A 6x6 matrix of the computed ABD matrix.
%
%   ABD_INV. A 6x6 matrix of the inverse ABD matrix.
%
%   Q. A structure containing the stiffness matrices in X-Y coordinates and
%   ply coordinates.
%
%   Q.XY is a 3x3xn array of the stiffness matrices in X-Y coordinates,
%   where n is the number of plies in the layup.
%
%   Q.PLY is a 3x3xn array of the stiffness matrices in ply coordinates,
%   where n is the number of plies in the layup.
%
%   E_MIDSPAN. A 6x1 table of the midspan strain and curvature components
%   (EXX_0, EYY_0, EXY_0, KAPPA_XX, KAPPA_YY, KAPPA_XY) induced in the
%   laminate. These strains represent the deflections of the laminate about
%   the neutral axis
%
%   STRAIN. A 1x6 structure containing the ply strain components (EXX/E11,
%   EYY/E22, GAMMA_XY/GAMMA_12) for all section points, where n (below) is
%   the total number of section points in the layup.
%
%   STRAIN.TENSOR_XY is a 3xn table of the ply strains in global (X-Y)
%   coordinates.
%
%   STRAIN.TENSOR_PLY is a 3xn table of the ply strains in ply (1-2)
%   coordinates.
%
%   STRAIN.THERM_XY is a 3xn table of the stress-free ply strains due to
%   thermal process in global (X-Y) coordinates.
%
%   STRAIN.THERM_PLY is a 3xn table of the stress-free ply strains due to
%   thermal process in ply (1-2) coordinates.
%
%   STRAIN.HYDRO_XY is a 3xn table of the stress-free ply strains due to
%   moisture process in global (X-Y) coordinates.
%
%   STRAIN.HYDRO_PLY is a 3xn table of the stress-free ply strains due to
%   moisture process in ply (1-2) coordinates.
%
%   Note: For stress-free thermal/hydroscopic strains, contractions have
%   positive values.
%
%   S_PLY. A structure containing the ply stress components (SXX/S11,
%   SYY/S22, SXY/S12) for all section points, where n (below) is the total
%   number of section points in the layup.
%
%   STRESS.TENSOR_XY is a 3xn table of the ply stresses in global (X-Y)
%   coordinates.
%
%   STRESS.TENSOR_PLY is a 3xn table of the ply stresses in ply (1-2)
%   coordinates.
%
%   EQ_MODULI. A 1x2 cell array of equivalent extensional and bending
%   moduli. The coupling matrix B determines which results are reported.
%
%   EQ_MODULI{1} contains E_X_T, E_Y_T, G_XY_T, NU_XY_T and NU_YX_T.
%   For B = 0, the two restraint conditions give the same values and
%   are reported in a single row (MODULUS). Otherwise, the table has
%   two rows based on the mid-plane strains under in-plane loading.
%
%   FREE_TO_BEND assumes zero bending and twisting moments (M = 0).
%   HELD_FLAT assumes zero bending and twisting curvatures (kappa = 0).
%   Use the full ABD matrix for partial restraint or combined loading.
%
%   EQ_MODULI{2} contains E_X_B, E_Y_B, G_XY_B, NU_XY_B and NU_YX_B
%   for B = 0 and is empty for coupled layups.
%
%   CFAILURE. A structure containing the failure/damage initiation measure
%   components for all section points.
%
%   CFAILURE.STRESS is a 5xN table of the stress-based failure measure
%   components for all (N-1) section points. The Nth column contains the
%   value of SFAILRATIO for each failure measure component:
%       MSTRS: Maximum stress theory failure measure
%       TSAIH: Tsai-Hill theory failure measure (reserve/value)
%       HOFFMAN: 2D Hoffman theory failure measure (reserve/value)
%       TSAIW: Tsai-Wu theory failure measure (reserve/value)
%       AZZIT: Azzi-Tsai-Hill theory failure measure (reserve/value)
%
%   CFAILURE.STRAIN is a 1xN table of the strain-based failure measure
%   component for all (N-1) section points. The Nth column contains the
%   value of SFAILRATIO for the failure measure component:
%       MSTRN: Maximum strain theory failure measure
%
%   CFAILURE.HASHIN is a 4xN table of the Hashin damage initiation criteria
%   for all (N-1) section points. The Nth column contains the value of
%   SFAILRATIO for each damage initiation criterion:
%       HSNFTCRT: Hashin's fibre tensile damage initiation criterion
%       HSNFCCRT: Hashin's fibre compression damage initiation criterion
%       HSNMTCRT: Hashin's matrix tensile damage initiation criterion
%       HSNMCCRT: Hashin's matrix compression damage initiation criterion
%
%   CFAILURE.LARC05 is a 4xN table of the LaCC05 damage initiation criteria
%   for all (N-1) section points. The Nth column contains the value of
%   SFAILRATIO for each damage initiation criterion:
%       LARPFCRT: LaRC05 polymer failure measure
%       LARMFCRT: LaRC05 matrix failure measure
%       LARKFCRT: LaRC05 fibre kinking failure measure
%       LARSFCRT: LaRC05 fibre splitting failure measure
%       LARTFCRT: LaRC05 fibre tensile failure measure
%
%   OPT. A structure containing the results of the stacking sequence
%   optimisation.
%
%   OPT.SEQUENCE is a 1xn array of the optimum stacking sequence,
%   where n is the number of plies in the layup.
%
%   OPT.CRITICAL_VALUE is the critical failure criterion value.
%
%   OPT.N_PERMUTATIONS is the total number of stacking permutations
%   considered by the optimiser.
%
%   OPT.WALL_CLOCK is the analysis time (seconds).
%
%   OPT.EXCEPTION is an exception object returned by the optimiser.
%
%   OPT.TENSOR is a structure containing the stress and strain tensors
%   corresponding to the optimum stacking sequence.
%
%   OPT.TENSOR.STRESS_XY is a 3xn table of the post-optimisation ply
%   stresses in global (X-Y) coordinates.
%
%   OPT.TENSOR.STRESS_PLY is a 3xn table of the post-optimisation ply
%   stresses in ply (1-2) coordinates.
%
%   OPT.TENSOR.STRAIN_XY is a 3xn table of the post-optimisation ply
%   strains in global (X-Y) coordinates.
%
%   OPT.TENSOR.STRAIN_PLY is a 3xn table of the post-optimisation ply
%   strains in ply (1-2) coordinates.
%
%   OPT.TENSOR.SYMMETRIC_ABD is a flag indicating if the optimised
%   stacking sequence is symmetric.
%
%   MATLAB figures:
%
%   EP. MATLAB figure of E_PLY in X-Y coordinates and ply coordinates for
%   all section points.
%
%   SP. MATLAB figure of S_PLY in X-Y coordinates and ply coordinates for
%   all section points.
%
%   CB, Cumulative Density Function (CFD) plot of optimiser criterion for
%   all stacking permutations.
%
%   See also examples, user_definitions.
%
%==========================================================================
%
%   With contributions from: Matt Fig and Jan Simon.
%
%   Permission to user the above author's work is granted under the BSD and
%   CC by-nc-sa 4.0 licenses, where applicable. Third-party source code is
%   clearly indicated in its own subfolder.
%
%   Layup Analysis Tool 5.2.1 Copyright Louis Vallance 2026
%   Last modified 15-Dec-2026 07:21:27 UTC