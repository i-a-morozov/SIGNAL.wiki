# SIGNAL EXAMPLES

Collection of examples for SIGNAL code (quasiperiodic decomposition and chaos indicators).

WM, version 12+ is required

SIGNAL source code is located in 'SRC_SIGNAL' (distributed separately).

Example data is assumed to be located in the same directory with 'examples.nb'.

In examples source code is loaded using environment variable WM_SIGNAL, which points to 'SRC_SIGNAL'.

Alternatively, replace Get[Environment["WM_SIGNAL"]] with Get["<PATH_TO_SRC_SIGNAL>/SRC_SIGNAL"] or copy 'SRC_SIGNAL' to notebook and evaluate the code.

Compiled functions are used throughout examples with CompilationTarget -> "C", replace with CompilationTarget -> "WVM" if no C compiler is available.

[EXAMPLE-00](https://github.com/i-a-morozov/SIGNAL/wiki/EXAMPLE-00): Initialization

[EXAMPLE-01](https://github.com/i-a-morozov/SIGNAL/wiki/EXAMPLE-01): Frequency identification

[EXAMPLE-02](https://github.com/i-a-morozov/SIGNAL/wiki/EXAMPLE-02): Quasiperiodic decomposition

[EXAMPLE-03](https://github.com/i-a-morozov/SIGNAL/wiki/EXAMPLE-03): Quasiperiodic decomposition and FMA functions (symplectic map)

[EXAMPLE-04](https://github.com/i-a-morozov/SIGNAL/wiki/EXAMPLE-04): Frequency Map Analysis (FMA)

[EXAMPLE-05](https://github.com/i-a-morozov/SIGNAL/wiki/EXAMPLE-05): Fractal Dimension Estimation (FDE)

[EXAMPLE-06](https://github.com/i-a-morozov/SIGNAL/wiki/EXAMPLE-06): Fast Lyapunov Indicator (FLI)

[EXAMPLE-07](https://github.com/i-a-morozov/SIGNAL/wiki/EXAMPLE-07): The Smaller and the Generalized Alignment Indices (SALI & GALI)

[EXAMPLE-08](https://github.com/i-a-morozov/SIGNAL/wiki/EXAMPLE-08): frequency.f90

[EXAMPLE-09](https://github.com/i-a-morozov/SIGNAL/wiki/EXAMPLE-09): Frequency correction

# REFERENCES
## FMA
1. J. Laskar, Frequency map analysis and quasiperiodic decompositions, arXiv:math/0305364
2. C. Hunter, Spectral Analysis of Orbits via Discrete Fourier Transforms
3. Luz V. Vela-Arevalo, Time-Frequency Analysis Based on Wavelets for Hamiltonian Systems
4. sddsnaff, https://ops.aps.anl.gov/manuals/SDDStoolkit/SDDStoolkitsu61.html
5. David H. Bailey and Paul N. Swarztrauber, The Fractional Fourier Transform and Applications
## FLI
1. Lega E., Guzzo M., Froeschlé C., Theory and Applications of the Fast Lyapunov Indicator (FLI) Method
## SALI & GALI
1. Skokos C.., Manos T., The Smaller (SALI) and the Generalized (GALI) Alignment Indices: Efficient Methods of Chaos Detection
## MaTeX