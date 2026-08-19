# IntSolver

`intsolver` is a Mata package for locating multiple real solutions of nonlinear systems of equations within a user-specified bounded region.

The package combines interval arithmetic, interval Gauss-Seidel contraction, subdivision, and Newton iteration. The interval stage systematically searches a bounded region for candidate solution neighborhoods; the Newton stage can then refine those neighborhoods into point solutions.

`intsolver` is intended particularly for small and moderate-sized nonlinear systems in which multiple real solutions may exist and a conventional solver based on a single starting value may miss solutions.

## Requirements

`intsolver` depends on two Mata packages:

- `int_utils` — interval arithmetic and interval operations
- `rowmat_utils` — batched matrix operations used by the Newton and verification routines

Both should be installed before installing `intsolver`.

## Installation

Install the dependencies directly from GitHub from within Stata:

```stata
net install int_utils, ///
    from("https://raw.githubusercontent.com/mbaker21231/int_utils/main/")

net install rowmat_utils, ///
    from("https://raw.githubusercontent.com/mbaker21231/rowmat_utils/main/")
```

Then install `intsolver`:

```stata
net install intsolver, ///
    from("https://raw.githubusercontent.com/mbaker21231/IntSolver/main/")
```

To reinstall or update the packages, add the `replace` option. For example:

```stata
net install intsolver, ///
    from("https://raw.githubusercontent.com/mbaker21231/IntSolver/main/") replace
```

After installation, documentation is available from Stata:

```stata
help intsolver
```

or

```stata
help mf_intsolver
```

If necessary, Mata's library index can be refreshed with:

```stata
mata: mata mlib index
```

## Basic workflow

A typical `intsolver` problem requires four user-supplied Mata functions:

1. a point-valued function for the system of equations;
2. a point-valued Jacobian;
3. an interval extension of the system; and
4. an interval extension of the Jacobian.

After these functions have been programmed, a problem is initialized and solved as follows:

```mata
Prob=int_prob_init()

int_prob_args(Prob,2)

int_prob_f(Prob,&fun())
int_prob_jac(Prob,&jac())
int_prob_f_Iform(Prob,&fun_I())
int_prob_jac_Iform(Prob,&jac_I())

int_prob_ival(Prob,(-100,100) \ (-100,100))

int_solve(Prob)
int_newton_iter(Prob)

int_prob_pts_vals(Prob)
```

Here the example searches for solutions in

```text
-100 <= x1 <= 100
-100 <= x2 <= 100
```

The main stages are:

- `int_solve()` — systematically searches the specified region and retains interval boxes that may contain solutions;
- `int_newton_iter()` — refines the surviving candidate boxes using Newton iteration;
- `int_prob_pts_vals()` — returns the resulting point solutions.

The surviving interval boxes before Newton refinement can be obtained using:

```mata
int_prob_ints_vals(Prob)
```

## Additional parameters

User-supplied functions may depend on parameters or other information in addition to the unknowns being solved for.

A single additional Mata object can be attached to a problem using:

```mata
int_prob_addinfo(Prob,Z)
```

The object is `transmorphic` and may therefore be a scalar, vector, matrix, pointer, structure, or other Mata object.

When additional information is supplied, it is automatically passed as the final argument to the point and interval functions.

See the Stata help file and `intsolver_examples.do` for examples.

## Multi-start Newton iteration

`intsolver` can also be used without the interval-search stage as a multi-start Newton solver.

After supplying the point-valued system and Jacobian, provide starting points using:

```mata
int_prob_init_pts(Prob,starts)
int_prob_method(Prob,"newton")
int_newton_iter(Prob)
```

This can be useful when good starting values are available or when a complete interval search is unnecessary.

Unlike the interval-search procedure, however, a multi-start Newton search does not establish that all solutions in a region have been located.

## Numerical settings

The following routines modify numerical settings stored in an `intsolver` problem:

- `int_prob_mbwidth(Prob,w)` — target maximum interval-box width; default `1e-4`
- `int_prob_digits(Prob,d)` — interval rounding precision; default `1e-10`
- `int_prob_maxit(Prob,maxit)` — maximum Newton iterations; default `50`
- `int_prob_tol(Prob,tol)` — Newton convergence tolerance; default `1e-8`
- `int_prob_tolsols(Prob,tolsols)` — tolerance for consolidating duplicate solutions; default `1e-2`

Complete descriptions of these settings are available through:

```stata
help intsolver
```

## Examples

The file

```text
intsolver_examples.do
```

contains additional nonlinear systems and applications, including examples with multiple solutions and additional function parameters.

## Documentation

The package includes two equivalent Stata help entries:

```text
intsolver.sthlp
mf_intsolver.sthlp
```

After installation, either can be viewed with:

```stata
help intsolver
```

or

```stata
help mf_intsolver
```

## Source code

The Mata source code and library build script are contained in:

```text
intsolver_mata.do
```

This source builds the compiled Mata library:

```text
lintsolver.mlib
```

The compiled library is distributed with the package, so users do not need to rebuild it to use `intsolver`.

## Development and testing

Regression tests are contained in:

```text
tests/tests_intsolver.do
```

The current tests cover the main interval-search and Newton routines as well as several boundary and regression cases. 

Developers working from a local clone can run the tests from the repository root with:

```stata
do tests/tests_intsolver.do
```

The compiled Mata library can be rebuilt by running:

```stata
do intsolver_mata.do
```

from the repository root.

## Repository structure

```text
IntSolver/
│
├── lintsolver.mlib
├── intsolver.sthlp
├── mf_intsolver.sthlp
├── intsolver.pkg
├── stata.toc
├── intsolver_examples.do
├── intsolver_mata.do
├── README.md
│
└── tests/
    └── tests_intsolver.do
```

## References

Jaulin, Luc, Michel Kieffer, Olivier Didrit, and Eric Walter. 2001.  
*Applied Interval Analysis: With Examples in Parameter and State Estimation, Robust Control and Robotics*. Springer-Verlag.

Moore, Ramon E., R. Baker Kearfott, and Michael J. Cloud. 2009.  
*Introduction to Interval Analysis*. SIAM.

Van Hentenryck, Pascal, David McAllester, and Deepak Kapur. 1997.  
“Solving Polynomial Systems Using a Branch and Prune Approach.” *SIAM Journal on Numerical Analysis* 34(2): 797–827.

## Author

Matthew J. Baker  
Hunter College and the Graduate Center, CUNY  
matthew.baker@hunter.cuny.edu