{smcl}
{* 19aug2026}{...}
{cmd:help intsolver}
{hline}

{title:Title}

{p 4 4 2}
{bf:intsolver -- Mata functions and structures for finding all solutions to nonlinear systems of equations}

{hline}

{title:Introduction}

{p 4 4 2}
{bf:intsolver} is a collection of Mata routines for locating all real solutions of a nonlinear
system of equations within a user-specified bounded region. Rather than relying on a single
starting value, {bf:intsolver} uses interval methods to identify regions that may contain
solutions, discard regions that cannot contain solutions, and progressively narrow the
remaining candidate regions.

{p 4 4 2}
The core algorithm combines interval constraint propagation with first-order Taylor
inclusions. It is closely related to interval Gauss-Seidel methods for systems of nonlinear
equations; see Moore et al. (2009), Jaulin et al. (2001), and Van Hentenryck et al. (1997).

{p 4 4 2}
{bf:intsolver} depends on the Mata packages
{help int_utils:int_utils} and {help rowmat_utils:rowmat_utils}.
The former provides interval-arithmetic operations, while the latter provides matrix
operations used by the Newton and verification routines.

{p 4 4 2}
To understand the basic idea, first consider a scalar function f(x) on an interval [a,b].
Interval arithmetic replaces ordinary point calculations with calculations on lower and
upper bounds. An interval extension of f maps [a,b] into an interval guaranteed to contain
the values taken by f(x) over that range.

{p 4 4 2}
Interval extensions are generally conservative: the resulting bounds may be wider than the
true range of the function. This overestimation is often called interval pessimism. As the
input interval becomes narrower, however, the interval extension typically becomes more
informative. This property makes interval methods useful for systematic search.

{p 4 4 2}
A simple root-finding algorithm can therefore maintain a collection of candidate intervals.
If the interval extension of an equation does not contain zero, that interval can be
discarded. Intervals that may contain zero can be contracted or subdivided and tested again.
The procedure continues until the remaining intervals are sufficiently narrow.

{p 4 4 2}
For systems of equations, {bf:intsolver} uses additional derivative information. Let f(x)
denote a vector-valued function and J(x) its Jacobian. Around a point x0, a first-order
Taylor representation is

{p 8 8 2}
f(x) = f(x0) + J(xi)(x-x0),

{p 4 4 2}
for an appropriate point xi between x and x0. Replacing the Jacobian by an interval
Jacobian over a box [x] yields an inclusion that can be used to contract the box while
preserving potential solutions.

{p 4 4 2}
{bf:intsolver} applies this contraction equation by equation and variable by variable using
an interval Gauss-Seidel procedure. Candidate boxes that cannot contain a solution are
removed; surviving boxes are repeatedly contracted and subdivided until they satisfy the
requested width criterion. The resulting intervals may then be refined to point solutions
using Newton iteration.

{p 4 4 2}
The package is intended particularly for small and moderate-sized nonlinear systems in
which multiple real solutions may exist and the user wishes to search a specified region
systematically rather than obtain a solution conditional on a single initial value.

{hline}

{title:Usage}

{title:Syntax}

{p 4 4 2}
Using {bf:intsolver} involves four main steps:

        {help intsolver##syn_step1:Step 1: Program the system}
        {help intsolver##syn_step2:Step 2: Initialize the problem}
        {help intsolver##syn_step3:Step 3: Solve over an initial region}
        {help intsolver##syn_step4:Step 4: Refine and obtain results}


{marker syn_step1}{...}
{title:Step 1: Program the system}

{p 4 4 2}
The use of {bf:intsolver} is easiest to illustrate with an example. Consider the
two-equation system

{p 8 8 2}
f1(x1,x2) = 1 - 2*x1*x2 - 3*x1^2

{p 8 8 2}
f2(x1,x2) = 1 - x1^2 - 3*x2^2

{p 4 4 2}
and suppose that both x1 and x2 are restricted to the interval [-100,100].
This simple system illustrates the type of problem for which {bf:intsolver} is
designed: a nonlinear system with multiple real solutions for which the user
wishes to locate all solutions in a specified region. This system has four
real roots in the stated region.

{p 4 4 2}
The user supplies four Mata functions:

{p 8 12 2}
1. a point-valued function that evaluates an equation in the system;

{p 8 12 2}
2. a point-valued function that evaluates an element of the Jacobian;

{p 8 12 2}
3. an interval extension of the equations; and

{p 8 12 2}
4. an interval extension of the Jacobian.

{p 4 4 2}
The point-valued functions operate on a matrix in which each row is a point
at which the system is to be evaluated. For this example, the first column
contains x1 and the second column contains x2.

{p 4 4 2}
The point-valued function may be programmed as follows:

        {com}real matrix fun(real matrix x, real scalar i)
        {
            if (i==1) return(1 :- 2*x[,1]:*x[,2] :- 3*x[,1]:^2)
            if (i==2) return(1 :- x[,1]:^2 :- 3*x[,2]:^2)
        }{txt}

{p 4 4 2}
The argument {cmd:i} identifies the equation to be evaluated. Thus,
{cmd:fun(x,1)} evaluates the first equation for every row of {cmd:x}, while
{cmd:fun(x,2)} evaluates the second.

{p 4 4 2}
The corresponding Jacobian is

{p 8 8 2}
J11 = -2*x2 - 6*x1,   J12 = -2*x1,

{p 8 8 2}
J21 = -2*x1,          J22 = -6*x2.

{p 4 4 2}
A function returning individual elements of the Jacobian is therefore:

        {com}real matrix jac(real matrix x, real scalar i, real scalar j)
        {
            if (i==1 & j==1) return(-2*x[,2] :- 6*x[,1])
            if (i==1 & j==2) return(-2*x[,1])
            if (i==2 & j==1) return(-2*x[,1])
            if (i==2 & j==2) return(-6*x[,2])
        }{txt}

{p 4 4 2}
Here {cmd:i} identifies the equation and {cmd:j} identifies the variable, so
{cmd:jac(x,i,j)} returns the (i,j) element of the Jacobian for every row of
{cmd:x}.

{p 4 4 2}
The interval-valued versions of these functions operate on interval boxes.
For a two-variable system, each row of the input matrix has the form

{p 8 8 2}
(x1_lower, x1_upper, x2_lower, x2_upper).

{p 4 4 2}
The interval functions also receive the argument {cmd:d}, which controls
outward rounding in the interval calculations. See
{help int_utils:int_utils} for details of the interval representation and
arithmetic routines.

{p 4 4 2}
An interval extension of the two equations can be programmed as follows:

        {com}real matrix fun_I(real matrix x, real scalar i, real scalar d)
        {
            real matrix X1, X2, A, B, C, I

            X1=x[,1::2]
            X2=x[,3::4]
            I=J(rows(x),2,1)

            if (i==1) {
                A=2*int_mult(X1,X2,d)
                B=int_sub(I,A,d)
                C=3*int_pow(X1,2,d)
                return(int_sub(B,C,d))
            }

            if (i==2) {
                A=int_pow(X1,2,d)
                B=3*int_pow(X2,2,d)
                C=int_sub(I,A,d)
                return(int_sub(C,B,d))
            }
        }{txt}

{p 4 4 2}
The matrix {cmd:I=J(rows(x),2,1)} represents the degenerate interval [1,1]
for every input box. Operations such as {cmd:int_sub()} and {cmd:int_mult()}
then perform outward-rounded interval arithmetic. The function
{cmd:int_pow(X,2,d)} is used for squared terms so that, for example, an
interval crossing zero is mapped to an interval whose lower bound is zero
rather than to the wider result obtained by treating the two occurrences of
X as independent intervals.

{p 4 4 2}
Finally, the interval Jacobian is programmed in the same fashion:

        {com}real matrix jac_I(real matrix x, real scalar i,
                              real scalar j, real scalar d)
        {
            real matrix X1, X2, A, B
            real scalar r

            X1=x[,1::2]
            X2=x[,3::4]
            r=rows(x)

            if (i==1 & j==1) {
                A=int_mult(J(r,2,-2),X2,d)
                B=int_mult(J(r,2,-6),X1,d)
                return(int_add(A,B,d))
            }

            if (i==1 & j==2) {
                return(int_mult(J(r,2,-2),X1,d))
            }

            if (i==2 & j==1) {
                return(int_mult(J(r,2,-2),X1,d))
            }

            if (i==2 & j==2) {
                return(int_mult(J(r,2,-6),X2,d))
            }
        }{txt}

{p 4 4 2}
These four functions completely describe the system to {bf:intsolver}.
The next step is to create an {bf:intsolver} problem structure and attach
these functions to it.
	
{marker syn_step2}{...}
{title:Step 2: Initialize the problem}

{p 4 4 2}
Once the four functions describing the system have been programmed, create an
{bf:intsolver} problem structure using {cmd:int_prob_init()}.

{p 4 4 2}
The structure stores the functions, search region, tolerances, intermediate
intervals, and solution results associated with a particular problem.

{p 4 4 2}
For the example above, initialize the problem as follows:

        {com}Prob=int_prob_init()

        int_prob_args(Prob,2)

        int_prob_f_Iform(Prob,&fun_I())
        int_prob_jac_Iform(Prob,&jac_I())

        int_prob_f(Prob,&fun())
        int_prob_jac(Prob,&jac()){txt}

{p 4 4 2}
The call

        {cmd:int_prob_args(Prob,2)}

{p 4 4 2}
tells {bf:intsolver} that the problem contains two equations in two unknowns.
The current number of equations and unknowns stored in the problem can be
retrieved using

        {cmd:int_prob_args_view(Prob)}

{p 4 4 2}
which returns the value previously supplied to {cmd:int_prob_args()}.

{p 4 4 2}
The four function-assignment routines store pointers to the user-defined
functions in the problem structure:

{p 8 12 2}
{cmd:int_prob_f(Prob,&fun())} assigns the point-valued system function;

{p 8 12 2}
{cmd:int_prob_jac(Prob,&jac())} assigns the point-valued Jacobian;

{p 8 12 2}
{cmd:int_prob_f_Iform(Prob,&fun_I())} assigns the interval extension of the
system; and

{p 8 12 2}
{cmd:int_prob_jac_Iform(Prob,&jac_I())} assigns the interval Jacobian.

{p 4 4 2}
The function names themselves are arbitrary. What matters is that they have
the argument structure described in Step 1 and that their addresses are passed
to {bf:intsolver} using Mata's function-pointer syntax, such as
{cmd:&fun()} and {cmd:&jac()}.

{p 4 4 2}
The call to {cmd:int_prob_init()} also establishes default numerical settings.
These settings can be modified using the optional configuration routines
described below. For many problems, however, the defaults provide a reasonable
starting point.


{marker syn_step3}{...}
{title:Step 3: Solve over an initial region}

{p 4 4 2}
The next step is to specify the region over which {bf:intsolver} should search
for solutions. The search region is supplied using {cmd:int_prob_ival()}.

{p 4 4 2}
For an n-variable problem, the initial region may be entered as an n-by-2
matrix whose rows contain the lower and upper bounds for each variable. For
the example,

        {com}Ival=(-100,100) \ (-100,100)

        int_prob_ival(Prob,Ival){txt}

{p 4 4 2}
specifies

{p 8 8 2}
-100 <= x1 <= 100

{p 8 8 2}
-100 <= x2 <= 100.

{p 4 4 2}
The interval solver is then run with

        {com}int_solve(Prob){txt}

{p 4 4 2}
{cmd:int_solve()} searches the specified region using interval contraction
and subdivision. Regions that cannot contain a zero of the system are
discarded. The surviving boxes are stored in the problem structure.

{p 4 4 2}
The remaining interval boxes can be retrieved using

        {com}int_prob_ints_vals(Prob){txt}

{p 4 4 2}
For a problem with n unknowns, the returned matrix has 2n columns. Each row
describes one surviving box, with columns arranged as

{p 8 8 2}
(x1_lower, x1_upper, x2_lower, x2_upper, ..., xn_lower, xn_upper).

{p 4 4 2}
For the example, a typical result is a collection of narrow boxes surrounding
the four real solutions. More than one surviving box may correspond to the
same solution because subdivision can leave adjacent boxes around a common
root.

{p 4 4 2}
Thus the output of {cmd:int_solve()} should be interpreted as a set of
candidate solution neighborhoods rather than necessarily as a one-to-one
list of point solutions.

{p 4 4 2}
The width at which boxes are retained is controlled by the problem's
{cmd:mbwidth} setting. The default is usually sufficient for an initial
search; numerical settings and their corresponding setter functions are
described below.

{marker syn_step4}{...}
{title:Step 4: Refine and obtain point solutions}

{p 4 4 2}
The interval search in Step 3 may leave several narrow boxes surrounding the
same solution. To refine these candidate boxes into point solutions, use

        {com}int_newton_iter(Prob){txt}

{p 4 4 2}
By default, {cmd:int_newton_iter()} takes the midpoint of each surviving
interval box as a starting value and applies Newton iteration. Iteration is
performed in parallel across the candidate starting points using routines
provided by {help rowmat_utils:rowmat_utils}.

{p 4 4 2}
The resulting point solutions are stored in the problem structure and can be
retrieved using

        {com}int_prob_pts_vals(Prob){txt}

{p 4 4 2}
For the example used throughout this help file, the resulting solutions are
approximately

        {res}-.7249360956    .3976881766
        -.4291212844   -.5214898284
         .4291212844    .5214898284
         .7249360956   -.3976881766{txt}

{p 4 4 2}
Thus multiple candidate boxes produced by the interval search may
collapse to a smaller set of distinct point solutions.

{p 4 4 2}
When several Newton iterations converge to numerically indistinguishable
points, {bf:intsolver} removes duplicates using the tolerance stored in
{cmd:tolsols}. This tolerance can be changed using

        {cmd:int_prob_tolsols(Prob,tolsols)}

{p 4 4 2}
The default value of {cmd:tolsols} is 1e-2. Two candidate solutions are
treated as distinct only when their average absolute coordinate difference
exceeds this tolerance.

{p 4 4 2}
Newton iteration is restricted to the original search region supplied through
{cmd:int_prob_ival()}. Candidate iterates that leave that region are discarded.

{p 4 4 2}
The maximum number of Newton iterations and the Newton convergence tolerance
can be changed using

        {cmd:int_prob_maxit(Prob,maxit)}

{p 4 4 2}
and

        {cmd:int_prob_tol(Prob,tol)}

{p 4 4 2}
respectively. Their default values are 50 iterations and 1e-8.

{p 4 4 2}
For the usual workflow, the complete sequence is therefore

        {com}Prob=int_prob_init()
        int_prob_args(Prob,2)

        int_prob_f_Iform(Prob,&fun_I())
        int_prob_jac_Iform(Prob,&jac_I())
        int_prob_f(Prob,&fun())
        int_prob_jac(Prob,&jac())

        int_prob_ival(Prob,(-100,100) \ (-100,100))

        int_solve(Prob)
        int_newton_iter(Prob)

        int_prob_pts_vals(Prob){txt}

{p 4 4 2}
The interval stage is what provides the systematic search over the specified
region; the Newton stage is used afterward to refine the surviving candidate
boxes into numerical point solutions.

{title:Additional function arguments}

{p 4 4 2}
Many systems depend on parameters or other information in addition to the
unknowns being solved for. {bf:intsolver} allows a single additional object
to be passed to all four user-supplied functions through
{cmd:int_prob_addinfo()}.

{p 4 4 2}
The additional object is declared {cmd:transmorphic}, so it may be used to
hold a scalar, vector, matrix, pointer, structure, or other Mata object
appropriate to the application.

{p 4 4 2}
Suppose, for example, that a vector {cmd:Z} contains parameters needed to
evaluate the system. The point-valued function may be written as

        {com}real matrix fun(real matrix x, real scalar i, transmorphic Z)
        {
            real scalar a, b

            a=Z[1]
            b=Z[2]

            ...
        }{txt}

{p 4 4 2}
The corresponding Jacobian takes the form

        {com}real matrix jac(real matrix x, real scalar i,
                            real scalar j, transmorphic Z)
        {
            ...
        }{txt}

{p 4 4 2}
The interval functions receive the additional object after the rounding
argument:

        {com}real matrix fun_I(real matrix x, real scalar i,
                              real scalar d, transmorphic Z)
        {
            ...
        }{txt}

{p 4 4 2}
and

        {com}real matrix jac_I(real matrix x, real scalar i,
                              real scalar j, real scalar d,
                              transmorphic Z)
        {
            ...
        }{txt}

{p 4 4 2}
After the problem has been initialized and the four functions have been
assigned, attach the additional information using

        {com}int_prob_addinfo(Prob,Z){txt}

{p 4 4 2}
For example,

        {com}Prob=int_prob_init()

        int_prob_args(Prob,2)

        int_prob_f(Prob,&fun())
        int_prob_jac(Prob,&jac())
        int_prob_f_Iform(Prob,&fun_I())
        int_prob_jac_Iform(Prob,&jac_I())

        Z=(2,.5)
        int_prob_addinfo(Prob,Z){txt}

{p 4 4 2}
Once {cmd:int_prob_addinfo()} has been called, {bf:intsolver} automatically
passes {cmd:Z} as the final argument whenever it evaluates the system or its
Jacobian. The user does not pass {cmd:Z} explicitly when calling
{cmd:int_solve()} or {cmd:int_newton_iter()}.

{p 4 4 2}
All four user-defined functions should use the additional-argument form once
{cmd:int_prob_addinfo()} is used. The same object is passed to each function,
which can extract whatever components it requires.

{p 4 4 2}
A more substantial example using additional parameters is provided in
{cmd:intsolver_examples.do}, which applies {bf:intsolver} to a nonlinear
search-and-unemployment model with multiple equilibria.
 
{title:Additional notes}

{p 4 4 2}
{bf:intsolver} may also be used without the interval-search stage. If the
objective is simply to run Newton iteration from many starting values, the
user need only program the point-valued system and its Jacobian.

{p 4 4 2}
This provides a convenient multi-start Newton solver. Unlike the interval
method described above, however, a multi-start search does not certify that
all solutions in a region have been found. Its success depends on the choice
and density of the starting points.

{p 4 4 2}
To use this mode, first initialize the problem, assign the point-valued
functions, specify the region within which Newton iterates are permitted, and
provide a matrix of starting points using {cmd:int_prob_init_pts()}.

{p 4 4 2}
For example, using the two-equation system from the preceding sections:

        {com}Prob=int_prob_init()

        int_prob_args(Prob,2)
        int_prob_f(Prob,&fun())
        int_prob_jac(Prob,&jac())

        int_prob_ival(Prob,(-1,1) \ (-1,1))

        starts=(-.7,.4)   \
               (-.4,-.5) \
               (.4,.5)   \
               (.7,-.4)

        int_prob_init_pts(Prob,starts)
        int_prob_method(Prob,"newton")

        int_newton_iter(Prob)
        int_prob_pts_vals(Prob){txt}

{p 4 4 2}
The call

        {cmd:int_prob_method(Prob,"newton")}

{p 4 4 2}
instructs {bf:intsolver} to use the points supplied by
{cmd:int_prob_init_pts()} rather than the midpoints of interval boxes
generated by {cmd:int_solve()}.

{p 4 4 2}
The rows of the matrix passed to {cmd:int_prob_init_pts()} are treated as
separate Newton starting values. The matrix may contain as many starting
points as desired.

{p 4 4 2}
After Newton iteration, candidate solutions that converge to sufficiently
similar points are consolidated. The tolerance used for this purpose is
controlled by {cmd:int_prob_tolsols()}.

{p 4 4 2}
This multi-start approach can be useful when the user has good starting
values, wishes to explore a large collection of initial conditions, or does
not require a guarantee that every solution in the search region has been
located.

{p 4 4 2}
When completeness is important, the recommended procedure is to use
{cmd:int_solve()} first and then apply {cmd:int_newton_iter()} to the
surviving interval boxes.

{title:Options}

{p 4 4 2}
Several numerical settings control the interval-search and Newton-refinement
stages. Default values are established by {cmd:int_prob_init()} and may be
changed for an individual problem using the following functions.


{p 4 4 2}
{cmd:int_prob_mbwidth(Prob,w)}

{p 8 8 2}
sets the target maximum width of the interval boxes retained by
{cmd:int_solve()}. The default is {cmd:1e-4}.

{p 8 8 2}
Smaller values cause the interval-search stage to continue subdividing and
contracting boxes more finely before returning them. This may produce tighter
candidate neighborhoods but can substantially increase computation time.
Because Newton iteration is normally used afterward to obtain point
solutions, extremely small interval boxes are often unnecessary.


{p 4 4 2}
{cmd:int_prob_digits(Prob,d)}

{p 8 8 2}
sets the rounding precision used by the interval-arithmetic routines. The
default is {cmd:1e-10}.

{p 8 8 2}
Interval arithmetic uses outward rounding so that numerical rounding does not
incorrectly exclude values that may occur within an interval. The setting
{cmd:d} is passed to the interval routines in {help int_utils:int_utils} when
the system and Jacobian are evaluated.

{p 8 8 2}
Very fine box widths should therefore be used together with an appropriately
fine interval-rounding setting.


{p 4 4 2}
{cmd:int_prob_maxit(Prob,maxit)}

{p 8 8 2}
sets the maximum number of Newton iterations performed by
{cmd:int_newton_iter()}. The default is {cmd:50}.


{p 4 4 2}
{cmd:int_prob_tol(Prob,tol)}

{p 8 8 2}
sets the convergence tolerance used by {cmd:int_newton_iter()}. The default is
{cmd:1e-8}. Smaller values impose a stricter convergence criterion, although
values substantially below the useful numerical precision of the problem may
provide little practical benefit.


{p 4 4 2}
{cmd:int_prob_tolsols(Prob,tolsols)}

{p 8 8 2}
sets the tolerance used to identify numerically duplicate point solutions
after Newton iteration. The default is {cmd:1e-2}.

{p 8 8 2}
When several starting points converge to sufficiently similar solutions,
{bf:intsolver} retains a single representative rather than reporting the same
solution repeatedly. Decreasing {cmd:tolsols} makes the criterion for treating
two solutions as identical more stringent; increasing it causes nearby
solutions to be combined more aggressively.


{p 4 4 2}
For example, the following creates a problem and requests narrower interval
boxes and a stricter Newton convergence tolerance:

        {com}Prob=int_prob_init()

        int_prob_mbwidth(Prob,1e-6)
        int_prob_tol(Prob,1e-10)
        int_prob_maxit(Prob,100){txt}

{p 4 4 2}
Numerical settings should generally be adjusted only when the defaults are
inadequate for a particular problem. In many applications, it is more
efficient to use the interval stage to isolate relatively small candidate
regions and then rely on Newton iteration for high-precision point
solutions.

{title:Test problems and examples}

{p 4 4 2}
The accompanying file {cmd:intsolver_examples.do} contains additional examples
and test problems illustrating the use of {bf:intsolver}. These include
applications with multiple solutions, additional function parameters, and
standard nonlinear test problems.

{p 4 4 2}
Users developing a new application may find it useful to begin with one of
these examples and modify the four user-supplied functions and initial search
region for their own problem.


{title:Requirements}

{p 4 4 2}
{bf:intsolver} requires the Mata packages
{help int_utils:int_utils} and {help rowmat_utils:rowmat_utils}.

{p 4 4 2}
{help int_utils:int_utils} supplies the interval-arithmetic routines used by
the interval-search stage. {help rowmat_utils:rowmat_utils} supplies matrix
operations used by the Newton and verification routines.

{p 4 4 2}
Both packages must be installed and available to Stata before
{bf:intsolver} is used.


{title:Author}

{p 4 4 2}
Matthew J. Baker
Hunter College and the Graduate Center, CUNY
matthew.baker@hunter.cuny.edu

{p 4 4 2}
Comments, suggestions, bug reports, and examples of applications are welcome.


{title:References}

{p 8 8 2}
Diamond, Peter A. 1982. "Aggregate Demand Management in Search Equilibrium."
{it:Journal of Political Economy} 90(5): 881-894.

{p 8 8 2}
Jaulin, Luc, Michel Kieffer, Olivier Didrit, and Eric Walter. 2001.
{it:Applied Interval Analysis: With Examples in Parameter and State Estimation,
Robust Control and Robotics}. London: Springer-Verlag.

{p 8 8 2}
Moore, Ramon E., R. Baker Kearfott, and Michael J. Cloud. 2009.
{it:Introduction to Interval Analysis}. Philadelphia: SIAM.

{p 8 8 2}
Pandian, Maharaja C. 1985. "A Convergence Test and Componentwise Error
Estimates for Newton Type Methods." {it:SIAM Journal on Numerical Analysis}
22(4): 779-791.

{p 8 8 2}
Van Hentenryck, Pascal, David McAllester, and Deepak Kapur. 1997.
"Solving Polynomial Systems Using a Branch and Prune Approach."
{it:SIAM Journal on Numerical Analysis} 34(2): 797-827.


{title:Also see}

{p 4 4 2}
{help int_utils:int_utils}, {help rowmat_utils:rowmat_utils}


