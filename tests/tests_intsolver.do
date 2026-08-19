clear all
adopath ++ "."
mata: mata clear
mata: mata mlib index

display "Testing IntSolver..."

mata:

/* ------------------------------------------------------------ */
/* Test 1: basic two-equation system from the help-file example */
/* ------------------------------------------------------------ */

real matrix test1_f(real matrix x, real scalar i)
{
    if (i==1) return(1 :- 2*x[,1]:*x[,2] :- 3*x[,1]:^2)
    if (i==2) return(1 :- x[,1]:^2 :- 3*x[,2]:^2)
}

real matrix test1_jac(real matrix x, real scalar i, real scalar j)
{
    if (i==1 & j==1) return(-2*x[,2] :- 6*x[,1])
    if (i==1 & j==2) return(-2*x[,1])
    if (i==2 & j==1) return(-2*x[,1])
    if (i==2 & j==2) return(-6*x[,2])
}

real matrix test1_fI(real matrix x, real scalar i, real scalar d)
{
    real matrix X1, X2, A, B, C, I

    X1=x[,1::2]
    X2=x[,3::4]
    I=J(rows(x),2,1)

    if (i==1) {
        A=2*int_mult(X1,X2,d)
        B=int_sub(I,A,d)
        C=3*int_mult(X1,X1,d)
        return(int_sub(B,C,d))
    }

    if (i==2) {
        A=int_mult(X1,X1,d)
        B=3*int_mult(X2,X2,d)
        C=int_sub(I,A,d)
        return(int_sub(C,B,d))
    }
}

real matrix test1_jacI(real matrix x, real scalar i,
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
}


/* Initialize and solve */

Prob=int_prob_init()

int_prob_args(Prob,2)
int_prob_f_Iform(Prob,&test1_fI())
int_prob_jac_Iform(Prob,&test1_jacI())
int_prob_f(Prob,&test1_f())
int_prob_jac(Prob,&test1_jac())

int_prob_ival(Prob,(-100,100) \ (-100,100))

int_solve(Prob)

/* There should still be candidate solution intervals */

I=int_prob_ints_vals(Prob)

assert(rows(I)>0)
assert(cols(I)==4)

/* Refine to point solutions */

int_newton_iter(Prob)

S=int_prob_pts_vals(Prob)

/* Sort so comparison does not depend on returned row order */

S=sort(S,(1,2))

expected = (-.7249360956,  .3976881766) \
           (-.4291212844, -.5214898284) \
           ( .4291212844,  .5214898284) \
           ( .7249360956, -.3976881766)

assert(rows(S)==4)
assert(cols(S)==2)

/*
Numerical Newton results need not agree to the final displayed digit,
so compare using a small tolerance.
*/

assert(max(abs(S:-expected)) < 1e-7)

printf("PASS: basic four-root solver example\n")

/* ------------------------------------------------------------ */
/* Test 2: no solution in the requested interval                */
/* ------------------------------------------------------------ */

real matrix test2_f(real matrix x, real scalar i)
{
    return(x[,1] :+ 2)
}

real matrix test2_jac(real matrix x, real scalar i, real scalar j)
{
    return(J(rows(x),1,1))
}

real matrix test2_fI(real matrix x, real scalar i, real scalar d)
{
    return(int_add(x[,1::2],J(rows(x),2,2),d))
}

real matrix test2_jacI(real matrix x, real scalar i,
                       real scalar j, real scalar d)
{
    return(J(rows(x),2,1))
}

ProbNo=int_prob_init()

int_prob_args(ProbNo,1)
int_prob_f_Iform(ProbNo,&test2_fI())
int_prob_jac_Iform(ProbNo,&test2_jacI())
int_prob_f(ProbNo,&test2_f())
int_prob_jac(ProbNo,&test2_jac())

/* x + 2 = 0 has root -2, outside [-1,1] */
int_prob_ival(ProbNo,(-1,1))

int_solve(ProbNo)

NoSol=int_prob_ints_vals(ProbNo)

assert(rows(NoSol)==0)

printf("PASS: no-solution interval handled correctly\n")

/* ------------------------------------------------------------ */
/* Test 3: mixed [0,0] and nonzero Jacobian intervals           */
/* ------------------------------------------------------------ */

real matrix test3_f(real matrix x, real scalar i)
{
    return(x[,1]:^2 :- 1)
}

real matrix test3_jac(real matrix x, real scalar i, real scalar j)
{
    return(2:*x[,1])
}

real matrix test3_fI(real matrix x, real scalar i, real scalar d)
{
    real matrix one

    one=J(rows(x),2,1)

    return(int_sub(int_mult(x,x,d),one,d))
}

real matrix test3_jacI(real matrix x, real scalar i,
                       real scalar j, real scalar d)
{
    return(int_mult(J(rows(x),2,2),x,d))
}


/*
   Give gsrow_intsolve() two boxes simultaneously.

   On [0,0], the Jacobian interval is exactly [0,0].
   On [1,2], the Jacobian interval is [2,4].

   The [0,0] box should therefore pass through this particular
   Gauss-Seidel step unchanged, while [1,2] should be contracted.
*/

ProbZero=int_prob_init()

int_prob_args(ProbZero,1)
int_prob_f_Iform(ProbZero,&test3_fI())
int_prob_jac_Iform(ProbZero,&test3_jacI())
int_prob_f(ProbZero,&test3_f())
int_prob_jac(ProbZero,&test3_jac())

int_assign(ProbZero,(0,0) \ (1,2))

gsrow_intsolve(ProbZero,1,1)

Z=int_prob_ints_vals(ProbZero)

/* Both boxes should still be represented */
assert(rows(Z)==2)
assert(cols(Z)==2)

/* The [0,0] Jacobian box must have survived unchanged */
assert(any((Z[,1]:==0):*(Z[,2]:==0)))

/* The other box should have been contracted from its upper bound of 2 */
assert(max(Z[,2])<2)

printf("PASS: mixed zero-Jacobian interval handled correctly\n")

/* ------------------------------------------------------------ */
/* Test 4: argument-count getter                                */
/* ------------------------------------------------------------ */

ProbArgs=int_prob_init()

int_prob_args(ProbArgs,3)

assert(int_prob_args_view(ProbArgs)==3)

int_prob_args(ProbArgs,7)

assert(int_prob_args_view(ProbArgs)==7)

printf("PASS: argument-count getter works correctly\n")

/* ------------------------------------------------------------ */
/* Test 5: Newton iteration limit                               */
/* ------------------------------------------------------------ */

real matrix test5_f(real matrix x, real scalar i)
{
    return(x[,1]:^2 :- 2)
}

real matrix test5_jac(real matrix x, real scalar i, real scalar j)
{
    return(2:*x[,1])
}

ProbMax=int_prob_init()

int_prob_args(ProbMax,1)
int_prob_f(ProbMax,&test5_f())
int_prob_jac(ProbMax,&test5_jac())

/* Bounds used by int_newton_iter() */
int_prob_ival(ProbMax,(0,2))

/* Start Newton's method at x=1 */
int_prob_init_pts(ProbMax,1)

/* Tell IntSolver to use the supplied starting point */
int_prob_method(ProbMax,"newton")

/* Permit exactly one Newton iteration */
int_prob_maxit(ProbMax,1)

int_newton_iter(ProbMax)

SMax=int_prob_pts_vals(ProbMax)

/*
   For f(x)=x^2-2 starting at x=1:

       x1 = 1 - (1^2-2)/(2*1) = 1.5

   With maxit=1, IntSolver should stop there.
*/

assert(rows(SMax)==1)
assert(cols(SMax)==1)
assert(abs(SMax[1,1]-1.5)<1e-10)

printf("PASS: Newton maximum-iteration limit respected\n")

end


/* ------------------------------------------------------------ */
/* Test 6: invalid solution method is rejected                   */
/* ------------------------------------------------------------ */

mata: ProbBad=int_prob_init()

capture mata: int_prob_method(ProbBad,"newon")

if _rc==0 {
    display as error "FAIL: invalid method was silently accepted"
    exit 9
}

if _rc!=3300 {
    display as error "FAIL: invalid method returned unexpected error code"
    exit 9
}

display "PASS: invalid solution method rejected correctly"

mata:

/* ------------------------------------------------------------ */
/* Test 7: one-dimensional interval solve                       */
/* ------------------------------------------------------------ */

real matrix test7_f(real matrix x, real scalar i)
{
    return(x[,1]:^2 :- 2)
}

real matrix test7_jac(real matrix x, real scalar i, real scalar j)
{
    return(2:*x[,1])
}

real matrix test7_fI(real matrix x, real scalar i, real scalar d)
{
    return(int_sub(int_mult(x,x,d),J(rows(x),2,2),d))
}

real matrix test7_jacI(real matrix x, real scalar i,
                       real scalar j, real scalar d)
{
    return(int_mult(J(rows(x),2,2),x,d))
}

Prob1D=int_prob_init()

int_prob_args(Prob1D,1)
int_prob_f_Iform(Prob1D,&test7_fI())
int_prob_jac_Iform(Prob1D,&test7_jacI())
int_prob_f(Prob1D,&test7_f())
int_prob_jac(Prob1D,&test7_jac())

int_prob_ival(Prob1D,(0,2))

int_solve(Prob1D)
int_newton_iter(Prob1D)

S1D=int_prob_pts_vals(Prob1D)

assert(rows(S1D)==1)
assert(cols(S1D)==1)
assert(abs(S1D[1,1]-sqrt(2))<1e-7)

printf("PASS: one-dimensional interval solve works correctly\n")

/* ------------------------------------------------------------ */
/* Test 8: Newton convergence at a zero-valued root              */
/* ------------------------------------------------------------ */

real matrix test8_f(real matrix x, real scalar i)
{
    return(x[,1])
}

real matrix test8_jac(real matrix x, real scalar i, real scalar j)
{
    return(J(rows(x),1,1))
}

ProbZeroRoot=int_prob_init()

int_prob_args(ProbZeroRoot,1)
int_prob_f(ProbZeroRoot,&test8_f())
int_prob_jac(ProbZeroRoot,&test8_jac())

int_prob_ival(ProbZeroRoot,(-2,2))
int_prob_init_pts(ProbZeroRoot,1)
int_prob_method(ProbZeroRoot,"newton")

int_newton_iter(ProbZeroRoot)

SZero=int_prob_pts_vals(ProbZeroRoot)

assert(rows(SZero)==1)
assert(cols(SZero)==1)
assert(abs(SZero[1,1])<1e-10)

printf("PASS: Newton convergence to zero handled correctly\n")

end






display ""
display "ALL CURRENT INTSOLVER TESTS PASSED"