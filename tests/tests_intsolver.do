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





end

display ""
display "ALL CURRENT INTSOLVER TESTS PASSED"