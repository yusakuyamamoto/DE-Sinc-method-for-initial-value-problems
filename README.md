# DE-Sinc-method-for-initial-value-problems

1．Files

  DE_Sinc_Jacobi_original.f:   Original file of the DE-Sinc method that solves the nonlinear equation by either Jacobi or Gauss-Seidel iteration.

  Below are the set of extended programs that solve the nonlinear equation by either Jacobi iteration, Gauss-Seidel iteration or Newton's method.
  
  They also compute the reference solution using 80-digit arithmetic. For this purpose, additional Python programs are used.
  
    DE_Sinc_Jacobi.f     Fortran main program. isolver=2 corresponds to Newton's method.
    
    reference80.py       Python program to compute the 80-digit reference solution.
    
    run_experiments.py   Solves the nonlinear equation by the three methods and evaluate the errors against the reference solution.
    
    Makefile             See this fle for the procedure of compilation.
    
    case.nml             Results of ipat=3 (Example 3), N=64 and isolver=2. The reference solution is required.
    
    export.nml           Output the coefficients of the above problem for computing the reference solution.
    
    weights.nml          Compute the value of w for all problems and for N=2,...,128.
    
    test_revision.py     Check the solutions of all problems against those of the original implementation, DE_Sinc_Jacobi_original.f.
