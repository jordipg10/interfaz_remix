!> \file compute_c_nc_from_u_Newton.f90
!> \brief Computes variable activity species concentrations from component concentrations using Newton-Raphson method
!> \details This subroutine solves the nonlinear speciation problem for non-ideal solutions with a log-space
!> Newton-Raphson algorithm globalised by an Armijo backtracking line search (the scheme of
!> Newton_EI_eq_ideal), with stagnation detection, best-solution tracking and the CV_params
!> convergence tolerances. Given component concentrations and an initial guess for primary species, it
!> computes variable activity species concentrations by iteratively solving:
!> \f[
!> \mathbf{r}(\mathbf{c}_1) = \mathbf{U}_1 \mathbf{c}_1 + \mathbf{U}_2 \cdot \mathbf{c}_{2,v} - \mathbf{u} = \mathbf{0}
!> \f]
!> where:
!> - \f$ \mathbf{c}_1 \f$ = primary species concentrations
!> - \f$ \mathbf{c}_{2,v} \f$ = secondary variable activity species concentrations (mass action law,
!>   \f$ \log_{10}\mathbf{c}_{2,v} = \mathbf{S}^*_{e,v,1}\log_{10}\mathbf{c}_1 + \log_{10}\mathbf{K}^* \f$)
!> - \f$ \mathbf{U}_1 \f$ = component matrix for primary species
!> - \f$ \mathbf{U}_2 \f$ = component matrix for secondary variable activity species
!> - \f$ \mathbf{u} \f$ = component concentrations (input)
!>
!> Assumptions:
!> - Non-ideal solution behavior
!> - Initial guess for primary concentrations is provided as input (strictly positive)
!>
!> **Newton iteration in log-space** (\f$ \mathbf{p} = \log_{10}\mathbf{c}_1 \f$, removes the \f$1/c_1\f$
!> singularity of the Jacobian and keeps the concentrations positive by construction):
!> \f[
!> \mathbf{J}_p\,\Delta\mathbf{p} = -\mathbf{r}, \qquad \mathbf{J}_p(:,j) = \ln(10)\,c_{1,j}\,\mathbf{J}(:,j),
!> \qquad \mathbf{J} = \mathbf{U}_1 + \mathbf{U}_2\,\partial\mathbf{c}_{2,v}/\partial\mathbf{c}_1,
!> \qquad \mathbf{p}^{(i+1)} = \mathbf{p}^{(i)} + \alpha\,\Delta\mathbf{p}^{(i)}
!> \f]
!> The column-equilibrated system is solved with LAPACK `dgesv`.
!>
!> **Globalisation — Armijo backtracking line search** (no Levenberg-Marquardt damping): the step length
!> \f$\alpha\f$ along \f$\Delta\mathbf{p}\f$ is chosen by backtracking (\f$\alpha = 1, 1/2, 1/4, \ldots\f$,
!> at most `max_LS_tries` trials) on the merit function
!> \f$\phi(\alpha)=\tfrac12\|\mathbf{r}(\mathbf{p}+\alpha\Delta\mathbf{p})\|_2^2\f$
!> until the sufficient-decrease condition \f$\phi(\alpha)\le\phi(0)+c\,\alpha\,\phi'(0)\f$, \f$c=10^{-4}\f$,
!> holds, where \f$\phi'(0)=\mathbf{r}^T\mathbf{J}_p\Delta\mathbf{p}\f$ (\f$=-\|\mathbf{r}\|_2^2\f$ for the
!> exact Newton direction). Before the line search \f$\Delta\mathbf{p}\f$ is scaled uniformly so that
!> \f$\|\Delta\mathbf{p}\|_\infty\le\f$ `max_dp` decades (direction preserved, \f$\phi'(0)\f$ re-evaluated).
!> If the solve fails, the Newton direction is not a descent direction (\f$\phi'(0)\ge0\f$) or its line
!> search fails, the steepest-descent direction \f$-\mathbf{J}_p^T\mathbf{r}\f$ of \f$\phi\f$ is tried once.
!> If no step is accepted the iterate is kept and the iteration counts as stagnated at once (repeating it
!> would give the same result).
!>
!> **Convergence criterion (CV_params tolerances, as in Newton_EI_eq_ideal).** The iterate is accepted
!> when its residual satisfies the arithmetic AND the logarithmic tolerances,
!> \f[
!>   \|\mathbf{r}\|_\infty < \varepsilon_{\mathrm{abs}} \;\wedge\;
!>   \|\mathbf{r}\|_\infty < \varepsilon_{\mathrm{rel}}\,u_s \;\wedge\;
!>   \log_{10}\|\mathbf{r}\|_\infty < \varepsilon^{\log}_{\mathrm{abs}} \;\wedge\;
!>   \log_{10}\|\mathbf{r}\|_\infty - \log_{10}u_s < \varepsilon^{\log}_{\mathrm{rel}},
!>   \qquad u_s=\max(\|\mathbf{u}\|_\infty,\varepsilon_{\mathrm{mach}}),
!> \f]
!> (an exactly zero residual is converged), with the relative tests scaled by the component totals
!> \f$\mathbf{u}\f$ being matched. There is no round-off safeguard: tolerances the arithmetic cannot
!> resolve (e.g. an absolute tolerance below one ulp of the largest total) are not met and the call ends
!> through the iteration budget or the stagnation detection with `CV_flag = .false.`.
!>
!> Robustness features:
!> - Infeasible points: a trial point whose activity coefficient fixed point (`compute_c2v_from_c1_Picard`)
!>   does not converge is rejected and the step halved; an infeasible iterate (only possible for the
!>   initial guess or the perturbation-retry point) ends the call with the best iterate and `CV_flag = .false.`
!> - Best-solution tracking: the iterate with the smallest \f$\|\mathbf{r}\|_\infty\f$ is kept (over the
!>   whole call, perturbation retry included) and returned if convergence fails
!> - Stagnation detection: `n_stag_max` consecutive iterations without a `stag_rtol` relative decrease of
!>   \f$\|\mathbf{r}\|_\infty\f$, or one iteration in which no step could be accepted
!> - Perturbation retry: on iteration-budget exhaustion or stagnation, restart once from the geometric
!>   mean (log-space midpoint) of the initial guess and the best iterate,
!>   \f$ c_{1,j}^{\text{retry}} = \sqrt{\max(c_{1,j}^{\text{ig}},\,\texttt{tiny}) \cdot \max(c_{1,j}^{\text{best}},\,\texttt{tiny})} \f$,
!>   resetting the iteration and stagnation counters. A second exhaustion/stagnation returns the best
!>   iterate (re-speciated for consistency) with `CV_flag = .false.`: a residual outside the tolerances
!>   is never accepted as converged.
!>
!> \param[in,out] this Aqueous chemistry class object; on exit its primary and secondary variable
!>                     activity concentrations are those of the returned conc_nc
!> \param[in] c1_ig Initial guess for primary species concentrations
!> \param[in] conc_comp Component concentrations
!> \param[out] conc_nc Variable activity species concentrations (already allocated); the converged
!>                     solution, or the best iterate seen when CV_flag is .false.
!> \param[out] niter Number of Newton iterations performed since the last (re)start [-]
!> \param[out] CV_flag Convergence flag: TRUE if converged, FALSE otherwise [-]
!> \warning A diagnostic line is printed to stdout on the iteration-budget failure exit (the stagnation
!>          failure exit is silent, as in Newton_EI_eq).
!> \sa Newton_EI_eq

subroutine compute_c_nc_from_u_Newton(this,c1_ig,c2v_ig,conc_comp,conc_nc,niter,CV_flag)
    use aqueous_chemistry_m, only: aqueous_chemistry_c, sim_num_time_steps, spec_fail_print_max_steps  !< Import aqueous chemistry class for speciation methods and the print gate of the failure diagnostic
    implicit none                                       !< Enforce explicit variable declarations
!> Arguments
    class(aqueous_chemistry_c) :: this                 !< Aqueous chemistry class object [-]
    real(kind=8), intent(in) :: c1_ig(:)               !< Initial guess for primary species concentrations (n_p)
    real(kind=8), intent(in) :: c2v_ig(:)              !< Initial guess for secondary variable activity concentrations
    real(kind=8), intent(in) :: conc_comp(:)           !< Component concentrations (total element concentrations) (n_p)
    real(kind=8), intent(out) :: conc_nc(:)            !< Variable activity species concentrations (already allocated) (n_v)
    integer(kind=4), intent(out) :: niter              !< Number of Newton iterations performed [-]
    logical, intent(out) :: CV_flag                    !< Convergence flag: .true. if converged, .false. otherwise [-]
!> Local variables for speciation algebra dimensions, Jacobian and residual
    integer(kind=4) :: i,n_e,n_p,n_v                  !< Loop index; num equilibrium reactions (= n_v - n_p); num primary species; num variable activity species [-]
    real(kind=8), allocatable :: c2v_ideal(:)          !< Ideal secondary variable activity species concentrations (n_e)
    real(kind=8), allocatable :: dc2v_dc1(:,:)        !< Jacobian \f$ \partial \mathbf{c}_{2,v}/\partial \mathbf{c}_1 \f$ for ideal solution (n_e x n_p)
    real(kind=8), allocatable :: residual(:)           !< Newton residual \f$ \mathbf{r} = \mathbf{U}_1 \mathbf{c}_1 + \mathbf{U}_2 \mathbf{c}_{2,v} - \mathbf{u} \f$ (n_p)
    real(kind=8), allocatable :: residual_trial(:)     !< Trial residual vector at the line-search candidate point (n_p)
    real(kind=8), allocatable :: log_gamma_var_act_ideal(:)  !< Log10 activity coefficients for variable activity species (all zero for aqueous species) (n_v)
!> Log-space Newton variables: \f$ \mathbf{p} = \log_{10}(\mathbf{c}_1) \f$
    real(kind=8), allocatable :: log_c1(:)             !< Log10 primary concentrations \f$ p_j = \log_{10}(c_{1,j}) \f$ [-] (n_p)
    real(kind=8), allocatable :: Delta_p(:)            !< Search direction in log-space: Newton step or steepest descent \f$-\mathbf{J}_p^T\mathbf{r}\f$ [-] (n_p)
    real(kind=8), allocatable :: mat_lin_syst_p(:,:)   !< Log-space Jacobian \f$ J_p(:,j) = \ln(10)\,c_{1,j}\,J(:,j) \f$ [-] (n_p x n_p)
    real(kind=8), allocatable :: mat_lin_syst_eq(:,:)  !< Column-equilibrated copy of the log-space Jacobian (overwritten by dgesv) [-] (n_p x n_p)
    real(kind=8), allocatable :: col_scale(:)          !< Column scaling factors of the equilibration [-] (n_p)
    integer(kind=4), allocatable :: ipiv_dgesv(:)      !< Pivot index array for LAPACK dgesv (n_p)
    integer(kind=4) :: info_dgesv                      !< Return code from LAPACK dgesv (0 = success)
    real(kind=8), parameter :: ln10 = log(10d0)        !< Natural logarithm of 10: \f$ \ln(10) \approx 2.302585 \f$ [-]
    real(kind=8), parameter :: max_dp = 10d0           !< Maximum allowed log-step magnitude per primary species (ten orders of magnitude) [-]
    real(kind=8) :: scale_factor                        !< \f$\|\Delta\mathbf{p}\|_\infty\f$ before bounding; the step is multiplied by max_dp/scale_factor when it exceeds max_dp [-]
!> Search direction and Armijo line search variables
    integer(kind=4) :: i_dir                           !< Direction attempt counter (at most two: Newton, then steepest descent) [-]
    logical :: use_sd                                   !< Current direction is steepest descent \f$-\mathbf{J}_p^T\mathbf{r}\f$
    logical :: sing_flag                                !< .true. if dgesv failed or the Newton step contains NaN/huge values
    real(kind=8) :: alpha                              !< Step length \f$ \alpha \in (0,1] \f$, halved on each backtrack [-]
    integer(kind=4) :: i_LS                            !< Line search backtracking counter [-]
    integer(kind=4), parameter :: max_LS_tries = 10    !< Maximum number of line-search trials per direction (\f$\alpha_{\min} = 2^{-9}\f$) [-]
    real(kind=8), parameter :: c_armijo = 1d-4         !< Armijo sufficient-decrease constant \f$c\f$ [-]
    logical :: step_accepted                           !< Flag: .true. if the line search accepted a step
    real(kind=8) :: phi0                               !< Merit function \f$\phi(0)=\tfrac12\|\mathbf{r}\|_2^2\f$ at the current iterate
    real(kind=8) :: dphi0                              !< \f$\phi'(0)=\mathbf{r}^T\mathbf{J}_p\Delta\mathbf{p}\f$: directional derivative of \f$\phi\f$ along the direction actually used (must be < 0)
    real(kind=8) :: phi_trial                          !< Merit function \f$\phi(\alpha)\f$ at the trial point
    real(kind=8), allocatable :: conc_nc_save(:)       !< Saved concentrations for line-search rollback (n_v)
!> Convergence criterion (CV_params tolerances)
    real(kind=8) :: eps_d                               !< Machine epsilon epsilon(1d0) [-]
    real(kind=8) :: abs_tol                             !< Absolute convergence tolerance (cached from CV_params)
    real(kind=8) :: rel_tol                             !< Relative convergence tolerance (cached from CV_params)
    real(kind=8) :: log_abs_tol                         !< Log absolute tolerance (cached from CV_params)
    real(kind=8) :: log_rel_tol                         !< Log relative tolerance (cached from CV_params)
    real(kind=8) :: u_scale                             !< Relative-tolerance scale \f$\max(\|\mathbf{u}\|_\infty,\varepsilon_{\mathrm{mach}})\f$ (loop invariant)
    real(kind=8) :: res_norm                            !< \f$\|\mathbf{r}\|_\infty\f$ at the current iterate
!> Stagnation detection and best-solution tracking variables
    integer(kind=4) :: niter_Pic                        !< Number of Picard iterations performed
    logical :: CV_Pic                                !< Convergence flag for Picard iterations
    real(kind=8), allocatable :: conc_nc_best(:)       !< Best concentrations found across all iterations (n_v)
    real(kind=8) :: best_res_norm                      !< Smallest \f$\|\mathbf{r}\|_\infty\f$ encountered
    real(kind=8) :: res_norm_prev                      !< Reference residual norm for the stagnation test (last value that improved by at least stag_rtol)
    integer(kind=4) :: n_stag                          !< Counter of consecutive stagnation iterations; set to n_stag_max at once when no step could be accepted [-]
    integer(kind=4), parameter :: n_stag_max = 20      !< Max allowed stagnation iterations before the perturbation retry / exit [-]
    real(kind=8), parameter :: stag_rtol = 1d-3        !< Relative tolerance: stagnation if the residual norm does not fall below \f$(1 - \text{stag\_rtol})\f$ times its reference [-]
    logical :: retry_applied                            !< Whether the perturbation retry has been attempted (at most once per call) [-]
    logical :: skip_eval                                !< Skip residual/secondary recomputation after an accepted step (reuse the trial evaluation)
!> Cached loop-invariant parameters (avoid repeated deep struct dereferences per iteration)
    integer(kind=4) :: niter_max                        !< Maximum Newton iterations (cached from CV_params)
    real(kind=8), allocatable :: comp_mat(:,:)          !< Full component matrix (cached, n_p x n_v) for residual computation
    real(kind=8), allocatable :: U1(:,:)                !< Component matrix slice for primary species comp_mat(:,1:n_p) (cached)
    real(kind=8), allocatable :: U2(:,:)                !< Component matrix slice for secondary species comp_mat(:,n_p+1:n_v) (cached)

!> Pre-Process: Initialize variables and allocate arrays
    CV_flag=.false.                                    !< Assume non-convergence until proven otherwise
    n_e=this%solid_chemistry%reactive_zone%speciation_alg%num_eq_reactions   !< Extract number of equilibrium reactions from speciation algebra
    n_p=this%solid_chemistry%reactive_zone%speciation_alg%num_prim_species   !< Extract number of primary species from speciation algebra
    n_v=this%solid_chemistry%reactive_zone%speciation_alg%num_var_act_species !< Extract total number of variable activity species
    if (n_v/=n_p+n_e) error stop "compute_c_nc_from_u_Newton: num_var_act_species /= num_prim_species + num_eq_reactions"
    !> Cache loop-invariant parameters from deep struct dereferences
    niter_max=this%solid_chemistry%reactive_zone%CV_params%niter_max !< Cache max Newton iterations
    abs_tol=this%solid_chemistry%reactive_zone%CV_params%abs_tol     !< Cache absolute tolerance
    rel_tol=this%solid_chemistry%reactive_zone%CV_params%rel_tol     !< Cache relative tolerance
    log_abs_tol=this%solid_chemistry%reactive_zone%CV_params%log_abs_tol !< Cache log absolute tolerance
    log_rel_tol=this%solid_chemistry%reactive_zone%CV_params%log_rel_tol !< Cache log relative tolerance
    eps_d=epsilon(1d0)                                 !< Cache machine epsilon
    u_scale=max(maxval(abs(conc_comp)),eps_d)          !< Relative-tolerance scale: the component totals being matched (never zero)
    !> Cache component matrix slices (avoid repeated deep dereference + slicing each iteration)
    comp_mat=this%solid_chemistry%reactive_zone%speciation_alg%comp_mat !< Cache full component matrix
    U1=comp_mat(:,1:n_p) !< Primary species slice
    U2=comp_mat(:,n_p+1:n_v) !< Secondary species slice
    log_gamma_var_act_ideal=this%compute_log_act_coeffs_var_act_ideal()     !< Retrieve \f$ \log_{10}(\gamma_i) \f$ for all variable activity species (zero for aqueous species)
    if (n_e>0) then                                    !< Mass-action data of the secondary species (used by the speciation)
        if (.not. allocated(this%solid_chemistry%reactive_zone%speciation_alg%Se_nc_1_star)) &
            error stop "compute_c_nc_from_u_Newton: Se_nc_1_star not allocated"
        if (.not. allocated(this%logK_star)) error stop "compute_c_nc_from_u_Newton: logK_star not allocated"
        if (size(this%logK_star)/=n_e) error stop "compute_c_nc_from_u_Newton: size(logK_star) /= num_eq_reactions"
    end if
    !> Allocate residual vectors (n_p) and Jacobian (n_e x n_p)
    allocate(residual(n_p),residual_trial(n_p),dc2v_dc1(n_e,n_p))
    !> Allocate log-space Newton arrays: log concentrations, step, Jacobian matrices (n_p x n_p), equilibration and pivots
    allocate(log_c1(n_p),Delta_p(n_p),mat_lin_syst_p(n_p,n_p),mat_lin_syst_eq(n_p,n_p),col_scale(n_p),ipiv_dgesv(n_p))
    !> Allocate line search state-save array (n_v) and best-solution tracker (n_v)
    allocate(conc_nc_save(n_v),conc_nc_best(n_v))
    allocate(c2v_ideal(n_e))
    niter=0                                            !< Reset iteration counter
    n_stag=0                                           !< Reset stagnation counter
    res_norm_prev=huge(1d0)                            !< Initialize reference residual norm to machine-maximum so first iterate always improves
    best_res_norm=huge(1d0)                            !< Initialize best residual norm to machine-maximum
    retry_applied=.false.                              !< Perturbation retry not yet attempted
    skip_eval=.false.                                  !< No accepted step yet; must compute residual

!> Initialize primary species concentrations \f$ \mathbf{c}_1 \f$ with the user-supplied initial guess
    conc_nc(1:n_p)=c1_ig
    call this%set_conc_prim_species(conc_nc(1:n_p))    !< Object state consistent with conc_nc even if the guess is already converged
    call this%set_conc_sec_var_act_species(c2v_ig) !< 
!> Process: Newton-Raphson iteration loop with Armijo line search in log-space
    newton_loop: do                                    !< Begin main Newton iteration loop
        niter=niter+1                                  !< Increment Newton iteration counter
        if (niter>niter_max) then                      !< Exceeded iteration budget?
            if (.not. retry_applied) then               !< Has perturbation retry been tried yet?
                call perturbation_retry()               !< Restart once from the geometric mean of the initial guess and the best iterate
                cycle newton_loop                       !< Restart Newton loop with perturbed initial guess
            end if                                      !< End retry guard
            call finish_with_best()                     !< Return the best iterate (CV_flag stays .false.: outside the tolerances)
            if (sim_num_time_steps<=spec_fail_print_max_steps) &  !< Silent in long simulations (more than spec_fail_print_max_steps time steps)
                print *, "Too many Newton iterations in speciation, best ||r||_inf =", best_res_norm  !< Report failure
            exit newton_loop                            !< Leave Newton loop
        end if                                          !< End max-iteration guard
    !> Compute secondary species and residual (skipped if reusing the accepted line-search evaluation)
        if (skip_eval) then                            !< Reuse residual from accepted line-search step
            skip_eval = .false.                         !< Consume flag; next iteration will recompute unless step accepted again
            residual = residual_trial                   !< Already evaluated at the current conc_nc
        else                                            !< Compute fresh secondary species and residual
            call this%compute_c2v_from_c1_ideal(conc_nc(1:n_p),log_gamma_var_act_ideal,c2v_ideal)  !< Initial guess secondary variable activity species concentrations
            call this%compute_c2v_from_c1_Picard(conc_nc(1:n_p),c2v_ideal,conc_nc(n_p+1:n_v),niter_Pic,CV_Pic)  !< Mass-action law
            if (.not. CV_Pic) then                      !< Infeasible iterate (activity coefficient fixed point diverged): no Newton step is possible from it
                if (best_res_norm<huge(1d0)) then       !< Return the best iterate seen, if any
                    call finish_with_best()
                else                                    !< None (initial guess): return the guess, which is the object's state
                    conc_nc(n_p+1:n_v)=c2v_ig
                end if                                  !< End best-iterate check
                exit newton_loop                        !< Leave with CV_flag = .false.
            end if                                      !< End feasibility check
            residual=-conc_comp                         !< Initialise with \f$-\mathbf{u}\f$
            call dgemv('N',n_p,n_v,1d0,comp_mat,n_p,conc_nc,1,1d0,residual,1)  !< \f$ \mathbf{r} = \mathbf{U}\mathbf{c}_{nc} - \mathbf{u} \f$ via BLAS (no temporary)
        end if                                          !< End skip_eval check
        res_norm=maxval(abs(residual))                 !< \f$\|\mathbf{r}\|_\infty\f$
    !> Track best solution: keep the iterate with the smallest residual norm
        if (res_norm<best_res_norm) then
            best_res_norm=res_norm
            conc_nc_best=conc_nc
        end if
    !> Convergence check (CV_params tolerances): arithmetic (abs AND rel) AND logarithmic (log-abs AND
    !> log-rel) tests on ||r||_inf, the relative ones scaled by u_scale; an exactly zero residual is
    !> converged (the logarithmic tests are undefined for it). No round-off safeguard.
        if (res_norm==0d0) then
            CV_flag=.true.
        else
            CV_flag=(res_norm<abs_tol .and. res_norm<rel_tol*u_scale) .and. &
                (log10(res_norm)<log_abs_tol .and. (log10(res_norm)-log10(u_scale))<log_rel_tol)
        end if
        if (CV_flag) exit newton_loop                  !< Leave Newton loop — converged
    !> Compute Jacobian \f$ \partial\mathbf{c}_{2,v}/\partial\mathbf{c}_1 \f$ analytically for non-ideal solution
        call this%compute_dc2v_dc1(conc_nc(1:n_p),conc_nc(n_p+1:n_v),dc2v_dc1)
    !> Assemble log-space Jacobian: \f$ J_p(:,j) = \ln(10)\,c_{1,j}\,(\mathbf{U}_1 + \mathbf{U}_2\,\partial\mathbf{c}_{2,v}/\partial\mathbf{c}_1)_{:,j} \f$
        mat_lin_syst_p=U1                               !< Start with the primary block
        if (n_e>0) call dgemm('N','N',n_p,n_p,n_e,1d0,U2,n_p,dc2v_dc1,n_e,1d0,mat_lin_syst_p,n_p)  !< \f$\mathbf{U}_1 + \mathbf{U}_2\,\partial\mathbf{c}_{2,v}/\partial\mathbf{c}_1\f$ in place
        do i=1,n_p
            log_c1(i)=log10(max(conc_nc(i),tiny(1d0))) !< Clamp to tiny to avoid log(0)
            mat_lin_syst_p(:,i)=ln10*conc_nc(i)*mat_lin_syst_p(:,i) !< Transform column j to log-space in-place
        end do
    !> Save current concentrations for line search recovery
        conc_nc_save=conc_nc
        step_accepted=.false.                          !< No step accepted yet
    !> Newton direction from the column-equilibrated system (improves conditioning when the
    !> concentrations span many orders of magnitude); dgesv overwrites the copy with the LU factors
        mat_lin_syst_eq=mat_lin_syst_p
        do i=1,n_p
            col_scale(i)=maxval(abs(mat_lin_syst_eq(:,i)))  !< Infinity norm of column
            if (col_scale(i)<tiny(1d0)) col_scale(i)=1d0    !< Guard against zero columns
            mat_lin_syst_eq(:,i)=mat_lin_syst_eq(:,i)/col_scale(i) !< Normalise column
        end do
        Delta_p=-residual                              !< RHS = \f$-\mathbf{r}\f$ (overwritten with the solution on exit)
        call dgesv(n_p,1,mat_lin_syst_eq,n_p,ipiv_dgesv,Delta_p,n_p,info_dgesv)  !< LAPACK LU with partial pivoting
        sing_flag=(info_dgesv/=0)                      !< dgesv returned an error code
        if (.not. sing_flag) then                      !< Only unscale/scan if dgesv succeeded
            Delta_p=Delta_p/col_scale                  !< Recover \f$\Delta\mathbf{p}\f$ of the unscaled system
            sing_flag=any(Delta_p/=Delta_p) .or. maxval(abs(Delta_p))>1d20  !< NaN (x/=x) + overflow check
        end if                                          !< End dgesv-success guard
        use_sd=sing_flag                               !< Unusable Newton step: start directly with steepest descent
        if (use_sd) Delta_p=-matmul(residual,mat_lin_syst_p)  !< \f$-\mathbf{J}_p^T\mathbf{r}\f$
        dir_loop: do i_dir=1,2                         !< At most two directions: Newton, then steepest descent
            dphi0=dot_product(residual,matmul(mat_lin_syst_p,Delta_p))  !< \f$\phi'(0)=\mathbf{r}^T\mathbf{J}_p\Delta\mathbf{p}\f$ (descent iff < 0)
            if (dphi0>=0d0) then                       !< Not a descent direction: Armijo cannot be satisfied
                if (use_sd) exit dir_loop              !< \f$\mathbf{J}_p^T\mathbf{r}=0\f$ to round-off: stationary point of \f$\phi\f$, no step possible
                use_sd=.true.                          !< Switch to steepest descent
                Delta_p=-matmul(residual,mat_lin_syst_p)  !< \f$-\mathbf{J}_p^T\mathbf{r}\f$
                cycle dir_loop                         !< Re-check descent with the new direction
            end if                                      !< End descent check
        !> Uniform step bounding: scale \f$\Delta\mathbf{p}\f$ so that \f$\|\Delta\mathbf{p}\|_\infty \le \text{max\_dp}\f$ (preserves direction)
            scale_factor=maxval(abs(Delta_p))
            if (scale_factor>max_dp) Delta_p=Delta_p*(max_dp/scale_factor)
            phi0=5d-1*sum(residual**2)                 !< \f$\phi(0)\f$
            dphi0=dot_product(residual,matmul(mat_lin_syst_p,Delta_p))  !< \f$\phi'(0)\f$ of the (possibly rescaled) direction actually used
        !> Armijo backtracking line search in log-space: \f$ \alpha = 1, 0.5, 0.25, \ldots \f$ until
        !> \f$\phi(\alpha)\le\phi(0)+c\,\alpha\,\phi'(0)\f$
            alpha=1d0                                  !< Start with full step
            do i_LS=1,max_LS_tries
            !> Update primary concentrations: \f$ c_{1,j} = 10^{p_j^{\text{old}} + \alpha\,\Delta p_j} \f$ (positive by construction)
                do i=1,n_p
                    conc_nc(i)=10d0**(log_c1(i)+alpha*Delta_p(i))
                end do
            !> Update internal state and recompute secondary species at trial point
                call this%set_conc_prim_species(conc_nc(1:n_p))
                call this%compute_c2v_from_c1_ideal(conc_nc(1:n_p),log_gamma_var_act_ideal,c2v_ideal)
                call this%compute_c2v_from_c1_Picard(conc_nc(1:n_p),c2v_ideal,conc_nc(n_p+1:n_v),niter_Pic,CV_Pic)  !< Mass-action law
                if (.not. CV_Pic) then                  !< Infeasible trial point (activity coefficient fixed point diverged): reject it and backtrack
                    alpha=alpha*0.5d0
                    cycle
                end if                                  !< End feasibility check
            !> Evaluate trial residual and merit function at the candidate point
                residual_trial=-conc_comp
                call dgemv('N',n_p,n_v,1d0,comp_mat,n_p,conc_nc,1,1d0,residual_trial,1)  !< \f$\mathbf{U}\mathbf{c}-\mathbf{u}\f$ via BLAS
                phi_trial=5d-1*sum(residual_trial**2)  !< \f$\phi(\alpha)\f$ (NaN fails the test below)
                if (phi_trial<=phi0+c_armijo*alpha*dphi0) then  !< Armijo sufficient decrease
                    step_accepted=.true.
                    skip_eval=.true.                   !< Signal next iteration to reuse this evaluation
                    exit
                end if
                alpha=alpha*0.5d0                      !< Halve step length for next backtrack attempt
            end do
            if (step_accepted) exit dir_loop           !< Done for this Newton iteration
            conc_nc=conc_nc_save                       !< Line search failed: restore the pre-step state
            call this%set_conc_prim_species(conc_nc(1:n_p))
            if (use_sd) exit dir_loop                  !< Steepest descent failed too: no step this iteration
            use_sd=.true.                              !< Retry once with steepest descent
            Delta_p=-matmul(residual,mat_lin_syst_p)   !< \f$-\mathbf{J}_p^T\mathbf{r}\f$
        end do dir_loop                                 !< End direction loop
    !> Stagnation detection: a rejected step counts as full stagnation at once (the state is unchanged,
    !> so every following iteration would repeat this one exactly); otherwise check whether the
    !> residual norm fell below \f$(1-\text{stag\_rtol})\f$ times its reference value
        if (.not. step_accepted) then
            n_stag=n_stag_max                          !< Go straight to the retry / exit
        else if (res_norm<res_norm_prev*(1d0-stag_rtol)) then
            n_stag=0                                   !< Sufficient improvement: reset stagnation counter
            res_norm_prev=res_norm
        else
            n_stag=n_stag+1                            !< No sufficient improvement: increment stagnation counter
        end if
        if (n_stag>=n_stag_max) then                   !< Stagnation limit reached?
            if (.not. retry_applied) then               !< Has perturbation retry been tried yet?
                call perturbation_retry()               !< Restart once from the geometric mean of the initial guess and the best iterate
                cycle newton_loop                       !< Restart Newton loop with perturbed initial guess
            end if                                      !< End stagnation retry guard
            call finish_with_best()                     !< Return the best iterate (CV_flag stays .false.)
            exit newton_loop                            !< Stagnated: leave the Newton loop
        end if                                          !< End stagnation-limit check
    end do newton_loop                                  !< End main Newton iteration loop

contains
    !> Perturbation retry: restart from the geometric mean (log-space midpoint) of the initial guess
    !> and the best iterate, resetting the iteration and stagnation counters (the best iterate is kept)
    subroutine perturbation_retry()
        integer(kind=4) :: k
        retry_applied=.true.                           !< Mark retry as used (only one attempt allowed per call)
        do k=1,n_p
            conc_nc(k)=sqrt(max(c1_ig(k),tiny(1d0))*max(conc_nc_best(k),tiny(1d0)))  !< Geometric mean of initial guess and best iterate
        end do
        call this%set_conc_prim_species(conc_nc(1:n_p))
        niter=0                                        !< Reset Newton iteration counter for fresh restart
        n_stag=0                                       !< Reset stagnation counter
        res_norm_prev=huge(1d0)                        !< Reset reference residual norm to \f$+\infty\f$
        skip_eval=.false.                              !< Force re-evaluation after retry
    end subroutine perturbation_retry

    !> Restore the best iterate and re-speciate for consistency (object state = returned conc_nc)
    subroutine finish_with_best()
        conc_nc=conc_nc_best
        call this%set_conc_prim_species(conc_nc(1:n_p))
        call this%compute_c2v_from_c1_ideal(conc_nc(1:n_p),log_gamma_var_act_ideal,c2v_ideal)
        call this%compute_c2v_from_c1_Picard(conc_nc(1:n_p),c2v_ideal,conc_nc(n_p+1:n_v),niter_Pic,CV_Pic)  !< Mass-action law
    end subroutine finish_with_best
end subroutine                                          !< End compute_c_nc_from_u_Newton