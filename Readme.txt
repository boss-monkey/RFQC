1D RFQC Finite-Volume Solver for Transcritical and Phase-Change Flows


1. OVERVIEW
--------------------------------------------------------------------------------
# RFQC
This program is a representative 1D MATLAB implementation of the RFQC finite-volume method. It is a shock-capturing scheme for compressible transcritical and phase-change flows governed by the Peng-Robinson equation of state under the Homogeneous Equilibrium Model framework.

- RFQC Scheme Construction:
  The formulation and numerical discretization of the RFQC method follow:
  H. Bai, W. Xie, Y. Yang, P. Yi, M. Sun  (2026), "An oscillation-free real fluid quasi-conservative finite volume method for transcritical and phase-change flows", Journal of Computational Physics, Vol. 564, 115156.

- Regularization Strategy:
  The localized initial-value regularization used to suppress the Liquid-Upwind Anomaly (LUA) follows:  
  H. Bai, W. Xie, Y. Yang, P. Yi, M. Sun H. Bai, Y. Yang, W. Xie, P. Yi, M. Sun. (2026), "How to Recover Oscillation-Free Pressure for Real Fluids in Finite-Volume Methods: The RFQC Method and Its Liquid-Upwind Anomaly".

2. REQUIREMENTS & USAGE
--------------------------------------------------------------------------------
- Environment: MATLAB (standard installation; no additional toolboxes required).
- Quick Start: Open MATLAB in the root directory of this code and run:

      RFQC_main

  All initial conditions, grid settings, regularization parameters, and
  boundary conditions are configured in RFQC_main.m.


3. FILE STRUCTURE
--------------------------------------------------------------------------------
[Main Driver]
- RFQC_main.m
    Main script for initializing the 1D flow field (with localized interface
    regularization), advancing the solution in time, and outputting results.

[Finite-Volume Discretization & Fluxes]
- Numerical_flux_HLLC_Consistent.m
    HLLC approximate Riemann solver.
- cal_Reconstruct_MUSCL_minmod.m
    Second-order MUSCL spatial reconstruction with the minmod slope limiter.
- cal_flux.m
    Evaluation of the physical convective fluxes.
- U_to_W.m
    Conversion from conservative variables to primitive variables (including
    oscillation-free pressure recovery).
- W_to_U.m
    Conversion from primitive variables to conservative variables.

[Peng-Robinson EOS & Phase Equilibrium]
- cal_PR.m
    Parameters of PR EOS calculation.
- EOS_PR_drho.m
    Analytical partial derivative (dp/drho)_T for the PR EOS.
- EOS_PR_dT.m
    Analytical partial derivative (dp/dT)_rho for the PR EOS.
- cal_T_EOS_PR.m
    Temperature calculation.
- cal_T_saturation.m
    Vapor-liquid saturation temperature solver.
- cal_eq_parameter.m
    Two-phase equilibrium mixture parameters calculation.
- cal_xiS_and_e0S.m
    Computation of the thermodynamic parameters (xi and E_0) required by the RFQC.

[Thermodynamic & Fluid Properties]
- cal_critical_parameter.m
    Fluid critical properties (T_c, p_c, rho_c, omega, etc.).
- cal_energy.m
    Internal and total energy evaluation.
- cal_entropy.m
    Specific entropy evaluation.
- cal_capacity.m
    Isochoric specific heat capacity (c_v).
- cal_capacity_p.m
    Isobaric specific heat capacity (c_p).
- cal_c_rho_T.m
    Speed of sound c(rho, T).
- cal_dsdrho_dT.m
    Partial derivatives of entropy with respect to density and temperature.
