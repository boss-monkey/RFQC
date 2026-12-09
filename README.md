# RFQC
This program is a representative 1D MATLAB implementation of the RFQC finite-volume method. It is a shock-capturing scheme for compressible transcritical and phase-change flows governed by the Peng-Robinson equation of state under the Homogeneous Equilibrium Model framework.

- RFQC Scheme Construction:
  The formulation and numerical discretization of the RFQC method follow:
  H. Bai, W. Xie, Y. Yang, P. Yi, M. Sun  (2026), "An oscillation-free real fluid quasi-conservative finite volume method for transcritical and phase-change flows", Journal of Computational Physics, Vol. 564, 115156.

- Regularization Strategy:
  The localized initial-value regularization used to suppress the Liquid-Upwind Anomaly (LUA) follows:  H. Bai, W. Xie, Y. Yang, P. Yi, M. Sun H. Bai, Y. Yang, W. Xie, P. Yi, M. Sun. (2026), "How to Recover Oscillation-Free Pressure for Real Fluids in Finite-Volume Methods: The RFQC Method and Its Liquid-Upwind Anomaly".


