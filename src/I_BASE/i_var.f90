MODULE i_var
  USE kinds, ONLY: DP
  IMPLICIT NONE
  PUBLIC
  !... time steps
  REAL(DP)::dt !< time step in fs
  REAL(DP)::dt_ry !< time step in Ry
  REAL(DP)::curtime !< current time in fs
  INTEGER::nmax !< maximum time steps
  !... propagator iter
  INTEGER::mmax
  REAL(DP)::eps !< convergence threshold for propagator
  !... linear solver iter
  INTEGER::lmax
END MODULE i_var
