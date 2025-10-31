MODULE i_var
  USE kinds, ONLY: DP
  IMPLICIT NONE
  SAVE
  PUBLIC
  !... time steps
  REAL(DP)::dt !< time step in fs
  REAL(DP)::dt_ry !< time step in Ry
  REAL(DP)::curtime !< current idx_ham time in fs

  INTEGER::idx_time = 0 !< idx of time step
  INTEGER::nmax !< maximum idx of time steps
  INTEGER::nstart = 0 !< starting idx of time steps

  !... propagator iter
  INTEGER::mmax = 20
  REAL(DP)::eps = 1.E-6_DP !< thr. for implicit hamiltonian
  !... linear solver iter
  INTEGER::lmax = 300

  !... Quantities
  REAL(DP), ALLOCATABLE::force(:, :) !< forces on atoms
END MODULE i_var
