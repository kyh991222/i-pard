!> @brief Time propagator using Crank-Nicolson method. \n
!! \f$ (1+i\frac{\Delta t}{2} H^{n+1/2}_m)\psi^{n+1}_{m+1} = (1-i\frac{\Delta t}{2} H^{n+1/2}_m)\psi^n \f$ \n
!! Use self-consistent method to compute \f$ H^{n+1/2}_m \f$ \n
!! \f$ n \f$ is idx_time, \f$ m \f$ is idx_ham.
SUBROUTINE i_propagator_CN()
  USE kinds, ONLY: DP
  USE fft_base, ONLY: dffts
  USE scf, ONLY: vrs
  !
  USE lsda_mod, ONLY: nspin
  !
  USE e_scf, ONLY: e_vrs
  !
  IMPLICIT NONE
  LOGICAL::bHam !< flag for Hamiltonian iteration
  INTEGER::idx_ham !< iterative method to solve midpoint Hamiltonian
  !
  bHam = .TRUE.
  idx_ham = 0
  DO WHILE (bHam)
    idx_ham = idx_ham + 1

    ! midpoint Hamiltonian
    vrs(:, :) = 0.0_DP
    vrs(1:dffts%nnr, 1:nspin) = 0.5D0*(e_vrs(1:dffts%nnr, 1:nspin, 1) &
                                       + e_vrs(1:dffts%nnr, 1:nspin, 2))
    bHam = .FALSE.
  END DO
END SUBROUTINE i_propagator_CN
