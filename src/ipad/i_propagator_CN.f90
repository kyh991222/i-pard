!> @brief Time propagator using Crank-Nicolson method. \n
!! \f$ (1+i\frac{\Delta t}{2} H^{n+1/2}_m)\psi^{n+1}_{m+1} = (1-i\frac{\Delta t}{2} H^{n+1/2}_m)\psi^n \f$ \n
!! Use self-consistent method to compute \f$ H^{n+1/2}_m \f$ \n
!! \f$ n \f$ is idx_time, \f$ m \f$ is idx_ham.
SUBROUTINE i_propagator_CN()
  USE kinds, ONLY: DP
  USE fft_base, ONLY: dffts
  USE wvfct, ONLY: npw, npwx, nbnd, current_k
  USE klist, ONLY: nks, ngk
  USE uspp, ONLY: okvan, nkb
  USE becmod, ONLY: becp, allocate_bec_type, &
                    deallocate_bec_type
  !
  USE scf, ONLY: vrs
  USE lsda_mod, ONLY: nspin
  USE noncollin_module, ONLY: npol, noncolin
  !
  USE i_const, ONLY: ZERO_DCMPLX
  USE i_var, ONLY: dt_ry
  USE e_wfc, ONLY: e_evc
  USE e_scf, ONLY: e_vrs
  IMPLICIT NONE
  LOGICAL::biter !< flag for Hamiltonian iteration
  INTEGER::idx_ham !< iterative method to solve midpoint
  INTEGER::idx_ks  !< k-point index
  COMPLEX(DP), POINTER::next_evc(:, :, :) !< next wavefunction
  COMPLEX(DP)::H_evc(npwx*npol, nbnd) ! H |evc>
  COMPLEX(DP)::S_evc(npwx*npol, nbnd) ! S |evc>
  COMPLEX(DP)::b_rhs(npwx*npol, nbnd) ! right-hand side for linear system Ax=b
  !
  biter = .TRUE.
  idx_ham = 0
  next_evc => e_evc(:, :, :, 2)
  !
  DO WHILE (biter)
    idx_ham = idx_ham + 1

    ! midpoint Hamiltonian
    vrs(:, :) = 0.0_DP
    vrs(1:dffts%nnr, 1:nspin) = 0.5D0*(e_vrs(1:dffts%nnr, 1:nspin, 1) &
                                       + e_vrs(1:dffts%nnr, 1:nspin, 2))
    DO idx_ks = 1, nks
      npw = ngk(idx_ks)
      current_k = idx_ks
      CALL g2_kin(idx_ks)

      H_evc(:, :) = ZERO_DCMPLX
      CALL allocate_bec_type(nkb, nbnd, becp)
      CALL e_h_psi(npwx, npw, nbnd, next_evc(:, :, idx_ks), H_evc)

      ! compute b (right-hand side) for linear system Ax=b
      b_rhs(:, :) = ZERO_DCMPLX
      IF (okvan) THEN
        S_evc = DCMPLX(0.0D0, 0.0D0)
        CALL s_psi(npwx, npw, nbnd, next_evc(1:npwx*npol, 1:nbnd, idx_ks), S_evc(1:npwx*npol, 1:nbnd))
        b_rhs(1:npw, 1:nbnd) = S_evc(1:npw, 1:nbnd) &
                               - DCMPLX(0.0D0, dt_ry*0.5D0)*H_evc(1:npw, 1:nbnd)
        IF (noncolin) THEN
          b_rhs(npwx + 1:npwx + npw, 1:nbnd) = S_evc(npwx + 1:npwx + npw, 1:nbnd) &
                                               - DCMPLX(0.0D0, dt_ry*0.5D0)*H_evc(npwx + 1:npwx + npw, 1:nbnd)
        END IF
      ELSE
        b_rhs(1:npw, 1:nbnd) = next_evc(1:npw, 1:nbnd, idx_ks) &
                               - DCMPLX(0.0D0, dt_ry*0.5D0)*H_evc(1:npw, 1:nbnd)
        IF (noncolin) THEN
          b_rhs(npwx + 1:npwx + npw, 1:nbnd) = next_evc(npwx + 1:npwx + npw, 1:nbnd, idx_ks) &
                                               - DCMPLX(0.0D0, dt_ry*0.5D0)*H_evc(npwx + 1:npwx + npw, 1:nbnd)
        END IF
      END IF
      ! solve linear system Ax=b
      CALL i_solver(idx_ham, b_rhs, next_evc)
      CALL deallocate_bec_type(becp)
    END DO
    biter = .FALSE.
  END DO
END SUBROUTINE i_propagator_CN
