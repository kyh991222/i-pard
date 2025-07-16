MODULE i_io
  IMPLICIT NONE
  PRIVATE
  !
  INTEGER, PUBLIC:: energy_step
  INTEGER, PUBLIC:: wfc_step
  !
  PUBLIC::i_io_open, i_io_close
  PUBLIC::i_write_energy, i_write_wfc
  !
  ! ... IO units
  !> io unit for total energy
  INTEGER, PUBLIC, PARAMETER::iunetot = 200
  CHARACTER(len=20)::file_etot = "Etot.txt"
  !> io unit for eigenvalues
  INTEGER, PUBLIC, PARAMETER::iuneigen = 201
  CHARACTER(len=20)::file_eigen = "eigen.txt"
  !> io unit for energy sum
  INTEGER, PUBLIC, PARAMETER::iunesum = 202
  CHARACTER(len=20)::file_esum = "Esum.txt"
  !> io unit for atomic position
  INTEGER, PUBLIC, PARAMETER::iunpos = 203
  CHARACTER(len=20)::file_pos = "pos.txt"
  !> io unit for window
  INTEGER, PUBLIC, PARAMETER::iunwin = 204
CONTAINS
  !> TODO: IO files.
  SUBROUTINE i_io_open()
    USE e_motion, ONLY: lmotion
    OPEN (iunetot, file=file_etot)
    WRITE (iunetot, 42914) 'etot(eV)', 'hartree', 'XC', 'ewald', 'eigen sum', '[hubbard]', '[paw]'
    OPEN (iuneigen, file=file_eigen)
    WRITE (iuneigen, 42915) 'eigenvalues(eV)'
    IF (lmotion) THEN
      OPEN (iunesum, file=file_esum)
      WRITE (iunesum, 42914) 'etot+ekin(eV)', 'etot', 'ekin', 'temper.(K)'
      OPEN (iunpos, file=file_pos)
      WRITE (iunpos, 42915) 'XYZs(Angstrom)'
    END IF
42914 FORMAT('#    time(fs)', 99(1X, A18))
42915 FORMAT('#    time(fs)', 3X, A)
  END SUBROUTINE i_io_open
  !
  SUBROUTINE i_io_close()
    USE e_motion, ONLY: lmotion
    CLOSE (iunetot)
    CLOSE (iuneigen)
    IF (lmotion) THEN
      CLOSE (iunesum)
      CLOSE (iunpos)
    END IF
  END SUBROUTINE i_io_close
  ! ==============================
  SUBROUTINE i_write_energy()
    USE i_var, ONLY: idx_time
    USE e_wvfct, ONLY: e_next_evc
    IF (MOD(idx_time, energy_step) /= 0) RETURN
    !
    CALL e_etot(e_next_evc)
  END SUBROUTINE i_write_energy
  !
  SUBROUTINE i_write_wfc()
    USE buffers, ONLY: save_buffer
    USE io_files, ONLY: nwordwfc, iunwfc
    USE klist, ONLY: nks, ngk
    USE wvfct, ONLY: nbnd, npw, npwx, current_k
    USE wavefunctions, ONLY: q_evc => evc
    !
    USE lsda_mod, ONLY: isk, current_spin
    USE noncollin_module, ONLY: noncolin
    USE i_const, ONLY: ZERO_DCMPLX
    USE i_var, ONLY: idx_time
    USE e_wvfct, ONLY: e_next_evc
    INTEGER::idx_ks
    IF (MOD(idx_time, wfc_step) /= 0) RETURN
    !
    CALL start_clock('i_write_wfc')
    DO idx_ks = 1, nks
      npw = ngk(idx_ks)
      current_spin = isk(idx_ks)
      current_k = idx_ks
      q_evc = ZERO_DCMPLX
      q_evc(1:npw, 1:nbnd) = e_next_evc(1:npw, 1:nbnd, idx_ks)
      IF (noncolin) q_evc(npwx + 1:npw + npwx, 1:nbnd) = e_next_evc(npwx + 1:npw + npwx, 1:nbnd, idx_ks)
      CALL save_buffer(q_evc, nwordwfc, iunwfc, idx_ks)
    END DO
    CALL punch("all")
    CALL i_io_save()
    CALL stop_clock('i_write_wfc')
  END SUBROUTINE i_write_wfc
  !> TODO
  SUBROUTINE i_io_save()
  END SUBROUTINE i_io_save
END MODULE i_io
