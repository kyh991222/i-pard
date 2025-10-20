MODULE i_io
  USE i_io_param
  IMPLICIT NONE
  PRIVATE
  !
  PUBLIC::i_io_open, i_io_close
  PUBLIC::i_write_energy, i_write_wfc
CONTAINS
  !> TODO: IO files.
  SUBROUTINE i_io_open()
    USE e_motion, ONLY: lmotion
    OPEN (iunetot, file=file_etot)
    WRITE (iunetot, 42914) 'etot(eV)', 'hartree', 'XC', 'ewald', 'eigen sum', '[hubbard]', '[paw]'
    ! OPEN (iuneigen, file=file_eigen)
    ! WRITE (iuneigen, 42915) 'eigenvalues(eV)'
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
    ! CLOSE (iuneigen)
    IF (lmotion) THEN
      CLOSE (iunesum)
      CLOSE (iunpos)
    END IF
  END SUBROUTINE i_io_close
  ! ==============================
  SUBROUTINE i_write_energy()
    USE i_var, ONLY: idx_time
    IF (MOD(idx_time, energy_step) /= 0) RETURN
    !
    CALL e_etot()
  END SUBROUTINE i_write_energy
  !
  SUBROUTINE i_write_wfc()
    USE buffers, ONLY: save_buffer
    USE io_files, ONLY: tmp_dir, prefix_ => prefix, &
                        nwordwfc, iunwfc
    USE klist, ONLY: nks, ngk
    USE wvfct, ONLY: nbnd, npw, npwx, iks => current_k
    USE wavefunctions, ONLY: evc
    USE wavefunctions, ONLY: q_evc => evc
    !
    USE lsda_mod, ONLY: isk, current_spin
    USE noncollin_module, ONLY: noncolin
    USE i_const, ONLY: ZERO_DCMPLX
    USE i_var, ONLY: idx_time
    USE e_wvfct, ONLY: e_next_evc
    CHARACTER(LEN=256)::prefix, step_char
    IF (MOD(idx_time, wfc_step) /= 0) RETURN
    CALL start_clock('i_write_wfc')
    !
    ! new dir
    WRITE (step_char, '(I0)') idx_time
    prefix = prefix_
    prefix_ = TRIM(prefix)//'_td'//TRIM(step_char)
    ! move evc
    IF (nks == 1) THEN
      evc = e_next_evc(:, :, 1)
    ELSE
      DO iks = 1, nks
        npw = ngk(iks)
        current_spin = isk(iks)
        CALL save_buffer(e_next_evc(:, :, iks), nwordwfc, iunwfc, iks)
      END DO
    END IF
    ! save wfc
    CALL punch("all")
    prefix_ = prefix

    CALL i_io_save()
    CALL stop_clock('i_write_wfc')
  END SUBROUTINE i_write_wfc
  !> TODO
  SUBROUTINE i_io_save()
  END SUBROUTINE i_io_save
END MODULE i_io
