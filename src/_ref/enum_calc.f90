!> This module not used
!> just for reference the calc values.
MODULE enum_calc
  USE cellmd, ONLY: calc
  IMPLICIT NONE
  PUBLIC
  !===== ion dynamics =====!
  !... for relax
  CHARACTER(LEN=2), PARAMETER :: damp = 'vm'
  CHARACTER(LEN=2), PARAMETER :: fire = 'fi'
  !... for md
  CHARACTER(LEN=2), PARAMETER :: verlet = 'vd'
  CHARACTER(LEN=2), PARAMETER :: langevin = 'ld'
  CHARACTER(LEN=2), PARAMETER :: langevin_smc = 'ls'

  !===== cell dynamics =====!
  !... for vc-relax
  ! cell (m)inimization by damped dynamics
  CHARACTER(LEN=2), PARAMETER :: none_relax = 'mm'
  CHARACTER(LEN=2), PARAMETER :: damp_pr = 'cm'
  CHARACTER(LEN=2), PARAMETER :: damp_w = 'nm'
  !... for vc-md
  ! cell (d)ynamics
  CHARACTER(LEN=2), PARAMETER :: none_md = 'md'
  CHARACTER(LEN=2), PARAMETER :: pr = 'cd'
  CHARACTER(LEN=2), PARAMETER :: w = 'nd'
END MODULE enum_calc
