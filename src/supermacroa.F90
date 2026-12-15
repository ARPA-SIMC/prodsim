PROGRAM supermacroa
USE log4fortran
USE err_handling
USE supermacroa_mo
IMPLICIT NONE

!TYPE(l4f_handle) :: category
!INTEGER :: category
CHARACTER(len=512):: a_name
integer :: ier

! get launcher name
CALL l4f_launcher(a_name, a_name_force='supermacroa')
! log4fortran init
ier = l4f_init()
! set a_name
category = l4f_category_get(TRIM(a_name)//'.main')
CALL l4f_category_log(category, L4F_INFO, 'Inizio')

CALL supermacroa_namelist('supermacroa.naml')
CALL supermacroa_read_process('mask.grib', 'prec.grib')

! pulizie finali
CALL l4f_category_delete(category)
ier=l4f_fini()


END PROGRAM supermacroa
