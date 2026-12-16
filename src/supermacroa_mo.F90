MODULE supermacroa_mo
USE volgrid6d_class
USE vol7d_class
USE vol7d_class_compute
USE gridinfo_class
use grid_transform_class
USE missing_values
USE char_utilities
USE log4fortran
USE err_handling
IMPLICIT NONE

!TYPE(l4f_handle) :: category
INTEGER :: category

TYPE(volgrid6d),POINTER :: volgridp(:)
TYPE(volgrid6d),POINTER :: volgrid
TYPE(vol7d) :: v7d_allp, v7d_1h, v7d_6h, v7d_12h, v7d_24h, &
 v7d_avg, v7d_max, v7d_med
TYPE(transform_def) :: trans
!TYPE(grid_transform) :: trans
CHARACTER(len=512) :: fileprec, fileo
CHARACTER(len=16) :: datap
CHARACTER(len=10) :: dataf
!INTEGER :: i, j, jt, jtr, k, iarea_id, iprec, naree, npunti, nist, tr
INTEGER,PARAMETER :: nsog=20

REAL :: sogp1h(nsog)=rmiss, sogp6h(nsog)=rmiss, sogp12h(nsog)=rmiss, sogp24h(nsog)=rmiss
NAMELIST /supermacroa_config/sogp1h, sogp6h, sogp12h, sogp24h
! &supermacroa_config
! sogp1h = 0.1,10.,20.,30.
! sogp6h = 1.,5.,10.,20.,50.,70.,100.
! sogp12h = 1.,5.,10.,20.,50.,70.,100.
! sogp24h = 1.,5.,10.,20.,50.,70.,100.
! /

REAL,ALLOCATABLE :: prcu(:,:), prmax(:,:), prvar(:,:), probp(:,:,:)
TYPE(datetime) :: time0

CONTAINS

SUBROUTINE supermacroa_namelist(namlfile)
CHARACTER(len=*),INTENT(in) :: namlfile

INTEGER :: ier

OPEN(10, file=namlfile, status='old')
READ(10, nml=supermacroa_config, iostat=ier)
IF (ier /= 0 )THEN
  CALL l4f_category_log(category,L4F_ERROR, &
   'Errore nella lettura della namelist dal file '//namlfile)
  CALL raise_fatal_error()
ENDIF
CLOSE(10)

END SUBROUTINE supermacroa_namelist


SUBROUTINE supermacroa_read_process(coord_file, input_file)
CHARACTER(len=*),INTENT(in) :: coord_file
CHARACTER(len=*),INTENT(in) :: input_file

TYPE(arrayof_gridinfo) :: maskgrid
REAL,ALLOCATABLE :: maskfield(:,:)


! importo la maschera per le aree (implementare l'opzione per generarla dallo shapefile)
CALL IMPORT(maskgrid, coord_file, categoryappend='maskgrid')
IF (maskgrid%arraysize < 1) THEN
  CALL l4f_category_log(category, L4F_ERROR, &
   'Errore nella lettura della maschera dal file '//coord_file)
  CALL raise_fatal_error()
ENDIF
CALL IMPORT(maskgrid%array(1))
ALLOCATE(maskfield(maskgrid%array(1)%griddim%dim%nx, maskgrid%array(1)%griddim%dim%ny))
maskfield(:,:) = decode_gridinfo(maskgrid%array(1))
CALL delete(maskgrid)

! importo le precipitazioni previste su griglia, non scumulate
CALL IMPORT(volgridp, filename=input_file, decode=.TRUE., &
 time_definition=0, categoryappend="input_volume")
IF (.NOT.ASSOCIATED(volgridp)) THEN
  CALL l4f_category_log(category, L4F_ERROR, &
   'error in importazione del volume dal file '//input_file)
  CALL raise_fatal_error()
ENDIF
volgrid => volgridp(1) ! prendo banalmente il primo

! controlli di consistenza
IF (SIZE(volgrid%level) /= 1) THEN
  CALL l4f_category_log(category, L4F_ERROR, &
   'il volume dati in ingresso deve avere esattamente 1 livello, non ' &
   //t2c(SIZE(volgrid%level)))
  CALL volume_error(volgrid)
ENDIF
!IF (SIZE(volgrid%network) /= 1) THEN
!  CALL l4f_category_log(category, L4F_ERROR, &
!   'il volume dati in ingresso deve avere esattamente 1 rete, non ' &
!   //t2c(SIZE(volgrid%network)))
!  CALL volume_error(volgrid)
!ENDIF
IF (SIZE(volgrid%time) < 1) THEN
  CALL l4f_category_log(category, L4F_ERROR, &
   'il volume dati in ingresso deve avere almeno 1 istante, non ' &
   //t2c(SIZE(volgrid%time)))
  CALL volume_error(volgrid)
ENDIF
IF (SIZE(volgrid%timerange) < 1) THEN
  CALL l4f_category_log(category, L4F_ERROR, &
   'il volume dati in ingresso deve avere almeno 1 timerange, non ' &
   //t2c(SIZE(volgrid%timerange)))
  CALL volume_error(volgrid)
ENDIF
IF (SIZE(volgrid%time) > 1 .AND. volgrid%time_definition == 0) THEN
  CALL l4f_category_log(category, L4F_ERROR, &
   'il volume dati in ingresso e` di tipo "previsioni"')
  CALL l4f_category_log(category, L4F_ERROR, &
   'pertanto deve avere un solo istante, non '//t2c(SIZE(volgrid%time)))
  CALL volume_error(volgrid)
ENDIF
IF (SIZE(volgrid%timerange) > 1 .AND. volgrid%time_definition == 1) THEN
  CALL l4f_category_log(category, L4F_ERROR, &
   'il volume dati in ingresso e` di tipo "osservazioni"')
  CALL l4f_category_log(category, L4F_ERROR, &
   'pertanto deve avere un solo timerange, non '//t2c(SIZE(volgrid%timerange)))
  CALL volume_error(volgrid)
ENDIF

! estraggo i punti sulle macroaree tramite maskfield
CALL init(trans, trans_type='metamorphosis', sub_type='mask', &
 categoryappend="transformation")
CALL transform(trans, volgrid6d_in=volgrid, vol7d_out=v7d_allp, &
 maskgrid=maskfield, networkname='model', &
 categoryappend="transform")
CALL delete(trans)


CALL vol7d_compute_stat_proc(v7d_allp, v7d_1h, 1, 1,  timedelta_new(hour=1), &
 full_steps=.FALSE., frac_valid=1.)

CALL vol7d_compute_stat_proc(v7d_allp, v7d_6h, 1, 1,  timedelta_new(hour=6), &
 full_steps=.FALSE., frac_valid=1.)

CALL vol7d_compute_stat_proc(v7d_allp, v7d_12h, 1, 1,  timedelta_new(hour=12), &
 full_steps=.FALSE., frac_valid=1.)

CALL vol7d_compute_stat_proc(v7d_allp, v7d_24h, 1, 1,  timedelta_new(hour=24), &
 full_steps=.FALSE., frac_valid=1.)

! calcolo le percentuali di superamento soglia
CALL supermacroa_perc_soglie(v7d_1h, sogp1h, probp)


CALL init(trans, trans_type='maskinter', sub_type='average', &
 categoryappend="transformation")
CALL transform(trans, volgrid6d_in=volgrid, vol7d_out=v7d_avg, &
 maskgrid=maskfield, networkname='model', &
 categoryappend="transform")
CALL delete(trans)

CALL init(trans, trans_type='maskinter', sub_type='max', &
 categoryappend="transformation")
CALL transform(trans, volgrid6d_in=volgrid, vol7d_out=v7d_max, &
 maskgrid=maskfield, networkname='model', &
 categoryappend="transform")
CALL delete(trans)

CALL init(trans, trans_type='maskinter', sub_type='percentile', &
 percentile=50.D0, categoryappend="transformation")
CALL transform(trans, volgrid6d_in=volgrid, vol7d_out=v7d_med, &
 maskgrid=maskfield, networkname='model', &
 categoryappend="transform")
CALL delete(trans)

CALL delete(volgrid)

END SUBROUTINE supermacroa_read_process


SUBROUTINE supermacroa_perc_soglie(v7dp, sogp, probp)
TYPE(vol7d),INTENT(in) :: v7dp
REAL,INTENT(in) :: sogp(:)
REAL,ALLOCATABLE,INTENT(out) :: probp(:,:,:)

INTEGER :: nsog, npunti, naree, nist, iarea_id, iprec
INTEGER :: i, j, k, jt, jtr, np
!INTEGER,ALLOCATABLE :: npz(:)
LOGICAL,ALLOCATABLE :: dentro(:)

CALL supermacroa_cerca_var(v7dp, iarea_id, iprec)

nsog = COUNT(c_e(sogp))
npunti = SIZE(v7dp%ana)
nist = MAX(SIZE(v7dp%time),SIZE(v7dp%timerange))
naree = MAXVAL(v7dp%volanai(:,:,iarea_id))
ALLOCATE(probp(nsog,naree,nist))

! calcolo di media, massima, varianza, probabilita` per ogni area
DO j = 1, nist
  IF (v7dp%time_definition == 1) THEN ! verification time
    jt = j
    jtr = 1
  ELSE ! reference time
    jt = 1
    jtr = j
  ENDIF
  DO i = 1, naree
    dentro = (v7dp%volanai(:,iarea_id,1) == i &
     .AND. c_e(v7dp%voldatir(:,jt,1,jtr,iprec,1)))
!    npz(i) = COUNT(dentro)
    np = COUNT(dentro)
    IF (np /= 0) THEN
!      pravg(i,j) = SUM(volprec%voldatir(:,jt,1,jtr,iprec,1), MASK=dentro)/npz(i)
!      prmax(i,j) = MAXVAL(volprec%voldatir(:,jt,1,jtr,iprec,1), MASK=dentro)
!      prvar(i,j) = SQRT(SUM((volprec%voldatir(:,jt,1,jtr,iprec,1)-prcu(i,j))**2, &
!       MASK=dentro)/npz(i))
!      prmed(i,j) = stat_percentile(volprec%voldatir(:,jt,1,jtr,iprec,1), (/50./), &
!       MASK=dentro)
      DO k = 1, nsog
        probp(k,i,j) = REAL(COUNT(v7dp%voldatir(:,jt,1,jtr,iprec,1) > sogp(k) .AND. dentro))*100./np
      ENDDO
    ELSE
!      pravg(i,j) = rmiss
!      prmax(i,j) = rmiss
!      prvar(i,j) = rmiss
!      prmed(i,j) = rmiss
      probp(:,i,j) = rmiss
    ENDIF
  ENDDO
ENDDO

END SUBROUTINE supermacroa_perc_soglie

!! file name contains start of time (/= reference time)
!IF (volprec%time_definition == 1) THEN ! verification time
!  CALL getval(volprec%time(1)-timedelta_new(msec=1000*(volprec%timerange(1)%p1+volprec%timerange(1)%p2)), &
!   simpledate=dataf)
!ELSE ! reference time
!  CALL getval(volprec%time(1), simpledate=dataf)
!ENDIF
!
!fileo = TRIM(fileo)//TRIM(to_char(volprec%timerange(1)%p2/3600,form='(I3.3)'))// &
! '_'//dataf//'.txt'
!OPEN(10, FILE=fileo, STATUS='unknown')
!WRITE(10,'(A,6('' >'',I3.3,''mm''))') &
! 'Ar Sca  Valida il  alle   Npt  Media VMedia    Max    Var', NINT(sogp)
!
!! creo la data di inizio della prima osservazione
!IF (volprec%time_definition == 1) & ! verification time
! time0 = volprec%time(1) - timedelta_new(msec=1000*volprec%timerange(1)%p2)
!
!DO i = 1, naree
!  DO j = 1, nist
!    IF (volprec%time_definition == 1) THEN ! verification time
!      CALL getval(volprec%time(j), isodate=datap)
!    ELSE ! reference time
!      CALL getval(volprec%time(1) + timedelta_new(msec=1000*volprec%timerange(j)%p1), isodate=datap)
!    ENDIF
!
!    IF (volprec%time_definition == 1) THEN ! verification time
!      CALL getval(volprec%time(j)-time0, ahour=tr)
!    ELSE ! reference time
!       tr = volprec%timerange(MIN(j,SIZE(volprec%timerange)))%p1/3600
!    ENDIF
!
!
!    WRITE(10,'(I2,1X,''+'',I3.3,1X,A,1X,I4,10F7.1)') i, &
!     tr,datap,npz(i), &
!     prcu(i,j),prcu(i,j),prmax(i,j),prvar(i,j),probp(:,i,j)
!!    WRITE(10,'(I2,1X,''+'',I3.3,1X,A,1X,I4,9F7.1)') i, &
!!     volprec%timerange(MIN(j,SIZE(volprec%timerange)))%p1/3600,datap,npz(i), &
!!     prcu(i,j),prmax(i,j),prvar(i,j),probp(:,i,j)
!  ENDDO
!ENDDO
!CLOSE(10)

SUBROUTINE supermacroa_cerca_var(v7dp, iarea_id, iprec)
TYPE(vol7d),INTENT(in) :: v7dp
INTEGER,INTENT(out) :: iarea_id
INTEGER,INTENT(out) :: iprec

TYPE(vol7d_var) :: area_id, prec

! cerco le variabili di interesse
CALL init(area_id, "B01192")
CALL init(prec, "B13011")
iarea_id = INDEX(v7dp%anavar%i, area_id)
iprec = INDEX(v7dp%dativar%r, prec)

IF (iarea_id <= 0 .OR. iprec <= 0) THEN
  CALL l4f_category_log(category, L4F_ERROR, &
   'il volume dati in ingresso non ha dati di precipitazione o informazioni sulle macroaree')
  CALL display(v7dp)
  CALL raise_fatal_error()
ENDIF

END SUBROUTINE supermacroa_cerca_var


SUBROUTINE volume_error(volume)
TYPE(volgrid6d),INTENT(in) :: volume

CALL display(volume)
CALL raise_fatal_error()
END SUBROUTINE volume_error

! 1, 3, 6, 24
!CALL vol7d_compute_stat_proc(v7d_in, v7d_cum1h, 1, 1, timedelta_new(hour=1), &
! full_steps=.FALSE., frac_valid=1.)
!
!CALL vol7d_compute_stat_proc(v7d_cum1h, v7d_max1h_24h, 1, 3, timedelta_new(day=1), &
! full_steps=.TRUE., frac_valid=1.)
!
!CALL vol7d_compute_stat_proc(v7d_cum1h, v7d_cum3h, 1, 1, timedelta_new(hour=3), &
! full_steps=.FALSE., frac_valid=1.)
!
!CALL vol7d_compute_stat_proc(v7d_cum3h, v7d_max3h_24h, 1, 3, timedelta_new(day=1), &
! full_steps=.TRUE., frac_valid=1.)
!
!CALL vol7d_compute_stat_proc(v7d_cum1h, v7d_cum6h, 1, 1, timedelta_new(hour=6), &
! full_steps=.FALSE., frac_valid=1.)
!
!CALL vol7d_compute_stat_proc(v7d_cum6h, v7d_max6h_24h, 1, 3, timedelta_new(day=1), &
! full_steps=.TRUE., frac_valid=1.)
!

SUBROUTINE elabora_1h(v7d_in, v7d_out)
TYPE(vol7d),INTENT(inout) :: v7d_in
TYPE(vol7d),INTENT(out) :: v7d_out

TYPE(timedelta) :: step
CALL init(step, hour=1)

CALL vol7d_compute_stat_proc(v7d_in, v7d_out, 1, 1, step, &
 full_steps=.FALSE., frac_valid=1.)

END SUBROUTINE elabora_1h

SUBROUTINE elabora_6h(v7d_in, v7d_out)
TYPE(vol7d),INTENT(inout) :: v7d_in
TYPE(vol7d),INTENT(out) :: v7d_out

TYPE(timedelta) :: step
CALL init(step, hour=6)

CALL vol7d_compute_stat_proc(v7d_in, v7d_out, 1, 1, step, &
 full_steps=.FALSE., frac_valid=1.)

END SUBROUTINE elabora_6h

END MODULE supermacroa_mo
