SUBROUTINE SUFCDF

USE YOMFORC1S, ONLY : JPSTPFC  ,UFI      ,VFI      ,TFI      ,&
     &            QFI      ,PSFI     ,SRFFI    ,TRFFI    ,R30FI    ,&
     &            S30FI    ,R30FI_C  ,S30FI_C  ,DTIMFC   ,RTSTFC   ,&
     &            NSTPFC,DIMFORC, CO2FI, NFORCWINDOW, &
     &            CHFI     ,CHHQFI   ,LCHNKF   ,LCHNKHQF ,&
     &            CFFORCU  ,CFFORCV  ,CFFORCT  ,CFFORCQ  ,CFFORCC  ,&
     &            CFFORCP  ,CFFORCRAIN,CFFORCSNOW,CFFORCSW,CFFORCLW
USE YOMRIP   , ONLY : RTIMTR
USE YOMCT01S , ONLY : NSTOP    ,NSTART
USE YOMCST   , ONLY : RTT ,RDAY ,RG ,RETV, RLVTT, RLSTT, RMD, RMCO2
USE YOMLUN1S , ONLY : NULOUT   ,NULNAM
USE YOMDYN1S , ONLY : TSTEP     ,LPREINT
USE YOMLOG1S , ONLY : LDBGS1   ,NDIMCDF
USE YOMGF1S  , ONLY : RALT     ,RZUV
USE YOMGC1S  , ONLY : LMASK
USE YOMDPHY  , ONLY : NPOI,    NLON      ,NLAT     ,NLALO
USE YOMGPD1S , ONLY : VFZ0F,   VFGEO
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
     &            R4IES    ,R5LES    ,R5IES    ,RVTMP2   ,R5ALVCP  ,&
     &            R5ALSCP  ,RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,&
     &            RTWAT_RTICE_R, RTICECU, RTWAT_RTICECU_R
USE PARKIND1  ,ONLY : JPIM     ,JPRB, JPRD
USE YOEPHY    ,ONLY : LEAIRCO2COUP
USE YOEPHY    ,ONLY : LEINTWIND
USE YOMHOOK   ,ONLY : DR_HOOK, JPHOOK, LHOOK
USE YOMDIM1S , ONLY : NPROMA
USE MPL_MODULE

#ifdef DOC
! (C) Copyright 1995- ECMWF.
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction.

!**** *SUFCDF  * - ROUTINE TO SETUP THE ATMOSPHERIC FORCING DATA
!                  FROM NETCDF INPUT

!     PURPOSE.
!     --------
!        Initialize the common block YOMFORC

!**   INTERFACE.
!     ----------
!        *CALL* *SUFCDF*

!     EXPLICIT ARGUMENTS :  
!     --------------------

!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMFORC
!        COMMON  YOMRIP
!        COMMON  YOMLUN1S
!        COMMON  YOMDYN1S
!        COMMON  YOMGC1S
!        COMMON  YOMLOG1S

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------
!        IYMD2C

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        JEAN-FRANCOIS MAHFOUF AND PEDRO VITERBO  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-03-13
!        BART VD HURK (KNMI): READING NETCDF INPUT
!        ANNA AGUSTI-PANAREDA: 2020-11-17 VARIABLE ATMOSPHERIC CO2 FORCING

#endif
IMPLICIT NONE
#include "rdfvar.intfb.h"
#include "minmax.intfb.h"
#include "reload_forc1s.intfb.h"

CHARACTER CHEADER*400
CHARACTER*100 CNAME

!* Netcdf interface
!
REAL*4,ALLOCATABLE :: ZREAL3(:,:)
REAL*4,ALLOCATABLE :: ZLATI(:)
REAL*4,ALLOCATABLE :: ZLONI(:)
INTEGER ISTART3(3),ICOUNT3(3),IDUMAR(20)
INTEGER ISTART2(2),ICOUNT2(2)
INTEGER NCID,IERR,NIDLON,NILON,NIDLAT,NILAT,NIDTIM,NITIM,NVARID,&
     &       NVARS,NDIM,NGATTS,IRECDIM
INTEGER IDUM1,IDUM2,IDUM3

!* Other variables
REAL(KIND=JPRB),ALLOCATABLE :: ZSLMI(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZGEOPD(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZREAL3D(:,:)
INTEGER(KIND=JPIM) :: IFHR,IFMIN,IFSS,IDATST,ISTHR,ISTMIN,ISTSS,&
     &       ITIMST,IRDST,JT,NMX,NMY,NHORI,IVAR,JL
REAL(KIND=JPRB) :: ZFORREF,ZFORST,ZFORLS,ZTSTRT,ZFCEN,&
     &       ZFAC,ZDZ,ZQS,ZCOR,ZRH,ZFRAC
LOGICAL LWIND2D,LCTPF,LSNOWF,LOINTP ! spatial interpolation (only when forcing = 2D)

INTEGER(KIND=JPIM) :: MYPROC, NPROC
INTEGER(KIND=JPIM) :: IST,IEND,IBL
REAL(KIND=JPHOOK)    :: ZHOOK_HANDLE

#include "fcttim.h"
#include "namforc1s.h"
#include "netcdf.inc"
#include "fcttre.h"


IF (LHOOK) CALL DR_HOOK('SUFCDF',0,ZHOOK_HANDLE)

MYPROC = MPL_MYRANK()
NPROC  = MPL_NPROC()
!---------------------------------------------------------------------

! CONTENTS OF NETCDF FILE
!  lat:units = "degrees_north";long_name = "latitude";
!  lon:units = "degrees_east";long_name = "longitude";
!  time:units = "seconds";long_name = "Seconds since 19790101:00.00";
!  Tair:units = "K";long_name = "Temperature";
!  CO2air:units = "kg/kg";long_name = "Atmospheric CO2 mixing ratio";
!  Qair:units = "kg/kg";long_name = "Specific humidity";
!  Wind_E:units = "m/s";long_name = "Wind speed u";
!  Wind_N:units = "m/s";long_name = "Wind speed v";
!  SWdown:units = "W/m2";long_name = "Downward shortwave radiation";
!  LWdown:units = "W/m2";long_name = "Downward longwave radiation";
!  Rainf:units = "kg/m2s";long_name = "Rainfall";
!  Snowf:units = "kg/m2s";long_name = "Snowfall";
!  PSurf:units = "Pa";long_name = "Pressure";
!  Ctpf:units = "", long_name =" convective precipitation fraction"

!---------------------------------------------------------------------

!     1. READ DATA PROPERTIES

LCTPF=.FALSE.
LWIND2D=.FALSE.
LSNOWF=.FALSE.

ZPHISTA=10._JPRB
ZUV=10.0_JPRB
ZDTFORC=3600._JPRB

IFYYYY=1979
IFMM=1
IFDD=1
IFTIM=0

NDIMFORC=NDIMCDF
LOADIAB=.FALSE.
LWIND2D=.FALSE.
LSNOWF=.FALSE.
LCTPF=.FALSE.
CFORCU   ='forcing'
CFORCV   ='forcing'
CFORCT   ='forcing'
CFORCQ   ='forcing'
CFORCC   ='forcing'
CFORCP   ='forcing'
CFORCG   ='forcing'
CFORCRAIN='forcing'
CFORCSNOW='forcing'
CFORCSW  ='forcing'
CFORCLW  ='forcing'

REWIND(NULNAM)
READ(NULNAM,NAMFORC)

!! Move to modules !
DTIMFC =ZDTFORC
RALT = ZPHISTA
RZUV = ZUV
DIMFORC=NDIMFORC

! Mirror the per-variable file names into YOMFORC1S so RELOAD_FORC1S can
! see them on a later windowed refill -- CFORCx above are local to this
! subroutine (declared via the #include "namforc1s.h" namelist block) and
! this namelist read only ever happens once, here.
CFFORCU=CFORCU
CFFORCV=CFORCV
CFFORCT=CFORCT
CFFORCQ=CFORCQ
CFFORCC=CFORCC
CFFORCP=CFORCP
CFFORCRAIN=CFORCRAIN
CFFORCSNOW=CFORCSNOW
CFFORCSW=CFORCSW
CFFORCLW=CFORCLW

! LOADIAB's adiabatic-height correction (below) modifies TFI/PSFI/QFI
! in place, in the middle of the read sequence, before the snowfall
! deduction that depends on the corrected TFI -- RELOAD_FORC1S bundles
! that whole sequence into one call and does not include this correction,
! so the two are not composable yet. Not a fundamental limitation, just
! not implemented -- abort loudly rather than silently skip the
! correction on refills.
IF (LOADIAB .AND. NFORCWINDOW > 0) THEN
  WRITE(NULOUT,*) 'LOADIAB is not yet supported together with NFORCWINDOW windowed reads'
  CALL ABOR1('SUFCDF:')
ENDIF

! LPREINT's precipitation sub-step redistribution (DTFORC, NACCTYPE=2)
! treats "IFF1 <= 1" as the start of the forcing period and switches to a
! different weight set there. With a windowed read that condition would be
! hit at the start of EVERY window, not just at the start of the run, so
! the answers would depend on the window size. Refilling one record early
! would fix it; until that is implemented, refuse the combination rather
! than silently changing results.
IF (LPREINT .AND. NFORCWINDOW > 0) THEN
  WRITE(NULOUT,*) 'LPREINT is not yet supported together with NFORCWINDOW windowed reads'
  CALL ABOR1('SUFCDF:')
ENDIF

! A window must be comfortably larger than the lookahead DTFORC's refill
! guard reserves (3 records) plus the one record RDFVAR's FLOOR() start
! computation can hand back, or the window cannot advance far enough per
! refill and the index math walks off the end of the buffer (observed with
! NFORCWINDOW=4 on the 2D EU-001 test: 'out of bounds IFP1'). Measured
! minimum on that test is 5; require 8 so there is real headroom across
! NACCTYPE/LSWINT/LFLXINT variants. 8 is not a practical restriction --
! any real use of this parameter is a day's worth of records or more.
IF (NFORCWINDOW > 0 .AND. NFORCWINDOW < 8) THEN
  WRITE(NULOUT,*) 'NFORCWINDOW must be 0 (disabled) or >= 8, got ',NFORCWINDOW
  CALL ABOR1('SUFCDF:')
ENDIF
!$acc update device(RALT)


LOINTP=.FALSE.
WRITE(NULOUT,*)'RALT = ',RALT
WRITE(NULOUT,*)'RZUV = ',RZUV
WRITE(NULOUT,*)'DTIMFC  = ',DTIMFC
WRITE(NULOUT,*)'DIMFORC  = ',DIMFORC


!* ecWAM coupling: optional wave-model Charnock parameters in the wind file.
!  "Charnock" (momentum) and "CharnockHQ" (heat and moisture). When a variable
!  is absent the constant used before this change is kept, and DTFORC passes
!  that constant through without interpolation (bit-identical to before).
!  Checked here for both ways of reading: the LOADIAB branch below and RELOAD_FORC1S.
LCHNKF=.FALSE.
LCHNKHQF=.FALSE.
NCID = NCOPN(CFORCU, NCNOWRIT, IERR)
IF( IERR == 0 ) THEN
  CALL NCINQ(NCID, IDUM1, NVARS, IDUM2, IDUM3, IERR)
  DO IVAR=1,NVARS
    CALL NCVINQ(NCID,IVAR,CNAME,IDUM1,IDUM2,&
       &     IDUMAR,IDUM3,IERR)
    IF(TRIM(CNAME).EQ.'Charnock')   LCHNKF=.TRUE.
    IF(TRIM(CNAME).EQ.'CharnockHQ') LCHNKHQF=.TRUE.
  ENDDO
ENDIF
CALL NCCLOS(NCID,IERR)
CHFI(:,:)=0.018_JPRB
CHHQFI(:,:)=0.006_JPRB
IF (.NOT.LCHNKF)   WRITE(NULOUT,*) " Charnock NOT PRESENT in forcing, constant 0.018 used"
IF (.NOT.LCHNKHQF) WRITE(NULOUT,*) " CharnockHQ NOT PRESENT in forcing, constant 0.006 used"

IF (LOADIAB) THEN
! LOADIAB=.TRUE. is rare (the guard above already ensures NFORCWINDOW=0
! whenever it's set) and its own adiabatic-height correction below is
! order-dependent on TFI/PSFI/QFI already being read -- kept exactly as
! the original single inline sequence, untouched, rather than folded into
! RELOAD_FORC1S. See that subroutine's own header for why.

!* read forcing variables one by one
!* check presence of specific fields:
!* 2D wind 
LWIND2D=.FALSE. 
NCID = NCOPN(CFORCU, NCNOWRIT, IERR)
IF( IERR == 0 ) THEN
  CALL NCINQ(NCID, IDUM1, NVARS, IDUM2, IDUM3, IERR)
  DO IVAR=1,NVARS
    CALL NCVINQ(NCID,IVAR,CNAME,IDUM1,IDUM2,&
       &     IDUMAR,IDUM3,IERR)
    IF(CNAME(1:6).EQ.'Wind_E')THEN
      LWIND2D=.TRUE.
    ENDIF
  ENDDO
ENDIF
CALL NCCLOS(NCID,IERR)

IF(LWIND2D)THEN

!* wind speed u
  CNAME='Wind_E'
  CALL RDFVAR(CFORCU,CNAME,UFI)
  CNAME='Wind_N'
  CALL RDFVAR(CFORCV,CNAME,VFI)
ELSE

!* total wind speed
  CNAME='Wind'
  CALL RDFVAR(CFORCU,CNAME,UFI)
  VFI=0.0_JPRB
ENDIF

!* interpolate wind to correct height

IF(ZUV.NE.RALT)THEN
!   DO JL=1,NPOI
!     ZFAC=LOG(RALT/VFZ0F(JL))/LOG(ZUV/VFZ0F(JL))
!     UFI(JL,1:NSTPFC)=ZFAC*UFI(JL,1:NSTPFC)
!     VFI(JL,1:NSTPFC)=ZFAC*VFI(JL,1:NSTPFC)
!   ENDDO
  IF (LEINTWIND) THEN
    WRITE(NULOUT,*)'SUFCDF: WIND DATA INTERPOLATED FROM ',ZUV,&
      &     ' TO ',RALT,' M'
    WRITE(NULOUT,*)'We are not sure if this is correct! '
    WRITE(NULOUT,*)'Check sufcdf and callpar1s'
  ELSE
    WRITE(NULOUT,*)'SUFCDF: WIND DATA INTERPOLATED FROM ',ZUV,&
      &     ' TO ',RALT,' M'
    WRITE(NULOUT,*)'Set LEINTWIND=.TRUE. in NAMPHY1S' 
    CALL ABOR1('Surfcdf:')
  ENDIF
ENDIF

!* temperature
CNAME='Tair'
CALL RDFVAR(CFORCT,CNAME,TFI)

!* specific humidity
CNAME='Qair'
CALL RDFVAR(CFORCQ,CNAME,QFI)

IF (LEAIRCO2COUP) THEN
  WRITE(NULOUT,*) 'sufcdf: LEAIRCO2COUP = ',LEAIRCO2COUP
  !* atmospheric CO2
  WRITE(NULOUT,*) 'sufcdf: reading CO2 forcing '
  CNAME='CO2air'
  CALL RDFVAR(CFORCC,CNAME,CO2FI)
ENDIF

!* surface pressure
CNAME='PSurf'
CALL RDFVAR(CFORCP,CNAME,PSFI)

!* ADIABATIC HEIGHT CORRECTION

IF(LOADIAB)THEN
! read surface geopotential        
  NCID = NCOPN(CFORCG, NCNOWRIT, IERR)
  ISTART2=1
  ICOUNT2(1)=NILON
  ICOUNT2(2)=NILAT
  NHORI=NILON*NILAT
  ALLOCATE (ZREAL3(NHORI,1))
  ALLOCATE (ZREAL3D(NLALO,1))
  ALLOCATE (ZSLMI(NHORI))
  ZSLMI=1._JPRB
  ALLOCATE (ZLATI(NILAT))
  ALLOCATE (ZLONI(NILON))
  NVARID = NCVID(NCID, 'lat', IERR)
  CALL NCVGT(NCID, NVARID, 1, NILAT, ZLATI, IERR)
  NVARID = NCVID(NCID, 'lon', IERR)
  CALL NCVGT(NCID, NVARID, 1, NILON, ZLONI, IERR)

  NVARID = NCVID(NCID, 'geopot', IERR)
  CALL NCVGT(NCID, NVARID, ISTART2,ICOUNT2, ZREAL3(1,1), IERR)
  CALL NCCLOS(NCID,IERR)
  IF(LOINTP)THEN
    !CALL INTPF(NILON,NILAT,NLALO,ZLONI,ZLATI,&
    ! &               ZREAL3(1,1),ZSLMI,ZREAL3D(1,1))
    WRITE(NULOUT,*)'LOINTP option not possivle in sufcdf'
    CALL ABOR1('SUFCDF:')
  ELSE
    ZREAL3D(:,1)=ZREAL3(1,1)
  ENDIF
  IF( MYPROC == 1 ) THEN
    CALL MINMAX('GEOPOT',ZREAL3D(:,1),NMX,NMY,LMASK,NULOUT)
  ENDIF
  ALLOCATE (ZGEOPD(NPOI))
  ZGEOPD=PACK(ZREAL3D(:,1),LMASK)
  !$OMP PARALLEL DO PRIVATE(IST,IEND,IBL)
  DO IST = 1, NPOI, NPROMA
    IEND = MIN(IST+NPROMA-1,NPOI)
    IBL = (IST-1)/NPROMA + 1
    DO JL=IST,IEND
      ZDZ=(VFGEO(JL-IST+1,IBL)-ZGEOPD(JL))/RG
      DO JT=1,NSTPFC
        ZQS=FOEEW(TFI(JL,JT))/PSFI(JL,JT)
        ZCOR=1.0_JPRB/(1.0_JPRB-RETV*ZQS)
        ZQS=ZQS*ZCOR
        ZRH=MIN(1._JPRB,QFI(JL,JT)/ZQS)
        TFI(JL,JT)=TFI(JL,JT)-0.0065_JPRB*ZDZ
        PSFI(JL,JT)=PSFI(JL,JT)-10.0_JPRB*ZDZ
        ZQS=FOEEW(TFI(JL,JT))/PSFI(JL,JT)
        ZCOR=1.0_JPRB/(1.0_JPRB-RETV*ZQS)
        ZQS=ZQS*ZCOR
        QFI(JL,JT)=ZRH*ZQS
      ENDDO
    ENDDO
  ENDDO
  !$OMP END PARALLEL DO
  DEALLOCATE(ZGEOPD,ZREAL3,ZREAL3D,ZSLMI,ZLONI,ZLATI)
ENDIF
   
!* shortwave radiation
CNAME='SWdown'
CALL RDFVAR(CFORCSW,CNAME,SRFFI)

!* longwave radiation
CNAME='LWdown'
CALL RDFVAR(CFORCLW,CNAME,TRFFI)

!* rainfall (all large scale)
CNAME='Rainf'
CALL RDFVAR(CFORCRAIN,CNAME,R30FI)

!* snowfall (all large scale)
!* check presence of snowfall precipitation 
LSNOWF=.FALSE.
NCID = NCOPN(CFORCSNOW, NCNOWRIT, IERR)
IF( IERR == 0 ) THEN
  CALL NCINQ(NCID, IDUM1, NVARS, IDUM2, IDUM3, IERR)
  DO IVAR=1,NVARS
    CALL NCVINQ(NCID,IVAR,CNAME,IDUM1,IDUM2,&
      &     IDUMAR,IDUM3,IERR)
    IF(CNAME(1:5).EQ.'Snowf')THEN
      LSNOWF=.TRUE.
    ENDIF
  ENDDO
ENDIF
CALL NCCLOS(NCID,IERR)

IF (LSNOWF) THEN
  CNAME='Snowf'
  CALL RDFVAR(CFORCSNOW,CNAME,S30FI)
ELSE
  WRITE(NULOUT,*) " SNOWF DEDUCED FROM TAIR AND RAINF "
  S30FI=0.0_JPRB
  DO JL=1,NPOI
  DO JT=1,NSTPFC
    IF(TFI(JL,JT).LT.RTT)THEN
      S30FI(JL,JT)=R30FI(JL,JT)
      R30FI(JL,JT)=0.0_JPRB
    ENDIF
  ENDDO
  ENDDO
ENDIF


!* check presence of convective precipitation fraction # should be in the rainf file 
LCTPF=.FALSE.
NCID = NCOPN(CFORCRAIN, NCNOWRIT, IERR)
IF( IERR == 0 ) THEN
  CALL NCINQ(NCID, IDUM1, NVARS, IDUM2, IDUM3, IERR)
  DO IVAR=1,NVARS
    CALL NCVINQ(NCID,IVAR,CNAME,IDUM1,IDUM2,&
       &     IDUMAR,IDUM3,IERR)
    IF(CNAME(1:4).EQ.'Ctpf')THEN
      LCTPF=.TRUE.
    ENDIF
  ENDDO
ENDIF
CALL NCCLOS(NCID,IERR)

IF (LCTPF) THEN
  CNAME='Ctpf'
  ALLOCATE(ZREAL3D(NPOI,JPSTPFC))
  CALL RDFVAR(CFORCRAIN,CNAME,ZREAL3D)
  IF (MINVAL(ZREAL3D).LT.0.0_JPRB) THEN
    WRITE(NULOUT,*) " CONVECTIVE FRACTION < 0 , ABORT",MINVAL(ZREAL3D)
!     CALL ABOR1('SUFCDF:')
  ENDIF
  IF (MAXVAL(ZREAL3D).GT.1.0_JPRB) THEN
    WRITE(NULOUT,*) " CONVECTIVE FRACTION > 1 , ABORT",MAXVAL(ZREAL3D)
!     CALL ABOR1('SUFCDF:')
  ENDIF
  WRITE(NULOUT,*) "Correcting Rainf/Snoww using Ctpf "
  DO JL=1,NPOI
    DO JT = 1, NSTPFC
      ZFRAC=MIN(1.0_JPRB,MAX(0._JPRB,ZREAL3D(JL,JT)))
      R30FI_C(JL,JT)=ZFRAC*R30FI(JL,JT)
      S30FI_C(JL,JT)=ZFRAC*S30FI(JL,JT)
      R30FI(JL,JT)=(1.0_JPRB - ZFRAC)*R30FI(JL,JT)
      S30FI(JL,JT)=(1.0_JPRB - ZFRAC)*S30FI(JL,JT)
    ENDDO
  ENDDO
ELSE
  WRITE(NULOUT,*) " CONVECTIVE TP NOT PRESENT, SET TO 0. "
  R30FI_C(:,1:NSTPFC)=0.0_JPRB
  S30FI_C(:,1:NSTPFC)=0.0_JPRB
ENDIF

!* ecWAM coupling: Charnock parameters (presence checked at the top)
IF (LCHNKF) THEN
  CNAME='Charnock'
  CALL RDFVAR(CFORCU,CNAME,CHFI)
  WRITE(NULOUT,*) "ecWAM coupling: Charnock read from forcing, min/max ",&
     & MINVAL(CHFI(:,1:NSTPFC)),MAXVAL(CHFI(:,1:NSTPFC))
  IF (MINVAL(CHFI(:,1:NSTPFC)).LE.0.0_JPRB) THEN
    WRITE(NULOUT,*) " CHARNOCK <= 0 IN FORCING, ABORT"
    CALL ABOR1('SUFCDF: Charnock <= 0')
  ENDIF
ENDIF
IF (LCHNKHQF) THEN
  CNAME='CharnockHQ'
  CALL RDFVAR(CFORCU,CNAME,CHHQFI)
  WRITE(NULOUT,*) "ecWAM coupling: CharnockHQ read from forcing, min/max ",&
     & MINVAL(CHHQFI(:,1:NSTPFC)),MAXVAL(CHHQFI(:,1:NSTPFC))
  IF (MINVAL(CHHQFI(:,1:NSTPFC)).LE.0.0_JPRB) THEN
    WRITE(NULOUT,*) " CHARNOCKHQ <= 0 IN FORCING, ABORT"
    CALL ABOR1('SUFCDF: CharnockHQ <= 0')
  ENDIF
ENDIF

!Convert atmospheric CO2 from ppm to kg/kg
IF (LEAIRCO2COUP) THEN
  DO JL=1,NPOI
  DO JT=1,NSTPFC
      CO2FI(JL,JT)=CO2FI(JL,JT)*RMCO2/(RMD*1000000._JPRB)
  ENDDO
  ENDDO
ENDIF

ELSE
  ! LOADIAB=.FALSE. (the default, and everything windowing supports):
  ! the exact same sequence as the IF(LOADIAB) branch above, minus the
  ! adiabatic correction -- factored out so DTFORC's windowed refill can
  ! call it again later without duplicating this list a third time.
  CALL RELOAD_FORC1S
ENDIF

WRITE(NULOUT,*) " FORCING DATA READ FOR ",NSTPFC," FORCING STEPS"

IF (LHOOK) CALL DR_HOOK('SUFCDF',1,ZHOOK_HANDLE)

RETURN
END SUBROUTINE SUFCDF
