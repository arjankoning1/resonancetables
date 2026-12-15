subroutine procresonance(Z, A, Liso, type)
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose: Process resonance data
!
! Revision    Date      Author      Quality  Description
! ======================================================
!    1     2024-04-28   A.J. Koning    A     Original code
!-----------------------------------------------------------------------------------------------------------------------------------
!
! *** Use data from other modules
!
  use A0_resonancetables_mod
  use A1_error_handling_mod
!
! *** Declaration of local data
!
  implicit none
  character(len=40)  :: ttmp          ! subentry
  character(len=24)  :: atmp          ! author
  character(len=40)  :: rtmp          ! reference
  character(len=15)  :: Emitmp
  character(len=15)  :: Ematmp
  character(len=15)  :: ltmp
  character(len=15)  :: jtmp
  character(len=15)  :: Ntmp
  character(len=15)  :: ptmp
  character(len=40)  :: reschoice
  character(len=132) :: resfile 
  logical            :: lexist
  integer            :: Z             ! charge number
  integer            :: A             ! mass number
  integer            :: N             ! counter
  integer            :: iz
  integer            :: ia
  integer            :: istat
  integer            :: i             ! counter
  integer            :: j             ! counter
  integer            :: Nsel          ! counter
  integer            :: ytmp          ! year
  integer            :: Liso          ! target isomer
  integer            :: type          ! reaction type
  real(sgl)          :: xstmp         ! cross section
  real(sgl)          :: dxstmp        ! cross section uncertainty
  real(sgl)          :: sumxs
  real(sgl)          :: sumxs_comp
  real(sgl)          :: sumxs_av_comp
  real(sgl)          :: sumxs_exfor
  real(sgl)          :: sumxs_av_exfor
  real(sgl)          :: sumxs_NDL
  real(sgl)          :: varsumxs
  real(sgl)          :: varsumxs_comp
  real(sgl)          :: varsumxs_av_comp
  real(sgl)          :: varsumxs_exfor
  real(sgl)          :: varsumxs_av_exfor
  real(sgl)          :: varsumxs_NDL
  real(sgl)          :: F
!
! **************** Process databases for resonance data *****
!
  Nexp = 0
  Ncomp = 0
  Nlib = 0
  av_xs = 0.
  av_xs_comp = 0.
  av_xs_av_comp = 0.
  av_xs_exfor = 0.
  av_xs_av_exfor = 0.
  av_xs_NDL = 0.
  var_xs = 0.
  var_xs_comp = 0.
  var_xs_av_comp = 0.
  var_xs_exfor = 0.
  var_xs_av_exfor = 0.
  var_xs_NDL = 0.
  N = Nres
  if (N > 0) then
    do i = 1, N
      do j = 1, i
        if (res_year(i) > res_year(j)) cycle
        xstmp = res_xs(i)
        dxstmp = res_dxs(i)
        ytmp = res_year(i)
        atmp = res_author(i)
        ttmp = res_type(i)
        rtmp = res_ref(i)
        Ntmp = res_Nrr(i)
        Emitmp = res_Emin(i)
        Ematmp = res_Emax(i)
        ltmp = res_L(i)
        jtmp = res_J(i)
        ptmp = res_P(i)
        res_xs(i) = res_xs(j)
        res_dxs(i) = res_dxs(j)
        res_year(i) = res_year(j)
        res_author(i) = res_author(j)
        res_type(i) = res_type(j)
        res_ref(i) = res_ref(j)
        res_Nrr(i) = res_Nrr(j)
        res_Emin(i) = res_Emin(j)
        res_Emax(i) = res_Emax(j)
        res_L(i) = res_L(j)
        res_J(i) = res_J(j)
        res_P(i) = res_P(j)
        res_xs(j) = xstmp 
        res_dxs(j) = dxstmp 
        res_year(j) = ytmp 
        res_author(j) = atmp 
        res_type(j) = ttmp 
        res_ref(j) = rtmp
        res_Nrr(j) = Ntmp
        res_Emin(j) = Emitmp
        res_Emax(j) = Ematmp
        res_L(j) = ltmp
        res_J(j) = jtmp
        res_P(j) = ptmp
      enddo
    enddo
!
! Determine number of each type, average and coefficient of variation
!
    sumxs = 0.
    sumxs_comp = 0.
    sumxs_av_comp = 0.
    sumxs_exfor = 0.
    sumxs_av_exfor = 0.
    sumxs_NDL = 0.
    varsumxs = 0.
    varsumxs_comp = 0.
    varsumxs_av_comp = 0.
    varsumxs_exfor = 0.
    varsumxs_av_exfor = 0.
    varsumxs_NDL = 0.
    do i = 1, N
      if (res_type(i) == 'Compilation') then
        if (res_av(i) == '') then
          Ncomp = Ncomp + 1
          sumxs_comp = sumxs_comp + res_xs(i)
        else
          Ncomp_av = Ncomp_av + 1
          sumxs_av_comp = sumxs_av_comp + res_xs(i)
        endif
      endif
      if (res_type(i) == 'EXFOR') then
        if (res_av(i) == '') then
          Nexp = Nexp + 1
          sumxs_exfor = sumxs_exfor + res_xs(i)
        else
          Nexp_av = Nexp_av + 1
          sumxs_av_exfor = sumxs_av_exfor + res_xs(i)
        endif
      endif
      if (res_type(i) == 'NDL') then
        Nlib = Nlib + 1
        sumxs_NDL = sumxs_NDL + res_xs(i)
      endif
      sumxs = sumxs + res_xs(i)
    enddo
    if (Ncomp > 0) av_xs_comp = sumxs_comp/Ncomp
    if (Ncomp_av > 0) av_xs_av_comp = sumxs_av_comp/Ncomp_av
    if (Nexp > 0) av_xs_exfor = sumxs_exfor/Nexp
    if (Nexp_av > 0) av_xs_av_exfor = sumxs_av_exfor/Nexp_av
    if (Nlib > 0) av_xs_NDL = sumxs_NDL/Nlib
    av_xs = sumxs/N
    do i = 1, N
      if (res_type(i) == 'Compilation') then
        if (res_av(i) == '') then
          varsumxs_comp = varsumxs_comp + (res_xs(i)-av_xs_comp)**2
        else
          varsumxs_av_comp = varsumxs_av_comp + (res_xs(i)-av_xs_av_comp)**2
        endif
      endif
      if (res_type(i) == 'EXFOR') then
        if (res_av(i) == '') then
          varsumxs_exfor = varsumxs_exfor + (res_xs(i)-av_xs_exfor)**2
        else
          varsumxs_av_exfor = varsumxs_av_exfor + (res_xs(i)-av_xs_av_exfor)**2
        endif
      endif
      if (res_type(i) == 'NDL') then
        varsumxs_NDL = varsumxs_NDL + (res_xs(i)-av_xs_NDL)**2
      endif
      varsumxs = varsumxs + (res_xs(i)-av_xs)**2
    enddo
    if (Ncomp > 0) var_xs_comp = 100. * sqrt(varsumxs_comp/Ncomp)/av_xs_comp
    if (Ncomp_av > 0) var_xs_av_comp = 100. * sqrt(varsumxs_av_comp/Ncomp_av)/av_xs_av_comp
    if (Nexp > 0) var_xs_exfor = 100. * sqrt(varsumxs_exfor/Nexp)/av_xs_exfor
    if (Nexp_av > 0) var_xs_av_exfor = 100. * sqrt(varsumxs_av_exfor/Nexp_av)/av_xs_av_exfor
    if (Nlib > 0) var_xs_NDL = 100. * sqrt(varsumxs_NDL/Nlib)/av_xs_NDL
    if (Nres > 0) var_xs = 100. * sqrt(varsumxs/Nres)/av_xs
    if (var_xs_comp < 1.e-10) var_xs_comp = 0.
    if (var_xs_av_comp < 1.e-10) var_xs_av_comp = 0.
    if (var_xs_exfor < 1.e-10) var_xs_exfor = 0.
    if (var_xs_av_exfor < 1.e-10) var_xs_av_exfor = 0.
    if (var_xs_NDL < 1.e-10) var_xs_NDL = 0.
    if (var_xs < 1.e-10) var_xs = 0.
  endif
!           
! Final dataset
! Rule D0, S0, Gg0, D1, S1, Gg1: RIPL-3 > Krticka (when enabled) > RIPL-2 > Mughabghab 2018 > EXFOR
! Rule Ig, If: Mughabghab 2018 > Sukhoruchkin 2015 > Kayzero >  JUKO > EXFOR
!       
  Nsel = 0
  N = Nres
  if (type <= 6) then
Loop1:  do
      do i = 1, N
        if (res_author(i) == 'RIPL-3') then
          Nsel = i
          exit Loop1
        endif
      enddo
      if (use_krticka) then
        do i = 1, N
          if (res_author(i) == 'Krticka') then
            Nsel = i
            exit Loop1
          endif
        enddo
      endif
      do i = 1, N
        if (res_author(i) == 'RIPL-2') then
          Nsel = i
          exit Loop1
        endif
      enddo
      do i = 1, N
        if (res_author(i) == 'Mughabghab-2018') then
          Nsel = i
          exit Loop1
        endif
      enddo
      Nsel = Nres_exp
      exit Loop1
    enddo Loop1
  else
Loop2:  do
      do i = 1, N
        if (res_author(i) == 'Mughabghab-2018') then
          Nsel = i
          exit Loop2
        endif
      enddo
      do i = 1, N
        if (res_author(i) == 'Sukhoruchkin') then
          Nsel = i
          exit Loop2
        endif
      enddo
      do i = 1, N
        if (res_author(i) == 'Kayzero') then
          Nsel = i
          exit Loop2
        endif
      enddo
      do i = 1, N
        if (res_author(i) == 'JUKO') then
          Nsel = i
          exit Loop2
        endif
      enddo
      Nsel = Nres_exp
      exit Loop2
    enddo Loop2
    if (type == 9) then
      resfile = trim(filespath)//'Ig_koning.ng'
      inquire (file = resfile, exist = lexist)
      if (lexist) then
        open (unit = 2, status = 'old', file = resfile)
        do
          read(2,'(2i4, 1x, a)', iostat = istat) iz, ia, reschoice
          if (istat == -1) exit
          if (istat > 0) call read_error(resfile, istat)
          if (iz == Z .and. ia == A) then
            do i = 1, N
              if (trim(res_author(i)) == trim(reschoice)) then
                Nsel = i
                exit
              endif
            enddo
          endif
        enddo
        close(2)
      endif
    endif
  endif
  if (Nsel > 0) then
    res_xs_sel = res_xs(Nsel)
    res_dxs_sel = res_dxs(Nsel)
    res_author_sel = res_author(Nsel)
    Nsave = Nsave +1
    N = Nsave
    Zsave(N) = Z
    Asave(N) = A
    Lisosave(N) = Liso
    xssave(N) = res_xs_sel
    dxssave(N) = res_dxs_sel
    refsave(N) = res_author_sel
    Nexpsave(N) = Nres_exp
    varsave(N) = var_xs
    compsave(N) = var_xs_comp
    NDLsave(N) = var_xs_NDL
    expsave(N) = var_xs_exfor
    do i = 1, Nres
      F = res_xs(i) / res_xs(Nsel)    
      if (F < 0.2 .or. F > 5.) then
        write(*,*) "Warning: Ratio= ", F, "for Z= ", Z , " A= ", A, "author ", res_author(i)
      endif          
    enddo
  else
    res_xs_sel = 0.
    res_dxs_sel = 0.
    res_author_sel = ''
  endif
  return
end subroutine procresonance
! Copyright A.J. Koning 2025
