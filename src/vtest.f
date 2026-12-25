C     Last change:  BCM  29 Oct 97    7:39 am
      SUBROUTINE vtest(X,I1,Ib,Ie)
      IMPLICIT NONE
C***********************************************************************
c     This routine is modified code which originally appeared in X12W -
c     the seasonal adjustment program developed by the Budesbank
C***********************************************************************
      INCLUDE 'srslen.prm'
      INCLUDE 'x11opt.cmn'
C-----------------------------------------------------------------------
      INTEGER i,I1,Ib,Ie,j,n1,nmin
      DOUBLE PRECISION s,smax,st,t,tw,X,t4,tt
      DIMENSION X(*),t(40),t4(40),s(PSP)
C-----------------------------------------------------------------------
      LOGICAL dpeq
      EXTERNAL dpeq
C-----------------------------------------------------------------------
      DATA t/
     & .5410D0,.3924D0,.3264D0,.2880D0,.2624D0,.2440D0,.2299D0,.2187D0,
     & .2096D0,.2020D0,.1955D0,.1900D0,.1851D0,.1808D0,.1770D0,.1735D0,
     & .1704D0,.1676D0,.1650D0,.1627D0,.1605D0,.1585D0,.1566D0,.1548D0,
     & .1532D0,.1517D0,.1502D0,.1488D0,.1476D0,.1463D0,.1452D0,.1441D0,
     & .1431D0,.1421D0,.1411D0,.1402D0,.1393D0,.1385D0,.1377D0,.1370D0/
      DATA t4/
     & .9065D0,.7679D0,.6839D0,.6287D0,.5894D0,.5598D0,.5365D0,.5175D0,
     & .5018D0,.4884D0,.4769D0,.4668D0,.4579D0,.4500D0,.4430D0,.4365D0,
     & .4307D0,.4254D0,.4205D0,.4159D0,.4118D0,.4079D0,.4042D0,.4008D0,
     & .3976D0,.3946D0,.3918D0,.3891D0,.3866D0,.3842D0,.3819D0,.3797D0,
     & .3776D0,.3756D0,.3737D0,.3719D0,.3702D0,.3685D0,.3669D0,.3654D0/
C***********************************************************************
c     This routine performs Cochran's test to determine if the months
c     are heteroskedastic.
C***********************************************************************
      tw=0D0
      I1=0
      smax=-10.D0
      nmin=100
      st=1D0
      IF(Muladd.eq.1)st=0D0
      DO i=1,Ny
       n1=1
       j=Ib+i-1
       s(i)=0D0
       DO WHILE (.true.)
        s(i)=s(i)+(X(j)-st)**2D0
        j=j+Ny
        n1=n1+1
        IF(j.gt.Ie)THEN
         nmin=min0(nmin,n1-2)
         s(i)=s(i)/dble(n1-1)
         smax=dmax1(smax,s(i))
         tw=tw+s(i)
         GO TO 10
        END IF
       END DO
   10  CONTINUE
      END DO
      IF(.not.dpeq(tw,0D0))tw=smax/tw
      IF(nmin.gt.40)nmin=40
      tt=t(nmin)
      IF(Ny.eq.4)tt=t4(nmin)
      IF(tw.ge.tt)I1=1
      RETURN
      END
