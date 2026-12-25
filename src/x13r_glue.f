c-----------------------------------------------------------------------
c x13r glue code. Not part of the Census Bureau source.
c-----------------------------------------------------------------------
c x13rrun runs X-13 with its console output (unit STDOUT, see stdio.i)
c connected to the file named in argument 0, and closes every unit the
c run leaves open. X-13 relies on the end of the program to close some
c of them. Istat is 0 for a complete run, 1 if X-13 failed, and 2 if
c SEATS produced no seasonally adjusted series.
c-----------------------------------------------------------------------
      SUBROUTINE x13rrun(Istat)
      IMPLICIT NONE
      INCLUDE 'stdio.i'
      INTEGER MINUNT,MAXUNT
      PARAMETER(MINUNT=7,MAXUNT=99)
      LOGICAL Lnosa,wasopn(MINUNT:MAXUNT),isopn
      INTEGER Istat,i,ios
      CHARACTER consol*(PFILCR)
      COMMON /x13rcm/ Lnosa
      DO i=MINUNT,MAXUNT
       INQUIRE(UNIT=i,OPENED=wasopn(i))
      END DO
      Lnosa=.false.
      Istat=1
      CALL rgetarg(0,consol)
      OPEN(UNIT=STDOUT,FILE=consol,STATUS='UNKNOWN',IOSTAT=ios)
      IF(ios.eq.0)THEN
       CALL x13main(Istat)
       Istat=min(Istat,1)
       IF(Istat.eq.0.and.Lnosa)Istat=2
      END IF
      DO i=MINUNT,MAXUNT
       INQUIRE(UNIT=i,OPENED=isopn)
       IF(isopn.and.(.not.wasopn(i)))CLOSE(i,IOSTAT=ios)
      END DO
      RETURN
      END
c-----------------------------------------------------------------------
c x13rsa is called from x11ari.f after the main SEATS run. Hvstsa is the
c flag X-13 itself uses to tell whether SEATS decomposed the series.
c-----------------------------------------------------------------------
      SUBROUTINE x13rsa
      IMPLICIT NONE
      INCLUDE 'seatlg.cmn'
      LOGICAL Lnosa
      COMMON /x13rcm/ Lnosa
      Lnosa=.not.Hvstsa
      RETURN
      END
c-----------------------------------------------------------------------
c rgetarg replaces the getarg intrinsic in getxop.f. It asks the C
c wrapper for argument N, which R passed to x13_run().
c-----------------------------------------------------------------------
      SUBROUTINE rgetarg(N,Arg)
      IMPLICIT NONE
      INTEGER N,i,nchr
      CHARACTER*(*) Arg
      INTEGER buf(1024)
      nchr=min(len(Arg),1024)
      CALL x13rarg(N,buf,nchr)
      DO i=1,len(Arg)
       IF(i.le.nchr)THEN
        Arg(i:i)=char(buf(i))
       ELSE
        Arg(i:i)=' '
       END IF
      END DO
      RETURN
      END
