c-----------------------------------------------------------------------
c x13r glue code. Not part of the Census Bureau source.
c-----------------------------------------------------------------------
c Main program of the executable that x13_run() starts for every run.
c Its exit status is 3 if X-13 finished, 4 if X-13 failed, and 5 if
c SEATS produced no seasonally adjusted series. Any other status is a
c crash, including 0, because a Fortran STOP inside X-13 exits with 0.
c-----------------------------------------------------------------------
      PROGRAM x13r
      IMPLICIT NONE
      LOGICAL Lnosa
      INTEGER ifail
      COMMON /x13rcm/ Lnosa
      Lnosa=.false.
      CALL x13main(ifail)
      IF(ifail.gt.0)CALL exit(4)
      IF(Lnosa)CALL exit(5)
      CALL exit(3)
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
