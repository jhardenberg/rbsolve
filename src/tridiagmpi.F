#include "config.h"


*     Parallel tridiagonal solver
*     J.v.H. & G.P. 2002

*     Based on Mattor et al., Parallel Computing 21 (11) 1769--1782 (1995)


#define NR (2*NPR-2)
#define REAL real*8
#define COMPLEX complex*16

*     Tridiagonal MPI solver

      subroutine tridlhs(a,b,c,reda,redb,redc,xlh,xuh,
     &                   wom,womd,M,N,NPR,ip)

*     Solves all that can be solved once for all at the beginning
*     if the LHS is constant
*     Input:  a,b,c
*     Output: b,c,reda,redb,redc,xlh,xuh
*     Temporary: wom,womd

      implicit none
      integer ip,M,N,NPR,i
      REAL reda(N,0:NR+1),redb(N,0:NR+1)
      REAL redc(N,0:NR+1)
      REAL xlh(N,*),xuh(N,*)
      REAL a(N,*),b(N,*),c(N,*),wom(N,*),womd(N,*)

      call trid1pass(a,b,c,xlh,xuh,wom,womd,M,N)

#ifndef NOMPI
      if(NPR.ne.1) then
        call buildr_lhs(reda,redb,redc,xlh,xuh,M,N,NPR,ip) 
      endif
#endif

      end

      subroutine tridmpi(a,b,c,r,reda,redb,redc,redr,
     &                   xlh,xuh,xr,M,N,NPR,ip)
*     Solves the tridiagonal system using the output of tridlhs
*     Input:  a,b,c,r,reda,redb,redc,xlh,xuh
*     Output: xr
*     Temporary workspace: redr

      implicit none
cmpi      include 'mpif.h'
      integer ip,M,N,j,i,NPR
      REAL reda(N,0:NR+1),redb(N,0:NR+1)
      REAL redc(N,0:NR+1)
      COMPLEX redr(N,0:NR+1)
      REAL xlh(N,*),xuh(N,*)
      COMPLEX xr(N,*)
      REAL a(N,*),b(N,*),c(N,*)
      COMPLEX r(N,*)
      call trid2pass(a,b,c,r,xr,M,N)

#ifndef NOMPI
      if(NPR.ne.1) then

      call redsolve(reda,redb,redc,redr,xr,M,N,NPR,ip)
      call tridassemble(xr,xlh,xr,xuh,redr,
     &            M,N,NPR,ip)
      
      endif
#endif

      end

#ifndef NOMPI

      subroutine buildr_lhs(reda,redb,redc,xlh,xuh,M,N,NPR,ip)
*     Builds the LHS of the reduced system.
*     Communication intensive but can be run only once
*     if the LHS matrix is constant.

      implicit none
cmpi      include 'mpif.h'

      integer N,M,NPR,NRl
      REAL reda(N,0:NR+1),redb(N,0:NR+1)
      REAL redc(N,0:NR+1)
      REAL sreda(N,0:1),sredb(N,0:1),sredc(N,0:1)
      REAL xlh(N,*),xuh(N,*)
      integer ip,i,ierr

      if(ip.eq.1) then
         do i=1,N
            sredb(i,1)=xlh(i,M)
            sreda(i,1)=0
            sredc(i,1)=-1
         enddo
      else if (ip.eq.NPR) then
         do i=1,N
            sredb(i,0)=xuh(i,1)
            sreda(i,0)=-1
            sredc(i,0)=0
         enddo
      else
         do i=1,N
          sreda(i,0)=-1
          sredb(i,0)=xuh(i,1)
          sredc(i,0)=xlh(i,1)
          sreda(i,1)=xuh(i,M)
          sredb(i,1)=xlh(i,M)
          sredc(i,1)=-1
         enddo
      endif

      call MPI_ALLGATHER(sreda,2*N,MPI_REAL8,
     &              reda,2*N,MPI_REAL8,MPI_COMM_WORLD,ierr)

      call MPI_ALLGATHER(sredb,2*N,MPI_REAL8,
     &              redb,2*N,MPI_REAL8,MPI_COMM_WORLD,ierr)

      call MPI_ALLGATHER(sredc,2*N,MPI_REAL8,
     &              redc,2*N,MPI_REAL8,MPI_COMM_WORLD,ierr)

      end

      subroutine redsolve(reda,redb,redc,redr,xr,M,N,NPR,ip)
*     Builds and solves the reduced system which couples the slices.
*     This is where all communication occurs.
*
*     The reduced system has 2*NPR-2 rows for each of the N horizontal
*     modes; each process contributes two rows (one for the first and
*     the last) and needs back only its own two rows of the solution.
*     The modes are independent, so they are shared out: process q
*     solves the reduced systems of the q-th block of modes.
*      1. each process sends its two rows, for the modes of block q,
*         to process q
*      2. each process solves the systems of its block of modes
*      3. each process sends back to process p the two rows of the
*         solution which belong to p
*     Work and data moved per process do not grow with NPR.
*
*     Input:  reda,redb,redc (from buildr_lhs), xr
*     Output: redr, only the rows of this process (ip*2-2, ip*2-1)

#include "param.h"
#define NX ((nwax+1)*(2*nwaz+1))
      include 'mpif.h'

      integer N,M,NPR,ip
      REAL reda(N,0:NR+1),redb(N,0:NR+1)
      REAL redc(N,0:NR+1)
      COMPLEX redr(N,0:NR+1)
      COMPLEX xr(N,*)

*     mine(1:2,i): the two rows of this process for mode i
*     blk(1:2,ii,p): the two rows of process p for the ii-th mode
*     of the block of this process
      COMPLEX mine(2,NX),blk(2,NX+NPROC)
      integer cnt(NPROC),dsp(NPROC),bcnt(NPROC),bdsp(NPROC)
      integer q,i0,i1,nb,ii,jr,ierr

      if(N.ne.NX .or. NPR.ne.NPROC) then
         print *,'redsolve: unexpected problem size',N,NPR
         call MPI_ABORT(MPI_COMM_WORLD,7,ierr)
      endif

      do i=1,N
         mine(1,i)=-xr(i,1)
         mine(2,i)=-xr(i,M)
      enddo

*     Blocks of modes: block q is ((q-1)*N)/NPR+1 ... (q*N)/NPR
      do q=1,NPR
         dsp(q)=2*(((q-1)*N)/NPR)
         cnt(q)=2*((q*N)/NPR)-dsp(q)
      enddo
      i0=((ip-1)*N)/NPR+1
      i1=(ip*N)/NPR
      nb=i1-i0+1
      do q=1,NPR
         bcnt(q)=2*nb
         bdsp(q)=(q-1)*2*nb
      enddo

      call MPI_ALLTOALLV(mine,cnt,dsp,MPI_COMPLEX16,
     &                   blk,bcnt,bdsp,MPI_COMPLEX16,
     &                   MPI_COMM_WORLD,ierr)

*     Rows 2*q-2 and 2*q-1 come from process q. Rows 0 and NR+1 are
*     not part of the system.
      do q=1,NPR
         jr=2*q-2
         do ii=1,nb
            redr(i0+ii-1,jr)=blk(1,(q-1)*nb+ii)
            redr(i0+ii-1,jr+1)=blk(2,(q-1)*nb+ii)
         enddo
      enddo

      call tridagr(reda,redb,redc,redr,NR,N,i0,i1)

      do q=1,NPR
         jr=2*q-2
         do ii=1,nb
            blk(1,(q-1)*nb+ii)=redr(i0+ii-1,jr)
            blk(2,(q-1)*nb+ii)=redr(i0+ii-1,jr+1)
         enddo
      enddo

      call MPI_ALLTOALLV(blk,bcnt,bdsp,MPI_COMPLEX16,
     &                   mine,cnt,dsp,MPI_COMPLEX16,
     &                   MPI_COMM_WORLD,ierr)

      jr=2*ip-2
      do i=1,N
         redr(i,jr)=mine(1,i)
         redr(i,jr+1)=mine(2,i)
      enddo

      end

*       NOMPI
#endif

      subroutine tridassemble(xs,xlh,xr,xuh,reds,M,N,NPR,ip)
*     Assembles the final solution using the solution of the
*     reduced system

      implicit none

      integer i,j,M,ip,N,ip2m2,ip2m1,NPR
      COMPLEX xr(N,M)
      REAL xlh(N,M),xuh(N,M)
      COMPLEX reds(N,0:NR),xs(N,M)
      COMPLEX uhcoeff(N),lhcoeff(N)

      ip2m1=ip*2-1
      ip2m2=ip*2-2

      if(ip.eq.1) then
         do i=1,N
            lhcoeff(i)=reds(i,ip2m1)
         enddo
         do j=1,M
            do i=1,N
               xs(i,j)=xr(i,j)+lhcoeff(i)*xlh(i,j)
            enddo
         enddo
      else if(ip.eq.NPR) then
         do i=1,N
            uhcoeff(i)=reds(i,ip2m2)
         enddo
         do j=1,M
            do i=1,N
               xs(i,j)=xr(i,j)+uhcoeff(i)*xuh(i,j)
            enddo
         enddo
      else
         do i=1,N
           uhcoeff(i)=reds(i,ip2m2)
           lhcoeff(i)=reds(i,ip2m1)
         enddo
         do j=1,M
            do i=1,N
               xs(i,j)=xr(i,j)+lhcoeff(i)*xlh(i,j)+uhcoeff(i)*xuh(i,j)
            enddo
         enddo
      endif
   
      end

      subroutine trid1pass(a,b,c,xlh,xuh,wom,womd,M,N)
*     Precomputes all arrays which can be 
*     computed once for all at the beginning
*     if the LHS is constant
*     omega is stored in b and the denominators in c
*     wom and womd are workspace arrays 
*     r and xr could be used for these ...

      implicit none

      integer N,M
      REAL a(N,M),b(N,M),c(N,M)
      REAL xlh(N,M),xuh(N,M),womd(N,M),wom(N,M)
      REAL denom
      integer i,j

*     Forward substitution
      do i=1,N
         womd(i,1)=1./b(i,1)
         wom(i,1)=c(i,1)*womd(i,1)
      enddo
      do j=2,M
         do i=1,N
           denom=b(i,j)-a(i,j)*wom(i,j-1)
*          if(denom.eq.0) call diverror()
           womd(i,j)=1./denom
           wom(i,j)=c(i,j)*womd(i,j)
         enddo
      enddo

*     Back substitution
      do i=1,N
         xlh(i,M)=-wom(i,M)
         xuh(i,M)=a(i,M)/b(i,M)
      enddo
      do j=M-1,1,-1
         do i=1,N
            xlh(i,j)=-wom(i,j)*xlh(i,j+1)
            denom=b(i,j)-c(i,j)*xuh(i,j+1)
*           if(denom.eq.0) diverror()
            xuh(i,j)=a(i,j)/denom
         enddo
      enddo
      
*     Forward again
      do i=1,N
         xuh(i,1)=-xuh(i,1)
         b(i,1)=wom(i,1)
         c(i,1)=womd(i,1)
      enddo
      do j=2,M
         do i=1,N
            xuh(i,j)=-xuh(i,j)*xuh(i,j-1)
            b(i,j)=wom(i,j)
            c(i,j)=womd(i,j)
         enddo
      enddo

      end

      subroutine trid2pass(a,om,omd,r,xr,M,N)
*     Computes the xr array
*     om and omd are usually stored in b and c respectively

      implicit none

      integer N,M

      REAL a(N,M)
      COMPLEX r(N,M),xr(N,M)
      REAL omd(N,M),om(N,M)
      integer i,j

      do i=1,N
         xr(i,1)=r(i,1)*omd(i,1)
      enddo
*     Forward sobstitution
      do j=2,M
         do i=1,N
            xr(i,j)=(r(i,j)-a(i,j)*xr(i,j-1))*omd(i,j)
         enddo
      enddo
      
*     Back substitution
      do j=M-1,1,-1
         do i=1,N
            xr(i,j)=xr(i,j)-om(i,j)*xr(i,j+1)
         enddo
      enddo
 
      end

#ifndef NOMPI
      subroutine TRIDAGR(A,B,C,U,Nn,N,i0,i1)
*     Solves in place the tridiagonal systems i0...i1 (out of N)
*     using the Thomas algorithm: rows 1...Nn, right-hand side and
*     solution in U.
*     Based on a modification of the NR routine.
*     Safety checks are left out for greater speed
*     on pipelining CPUs.

#include "param.h"
#define NX ((nwax+1)*(2*nwaz+1)) 
#define NNR (2*NPROC-2) 

      integer Nn,N,i0,i1
      REAL A(N,0:Nn+1),B(N,0:Nn+1),C(N,0:Nn+1)
      COMPLEX U(N,0:Nn+1)
      REAL bet(NX)
      REAL	gam( NX  ,NNR )

      do i=i0,i1
         bet(i)=1./B(i,1)
         U(i,1)=U(i,1)*bet(i)
      enddo

      do 11 j=2,Nn
         do i=i0,i1
          gam(i,j)=C(i,j-1)*bet(i)
          bet(i)=1./(B(i,j)-A(i,j)*gam(i,j))
          U(i,j)=(U(i,j)-A(i,j)*U(i,j-1))*bet(i)
         enddo
11    continue

      do 12 j=Nn-1,1,-1
         do i=i0,i1
          U(i,j)=U(i,j)-gam(i,j+1)*U(i,j+1)
         enddo
12    continue

      return
      end
#endif
