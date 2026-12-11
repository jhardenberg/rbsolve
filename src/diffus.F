
#include "config.h"

c---------------------------------------------------------------------
      subroutine diffus (u_n,invRe,qv,rv,sv,K2,Lu_n)
      
#include "param.h"
      
      complex*16 u_n(nwax+1,2*nwaz+1,0:Nyl+1)
      real*8 invRe,qv(Ny),rv(Ny),sv(Ny),rv1,sv1,qv1
      real*8 K2(nwax+1,2*nwaz+1)
      complex*16 Lu_n(nwax+1,2*nwaz+1,0:Nyl+1)
      integer jj

c Calcolo il termine diffusivo

      do j=Nylmin,Nylmax
       jj=j+Nybase
       qv1=invRe*2.d0*qv(jj)
       rv1=invRe*2.d0*rv(jj)
       sv1=invRe*2.d0*sv(jj)
       Lu_n(:,:,j)=qv1*u_n(:,:,j-1)-(rv1
     +   +invRe*K2(:,:))*u_n(:,:,j)+sv1*u_n(:,:,j+1) 
      enddo

      return
      end

      subroutine addrotw (u_n,v_n,ff,Lu_n,Lv_n)

#include "param.h"

      complex*16 u_n(nwax+1,2*nwaz+1,0:Nyl+1)
      complex*16 v_n(nwax+1,2*nwaz+1,0:Nyl+1)
      complex*16 Lu_n(nwax+1,2*nwaz+1,0:Nyl+1)
      complex*16 Lv_n(nwax+1,2*nwaz+1,0:Nyl+1)
      real*8 ff
      integer jj

      do j=Nylmin,Nylmax
           Lu_n(:,:,j)=Lu_n(:,:,j)-ff*v_n(:,:,j)
           Lv_n(:,:,j)=Lv_n(:,:,j)+ff*u_n(:,:,j)
      enddo 
    
      return
      end 

      subroutine addrot (u_n,v_n,w_n,om_y,om_z,Lu_n,Lv_n,Lw_n)
 
#include "param.h"
 
       complex*16 u_n(nwax+1,2*nwaz+1,0:Nyl+1)
       complex*16 v_n(nwax+1,2*nwaz+1,0:Nyl+1)
       complex*16 w_n(nwax+1,2*nwaz+1,0:Nyl+1)
       complex*16 Lu_n(nwax+1,2*nwaz+1,0:Nyl+1)
       complex*16 Lv_n(nwax+1,2*nwaz+1,0:Nyl+1)
       complex*16 Lw_n(nwax+1,2*nwaz+1,0:Nyl+1)
       real*8 om_y,om_z
       integer jj
 
       do j=Nylmin,Nylmax
            Lu_n(:,:,j)=Lu_n(:,:,j)+om_y*w_n(:,:,j)-om_z*v_n(:,:,j)
            Lv_n(:,:,j)=Lv_n(:,:,j)+om_z*u_n(:,:,j)
            Lw_n(:,:,j)=Lw_n(:,:,j)-om_y*u_n(:,:,j)
       enddo 
     
       return
       end 

#if defined(ROTATION_PATTERN_Y) || defined(ROTATION_PATTERN_Z)
      subroutine addrotpat (u_n,v_n,w_n,uo,vo,wo,om_y,om_z,
     +   Lu_n,Lv_n,Lw_n
#ifdef ROTATION_PATTERN_Y
     + ,om_y_pato
#endif
#ifdef ROTATION_PATTERN_Z
     + ,om_z_pato
#endif
     + )

*     Adds the Coriolis terms for a rotation which varies in the
*     horizontal: om_y*om_y_pato(x,z) and/or om_z*om_z_pato(x,z).
*
*     The products pattern*velocity are computed in physical space
*     (pseudospectrally, like the advective terms) using the physical
*     space velocities uo,vo,wo, and then transformed (and dealiased)
*     back to spectral space. Multiplying the spectral coefficients
*     of pattern and velocity mode by mode would be a convolution in
*     physical space, not a product.
*
*     A component without a pattern is uniform and is added directly
*     in spectral space, as in addrot.
 
#include "param.h"
 
       complex*16 u_n(nwax+1,2*nwaz+1,0:Nyl+1)
       complex*16 v_n(nwax+1,2*nwaz+1,0:Nyl+1)
       complex*16 w_n(nwax+1,2*nwaz+1,0:Nyl+1)
       complex*16 Lu_n(nwax+1,2*nwaz+1,0:Nyl+1)
       complex*16 Lv_n(nwax+1,2*nwaz+1,0:Nyl+1)
       complex*16 Lw_n(nwax+1,2*nwaz+1,0:Nyl+1)
       real*8 uo(Nx,Nz,0:Nylmem+1)
       real*8 vo(Nx,Nz,0:Nylmem+1)
       real*8 wo(Nx,Nz,0:Nylmem+1)
#ifdef ROTATION_PATTERN_Y
       real*8 om_y_pato(Nx,Nz)
#endif
#ifdef ROTATION_PATTERN_Z
       real*8 om_z_pato(Nx,Nz)
#endif
       real*8 om_y,om_z

*     Workspace: one horizontal plane in physical and spectral space
       real*8 prod(Nx,Nz)
       complex*16 cprod(nwax+1,2*nwaz+1)
 
       do j=Nylmin,Nylmax

*     u equation:  + om_y*w - om_z*v

            prod(:,:)=0.d0
#ifdef ROTATION_PATTERN_Y
            prod(:,:)=prod(:,:)+om_y*om_y_pato(:,:)*wo(:,:,j)
#else
            Lu_n(:,:,j)=Lu_n(:,:,j)+om_y*w_n(:,:,j)
#endif
#ifdef ROTATION_PATTERN_Z
            prod(:,:)=prod(:,:)-om_z*om_z_pato(:,:)*vo(:,:,j)
#else
            Lu_n(:,:,j)=Lu_n(:,:,j)-om_z*v_n(:,:,j)
#endif
            call Fourier2_single2d(prod,cprod)
            Lu_n(:,:,j)=Lu_n(:,:,j)+cprod(:,:)

*     v equation:  + om_z*u

#ifdef ROTATION_PATTERN_Z
            prod(:,:)=om_z*om_z_pato(:,:)*uo(:,:,j)
            call Fourier2_single2d(prod,cprod)
            Lv_n(:,:,j)=Lv_n(:,:,j)+cprod(:,:)
#else
            Lv_n(:,:,j)=Lv_n(:,:,j)+om_z*u_n(:,:,j)
#endif

*     w equation:  - om_y*u

#ifdef ROTATION_PATTERN_Y
            prod(:,:)=-om_y*om_y_pato(:,:)*uo(:,:,j)
            call Fourier2_single2d(prod,cprod)
            Lw_n(:,:,j)=Lw_n(:,:,j)+cprod(:,:)
#else
            Lw_n(:,:,j)=Lw_n(:,:,j)-om_y*u_n(:,:,j)
#endif

       enddo 
     
       return
       end 
#endif
