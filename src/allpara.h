
      real*8 ptan,qtan 
      real*8 DD,Lx,Lz,Re,invRe,dt,dx,dz 
      real*8 kxmin,kzmin,Ra,Kscalar,Pr,Rt,Rs,Le,Omegay,Omegaz

      real*8 alfa(3),beta(3),gamma(3),zeta(3) 
      integer*4 nsave,nsnc,ttot

*     The integers come last, so that no padding is needed to align
*     the real*8 variables
      common/ALLPARA/ptan,qtan,DD,Re,Lx,Lz,invRe,dt,dx,dz,
     +   kxmin,kzmin,alfa,beta,gamma,zeta,Ra,Kscalar,Pr,
     +   Rt,Rs,Le,Omegay,Omegaz,nsave,nsnc,ttot

      namelist /numeric/ptan,qtan,dt,ttot,nsave,nsnc,alfa,beta,gamma,zeta
      namelist /phys/Lx,Lz,DD,Ra,Re,Pr,Kscalar,Rt,Rs,Le,Omegay,Omegaz
