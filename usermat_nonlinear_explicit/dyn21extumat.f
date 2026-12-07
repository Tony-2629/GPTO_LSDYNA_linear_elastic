c
c     This file contains the interfaces to external material routines.
c
c     All external materials routines are called from
c     *MAT_USER_DEFINED_MATERIALS by setting parameter 7 (EXT) on card
c     2. See comments in respective interface below for keyword usage.
c
c     The EXT-options are:
c     EXT=1: Old interface to Abaqus VUMAT
c     EXT=2: Interface to Abaqus VUMAT
c     EXT=3: Interface to Abaqus UMAT
c     EXT=4: Interface to Abaqus VUANISOHYPER_INV
c     EXT=5: Interface to Abaqus VUANISOHYPER_STRAIN (not yet supported)
c     EXT=6: Interface to Abaqus UANISOHYPER_INV
c     EXT=7: Interface to Abaqus UANISOHYPER_STRAIN  (not yet supported)
c
c     Main interface routines found in this file: 
c     ext_vumat
c     ext_umat
c     ext_vuanisohyper_inv
c     ext_uanisohyper_inv

c     ext_vecumat (old interface)
c
c     Utility routines:
c     sinv
c     sprinc
c     sprind
c     vsprinc
c     vsprind
c     stdb_abqerr
c     xplb_abqerr
c     xplb_exit
c     xit
c     ext_plrdec_s         (see usage in ext_umat42)
c     ext_push_forward_s   (see usage in ext_umat42)
c
c     Observe that these interfaces are still experimental and not all
c     input parameters are supported.
c     -------------------------------------------------------------------
c     VUMAT-interface - EXPERIMENTAL
c     -------------------------------------------------------------------
      subroutine ext_vumat(nblock,ndir,nshr,nstatev,nfieldv,nprops,
     $     lanneal,steptime,totaltime,dt,coordmp,charlength
     $     ,props,density,straininc,relspininc,tempold,stretchold,
     $     defgradold,fieldold,stressold,stateold,enerinternold,
     $     enerinelasold,tempnew,stretchnew,defgradnew,fieldnew,
     $     stressnew,statenew,enerinternnew,enerinelasnew,capa,failels
     $     ,crv,nnpcrv,idelev,lft,llt,eltype,mt)
c
c     ******************************************************************
c     |  Livermore Software Technology Corporation  (LSTC)             |
c     |  ------------------------------------------------------------  |
c     |  Copyright 1987-2008 Livermore Software Tech. Corp             |
c     |  All rights reserved                                           |
c     ******************************************************************
c
      implicit none
      include 'nlqparm'
      include 'iounits.inc'
c
c     Currently this interface is called by setting parameter 7 on card
c     2 (EXT) in *MAT_USER_DEFINED_MATERIAL_MODELS to 2. Parameter 8
c     on card 2 (EPSHV) defines which history variable contains
c     effective plastic strain (for post-processing), if used.
c     
c     LMC should be set to 2 for IBULK and IG, and user material
c     parameters are set using LMCA only. IORTHO, IVECT, and IHYPER are
c     automatically set as below and cannot be changed by the user.
c
c     Keyword input:
c     *MAT_USER_DEFINED_MATERIAL_MODELS
c     $      MID        RO        MT       LMC       NHV    IORTHO     IBULK        IG
c                                            2                   1         1         2
c     $    IVECT     IFAIL    ITHERM    IHYPER      IEOS      LMCA       EXT     EPSHV
c              1                            -1                             2
c     $     AOPT      MACF        XP        YP        ZP        A1        A2        A3
c
c     $       V1        V2        V3        D1        D2        D3      BETA
c
c     $     BULK         G
c
c     $       P1        P2        P3        P4        P5        P6        P7        P8
c
c     $       P9       P10   ... etc ...
c
c
c     VUMAT input parameters:
c     
c     nblock     = block size, i.e. number of elements to loop over
c     ndir       = no. spacial directions
c     nshr       = no. shear components
c     nstatev    = no. history variables
c     nfieldv    = no. field variables (not used)
c     nprops     = no. input parameters, P1, P2, ...
c     lanneal    = annealing on/off (not used)
c     steptime   = time since beginning of step (equal to step size here)
c     totaltime  = current time
c     dt         = step size
c     cmname     = material name, MATXX where XX=41-50
c     coordmp    = global integration point coordinates
c     charlength = characteristic element length
c     props      = input parameters, P1, P2, ...
c     density    = material density
c     straininc  = strain increment
c     relspininc = incrementive relative rotation (not used)
c     tempold    = previous temperature (set to current)
c     stretchold = previous stretchtensor
c     defgradold = prevous deformation gradient
c     fieldold   = previous field values (not used)
c     stressold  = previous stress
c     stateold   = previous history variables
c     enerinternold  = previous internal energy (not used)
c     enerinelastold = previous inelastic energy (not used)
c     tempnew    = current temperature
c     stretchnew = current stretch tensor
c     defgradnew = current deformation gradient
c     fieldnew   = current field values (not used)
c
c     VUMAT output parameters:
c
c     stressnew  = current stress
c     statenew   = current history variables
c     enerinternnew = current internal energy (not used)
c     enerinelastnew = current inelastic energy (not used)
c
c     Additional LS-DYNA parameters: (These should be accessed for index
c     i=lft,llt. The relation between Abaqus and LS-DYNA indexing is
c     nblock=llt-lft+1, ie. i=j+lft-1 where j=1,nblock)
c
c     capa        = transverse shear correction factor
c     crv, nnpcrv = curve data 
c     failels     = flag for failure of elements
c     idelev      = element id
c     lft,llt     = index bounds
c     eltype      = element type
c
c     VUMAT parameters
      integer nblock,ndir,nshr,nstatev,nfieldv,nprops
      real lanneal,steptime,totaltime,dt
      real props(nprops), density(nblock), coordmp(nblock,*),
     $     charlength(nblock), straininc(nblock,ndir+nshr),
     $     relspininc(nblock,nshr), tempold(nblock), stretchold(nblock
     $     ,ndir+nshr), defgradold(nblock,ndir+nshr+nshr),
     $     fieldold(nblock,nfieldv), stressold(nblock,ndir+nshr),
     $     stateold(nblock,nstatev), enerinternold(nblock),
     $     enerinelasold(nblock), tempnew(nblock), stretchnew(nblock
     $     ,ndir+nshr), defgradnew(nblock,ndir+nshr+nshr),
     $     fieldnew(nblock,nfieldv), stressnew(nblock,ndir+nshr),
     $     statenew(nblock,nstatev), enerinternnew(nblock),
     $     enerinelasnew(nblock)
      character*80 cmname
c     Additional LS-DYNA parameters you may use
      real crv(lq1,2,*),capa
      integer nnpcrv(*),lft,llt,mt
      integer*8 idelev(*)
      logical failels(*)
      character*5 eltype
c     Initializing user message
      character*80 message
      message = 'No VUMAT subroutine implemented!'
c     Material name string
      write(cmname,'(A3,I2)') 'MAT',mt
c
c     Calling VUMAT routines (41-50 available)
c
      if (mt.eq.41) then
c        Set message and replace below routine call with your routine.
         message = 'Running default ext_vumat41'
         call ext_vumat41(nblock,ndir,nshr,nstatev,nfieldv,nprops,
     $     lanneal,steptime,totaltime,dt,cmname,coordmp,charlength
     $     ,props,density,straininc,relspininc,tempold,stretchold,
     $     defgradold,fieldold,stressold,stateold,enerinternold,
     $     enerinelasold,tempnew,stretchnew,defgradnew,fieldnew,
     $     stressnew,statenew,enerinternnew,enerinelasnew)
      elseif (mt.eq.42) then
c        Insert your message and routine call here
      elseif (mt.eq.43) then
c        Insert your message and routine call here
      elseif (mt.eq.44) then
c        Insert your message and routine call here
      elseif (mt.eq.45) then
c        Insert your message and routine call here
      elseif (mt.eq.46) then
c        Insert your message and routine call here
      elseif (mt.eq.47) then
c        Insert your message and routine call here
      elseif (mt.eq.48) then
c        Insert your message and routine call here
      elseif (mt.eq.49) then
c        Insert your message and routine call here
      elseif (mt.eq.50) then
c        Insert your message and routine call here
      endif
      call ext_user_message (message,mt)
      return
      end
c
      subroutine ext_vumat41(nblock,ndir,nshr,nstatev,nfieldv,nprops,
     $     lanneal,steptime,totaltime,dt,cmname,coordmp,charlength
     $     ,props,density,straininc,relspininc,tempold,stretchold,
     $     defgradold,fieldold,stressold,stateold,enerinternold,
     $     enerinelasold,tempnew,stretchnew,defgradnew,fieldnew,
     $     stressnew,statenew,enerinternnew,enerinelasnew)
c
c     ******************************************************************
c     |  Livermore Software Technology Corporation  (LSTC)             |
c     |  ------------------------------------------------------------  |
c     |  Copyright 1987-2008 Livermore Software Tech. Corp             |
c     |  All rights reserved                                           |
c     ******************************************************************
c
c     Orthotropic hyperelastic example routine for solids/shells
c
c     Example keyword input:
c     *MAT_USER_DEFINED_MATERIAL_MODELS
c     $      MID        RO        MT       LMC       NHV    IORTHO     IBULK        IG
c              3    1.0E-6        41         2         0         1         1         2
c     $    IVECT     IFAIL    ITHERM    IHYPER      IEOS      LMCA       EXT     EPSHV
c              1         0         0        -1         0         9         2         0 
c     $     AOPT      MACF        XP        YP        ZP        A1        A2        A3
c            2.0       1.0       0.0       0.0       0.0       1.0       1.0       0.0
c     $       V1        V2        V3        D1        D2        D3      BETA
c            0.0       0.0       0.0      -1.0       1.0       0.0       0.0         0
c     $     BULK         G
c        7361.53      84.0
c     $       E1        E2        E3      PR21      PR31      PR32       G12       G23
c        7361.53   2788.49    1000.0      0.48      0.01      0.01   1764.07      84.0
c     $      G31        P2        P3        P4        P5        P6        P7        P8
c           84.0       0.0       0.0       0.0       0.0       0.0       0.0       0.0
c
c     Abaqus parameters
      dimension props(nprops), density(nblock), coordmp(nblock,*),
     $     charlength(nblock), straininc(nblock,ndir+nshr),
     $     relspininc(nblock,nshr), tempold(nblock), stretchold(nblock
     $     ,ndir+nshr), defgradold(nblock,ndir+nshr+nshr),
     $     fieldold(nblock,nfieldv), stressold(nblock,ndir+nshr),
     $     stateold(nblock,nstatev), enerinternold(nblock),
     $     enerinelasold(nblock), tempnew(nblock), stretchnew(nblock
     $     ,ndir+nshr), defgradnew(nblock,ndir+nshr+nshr),
     $     fieldnew(nblock,nfieldv), stressnew(nblock,ndir+nshr),
     $     statenew(nblock,nstatev), enerinternnew(nblock),
     $     enerinelasnew(nblock)
      character*80 cmname
c     Local variables
      real sig(6),d(6),u(3,3)
      integer i11,i12,i13,i21,i22,i23,i31,i32,i33
      integer intv(100)
      real realv(100)
      character*8 charv(100)
      character*500 string
      real tol
c     Parameters
      e1  = props(1)
      e2  = props(2)
      e3  = props(3)
      v21 = props(4)
      v31 = props(5)
      v32 = props(6)
      g12 = props(7)
      g23 = props(8)
      g31 = props(9)            
      v12 = v21*e1/e2
      v23 = v32*e2/e3
      v13 = v31*e1/e3
c     Stiffness matrix 
      s   = (1.-v12*v21-v23*v32-v31*v13-2*v21*v32*v13)/(e1*e2*e3)
      c11 = (1. - v23*v32)/(e2*e3*s)
      c12 = (v21 + v31*v23)/(e2*e3*s)
      c21 = c12
      c13 = (v31 + v21*v32)/(e2*e3*s)
      c31 = c13
      c22 = (1. - v31*v13)/(e1*e3*s)
      c23 = (v32 + v31*v12)/(e1*e3*s)
      c32 = c23
      c33 = (1. - v12*v21)/(e1*e2*s)
      c44 = g12
      c55 = g23
      c66 = g31
      if (nshr.eq.3) then
c        Hyperelastic example routine for solids corresponding to MAT_002
c        Indices
         i11 = 1
         i22 = 2
         i33 = 3
         i12 = 4
         i21 = 4
         i23 = 5
         i32 = 5
         i31 = 6
         i13 = 6
         do i=1,nblock
            do j=1,6
               sig(j) = stressold(i,j)
            enddo        
            do j=1,3
               d(j) = straininc(i,j)
            enddo
            do j=4,6
               d(j) = 2.0*straininc(i,j)
            enddo
            u(1,1) = stretchnew(i,i11)
            u(2,1) = stretchnew(i,i21)
            u(3,1) = stretchnew(i,i31)
            u(1,2) = stretchnew(i,i12)
            u(2,2) = stretchnew(i,i22)
            u(3,2) = stretchnew(i,i32)
            u(1,3) = stretchnew(i,i13)
            u(2,3) = stretchnew(i,i23)
            u(3,3) = stretchnew(i,i33)
c           
c           Right green-st. venant strain tensor
            g1 = 0.5*(u(1,1)*u(1,1)+u(2,1)*u(2,1)+ u(3,1)*u(3,1)-1.)
            g2 = 0.5*(u(1,2)*u(1,2)+u(2,2)*u(2,2)+ u(3,2)*u(3,2)-1.)
            g3 = 0.5*(u(1,3)*u(1,3)+u(2,3)*u(2,3)+ u(3,3)*u(3,3)-1.)
            g4 = 0.5*(u(1,1)*u(1,2)+u(2,1)*u(2,2)+ u(3,1)*u(3,2))
            g5 = 0.5*(u(1,2)*u(1,3)+u(2,2)*u(2,3)+ u(3,2)*u(3,3))
            g6 = 0.5*(u(1,1)*u(1,3)+u(2,1)*u(2,3)+ u(3,1)*u(3,3))
c           Second piola-kirchhoff stress tensor
            s1 = c11*g1 + c12*g2 + c13*g3
            s2 = c21*g1 + c22*g2 + c23*g3
            s3 = c31*g1 + c32*g2 + c33*g3
            s4 = 2.*c44*g4
            s5 = 2.*c55*g5
            s6 = 2.*c66*g6
c           Jacobian
            detU = u(1,1)*(u(2,2)*u(3,3)-u(2,3)*u(3,2))-
     .           u(1,2)*(u(2,1)*u(3,3)-u(2,3)*u(3,1))+
     .           u(1,3)*(u(2,1)*u(3,2)-u(2,2)*u(3,1))
c           Cauchy stresses u*s*u^t
            us11 = u(1,1)*s1 + u(1,2)*s4 + u(1,3)*s6
            us12 = u(1,1)*s4 + u(1,2)*s2 + u(1,3)*s5
            us13 = u(1,1)*s6 + u(1,2)*s5 + u(1,3)*s3
            us21 = u(2,1)*s1 + u(2,2)*s4 + u(2,3)*s6
            us22 = u(2,1)*s4 + u(2,2)*s2 + u(2,3)*s5
            us23 = u(2,1)*s6 + u(2,2)*s5 + u(2,3)*s3
            us31 = u(3,1)*s1 + u(3,2)*s4 + u(3,3)*s6
            us32 = u(3,1)*s4 + u(3,2)*s2 + u(3,3)*s5
            us33 = u(3,1)*s6 + u(3,2)*s5 + u(3,3)*s3
            sig(1) = 1./detU*(us11*u(1,1)+us12*u(1,2)+us13*u(1,3))
            sig(2) = 1./detU*(us21*u(2,1)+us22*u(2,2)+us23*u(2,3))
            sig(3) = 1./detU*(us31*u(3,1)+us32*u(3,2)+us33*u(3,3))
            sig(4) = 1./detU*(us11*u(2,1)+us12*u(2,2)+us13*u(2,3))
            sig(5) = 1./detU*(us21*u(3,1)+us22*u(3,2)+us23*u(3,3))
            sig(6) = 1./detU*(us11*u(3,1)+us12*u(3,2)+us13*u(3,3))
            do j=1,6
               stressnew(i,j) = sig(j)
            enddo
         enddo
      elseif (nshr.eq.1) then
c        Hyperelastic example routine for shells corresponding to
c        MAT_002 for small strains
c        Indices
         i11 = 1
         i22 = 2
         i33 = 3
         i12 = 4
         i21 = 4
         do i=1,nblock
c           Only 4 long for shells
            do j=1,4
               sig(j) = stressold(i,j)
            enddo        
            do j=1,3
               d(j) = straininc(i,j)
            enddo
            d(4) = 2.0*straininc(i,4)
c           Secant method to find sig3(d3)=0: d3_2 = d3_1 -
c           sig3_1*(d3_1-d3_0)/(sig3_1-sig3_0)
            itmax = 100
            do j = 1,itmax
               if (j.eq.1) then
c                 Starting guess for d3
                  d(3) = 0.0
                  sig3o = 0.0
               elseif (j.eq.2) then
c                 Second starting guess for d3
                  d3n = -(c13*d(1)+c23*d(2))/c33
                  d3n = sign(max(abs(d3n),1.e-6),d3n)
                  sig3o = sig(3)
                  d3o = d(3)
                  d(3) = d3n
               elseif (j.ge.3) then               
c                 Secant update
                  if (sig(3).ne.sig3o) then
                     d3n = d(3) - sig(3)*(d(3)-d3o) /(sig(3)-sig3o)
                  endif
                  sig3o = sig(3)
                  d3o = d(3)
                  d(3) = d3n
               endif
c              Stretch
               u(1,1) = stretchnew(i,i11)
               u(2,1) = stretchnew(i,i21)
               u(1,2) = stretchnew(i,i12)
               u(2,2) = stretchnew(i,i22)
               u(3,3) = stretchnew(i,i33)
               u(1,3) = 0.
               u(2,3) = 0.
               u(3,2) = 0.
               u(3,1) = 0.
c              Update u33 = u33 + du33 = u33 + d3*u33
               u(3,3) = u(3,3)+d(3)*u(3,3)
c              Right green-st. venant strain tensor
               g1 = 0.5*(u(1,1)*u(1,1)+u(2,1)*u(2,1)+ u(3,1)*u(3,1)-1.)
               g2 = 0.5*(u(1,2)*u(1,2)+u(2,2)*u(2,2)+ u(3,2)*u(3,2)-1.)
               g3 = 0.5*(u(1,3)*u(1,3)+u(2,3)*u(2,3)+ u(3,3)*u(3,3)-1.)
               g4 = 0.5*(u(1,1)*u(1,2)+u(2,1)*u(2,2)+ u(3,1)*u(3,2))
               g5 = 0.5*(u(1,2)*u(1,3)+u(2,2)*u(2,3)+ u(3,2)*u(3,3))
               g6 = 0.5*(u(1,1)*u(1,3)+u(2,1)*u(2,3)+ u(3,1)*u(3,3))
c              Second piola-kirchhoff stress tensor
               s1 = c11*g1 + c12*g2 + c13*g3
               s2 = c21*g1 + c22*g2 + c23*g3
               s3 = c31*g1 + c32*g2 + c33*g3
               s4 = 2.*c44*g4
               s5 = 2.*c55*g5
               s6 = 2.*c66*g6
c              Jacobian
               detU = u(1,1)*(u(2,2)*u(3,3)-u(2,3)*u(3,2))-
     .              u(1,2)*(u(2,1)*u(3,3)-u(2,3)*u(3,1))+
     .              u(1,3)*(u(2,1)*u(3,2)-u(2,2)*u(3,1))
c              Cauchy stresses u*s*u^t
               us11 = u(1,1)*s1 + u(1,2)*s4 + u(1,3)*s6
               us12 = u(1,1)*s4 + u(1,2)*s2 + u(1,3)*s5
               us13 = u(1,1)*s6 + u(1,2)*s5 + u(1,3)*s3
               us21 = u(2,1)*s1 + u(2,2)*s4 + u(2,3)*s6
               us22 = u(2,1)*s4 + u(2,2)*s2 + u(2,3)*s5
               us23 = u(2,1)*s6 + u(2,2)*s5 + u(2,3)*s3
               us31 = u(3,1)*s1 + u(3,2)*s4 + u(3,3)*s6
               us32 = u(3,1)*s4 + u(3,2)*s2 + u(3,3)*s5
               us33 = u(3,1)*s6 + u(3,2)*s5 + u(3,3)*s3
               sig(1) = 1./detU*(us11*u(1,1)+us12*u(1,2)+us13*u(1,3))
               sig(2) = 1./detU*(us21*u(2,1)+us22*u(2,2)+us23*u(2,3))
               sig(3) = 1./detU*(us31*u(3,1)+us32*u(3,2)+us33*u(3,3))
               sig(4) = 1./detU*(us11*u(2,1)+us12*u(2,2)+us13*u(2,3))
c              Convergence check
               tol = 1.e-8
               if ((1.+1.e-12).eq.1.) tol = 1.e-4
               if (abs(sig(3)).le.tol*sqrt(sig(1)**2+sig(2)**2
     $              +sig(4)**2).or.abs(sig(3)-sig3o).le.tol
     $              *abs(sig3o)) goto 1
            enddo
 1          if (j.ge.itmax) then
               string = 
     $              'Thickness strain did not converge in ext_vumat41'
               call stdb_abqerr(-3,string,intv,realv,charv)
            endif
c           Stretch and deformation gradient is updated outside this routine
            straininc(i,3) = d(3)
            do j=1,4
               stressnew(i,j) = sig(j)
            enddo
         enddo
      endif
      return
      end
c     -------------------------------------------------------------------
c     UMAT-interface - EXPERIMENTAL
c     -------------------------------------------------------------------
      subroutine ext_umat(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $     ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $     ,dpred,ndi,nshr,ntens,nstatv,props,nprops,coords,drot
     $     ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt,kstep,kinc
     $     ,capa,failels,crv,nnpcrv,reject,index,mt)
c
c     ******************************************************************
c     |  Livermore Software Technology Corporation  (LSTC)             |
c     |  ------------------------------------------------------------  |
c     |  Copyright 1987-2008 Livermore Software Tech. Corp             |
c     |  All rights reserved                                           |
c     ******************************************************************
c
      use userinterface
      use user_global_variable_FE
      use user_global_variable_OPT
      use user_global_variable_GEOM
c      
      implicit none
      include 'nlqparm'
      include 'iounits.inc'
c
c     Currently this interface is called by setting parameter 7 on card
c     2 (EXT) in *MAT_USER_DEFINED_MATERIAL_MODELS to 3. Parameter 8
c     on card 2 (EPSHV) defines which history variable contains
c     effective plastic strain (for post-processing), if used.
c     
c     LMC should be set to 2 for IBULK and IG, and user material
c     parameters are set using LMCA only. IORTHO, IVECT, and IHYPER are
c     automatically set as below and cannot be changed by the user.
c
c     Keyword input:
c     *MAT_USER_DEFINED_MATERIAL_MODELS
c     $      MID        RO        MT       LMC       NHV    IORTHO     IBULK        IG
c                                            2                   1         1         2
c     $    IVECT     IFAIL    ITHERM    IHYPER      IEOS      LMCA       EXT     EPSHV
c              1                            -1                             3
c     $     AOPT      MACF        XP        YP        ZP        A1        A2        A3
c
c     $       V1        V2        V3        D1        D2        D3      BETA
c
c     $     BULK         G
c
c     $       P1        P2        P3        P4        P5        P6        P7        P8
c
c     $       P9       P10   ... etc ...
c
c
c     UMAT input parameters:
c     stran(ntens)  = mechanical strain
c     dstran(ntens) = mechanical strain increments
c     time(2)       = [step time (t-t_n), total time t]
c     dtime         = time increment t_(n+1)-t_n
c     temp          = temperature
c     dtemp         = temp increment
c     predef        = predefined field variables (NOT USED)
c     dpred         = increments of predefined field variables (NOT USED)
c     cmname        = material name
c     ndi           = no. direct stress components
c     nshr          = no. shear components
c     ntens         = no. tensorial components, ndi+nshr
c     nstatv        = no. state variables
c     props(nprops) = material parameters
c     nprops        = no. material parameters
c     coords(3)     = integration pt coord
c     drot(3,3)     = rotation increment applied to stress and strain before this routine is called
c     celent        = characteristiz element length
c     dfgrd0(3,3)   = deformation gradient at beginning of step
c     dfgrd1(3,3)   = deformation gradient at end of step
c     noel          = element number
c     npt           = integration pt nr (NOT USED)
c     layer         = layer nr (composite shells) (NOT USED)
c     kspt          = section pt nr (NOT USED)
c     kstep         = step nr (NOT USED)
c     kinc          = increment nr (NOT USED)
c
c     UMAT output parameters:
c     stress(ntens)       = (sig11,sig22,sig33,sig12,sig13,sig23) 
c     statev(nstatev)     = history variables
c     ddsdde(ntens,ntens) = stiffness matrix (variation of stress wrt strain))
c     sse                 = specific elastic strain energy (NOT USED)
c     spd                 = plastic dissipation (NOT USED)
c     scd                 = creep dissipation (NOT USED)
c     rpl                 = volumetric heat generation/time (NOT USED)
c     ddsddt              = variation of stress wrt temp (NOT USED)
c     drplde              = variation of rpl wrt strain (NOT USED)
c     drpldt              = variation of rpl wrt temp (NOT USED)
c     pnewdt              = new timestep fraction (NOT USED)
c
c     Additional LS-DYNA parameters:
c     capa        = transverse shear correction factor
c     crv, nnpcrv = curve data 
c     failels     = flag for failure of elements
c     reject      = reject implicit iterate
c     index       = element index
c
c     UMAT parameters
      integer ndi,nshr,ntens,nstatv,nprops,noel,npt,kspt,kstep,kinc
      real stress(ntens),statev(nstatv), ddsdde(ntens,ntens),sse ,spd
     $     ,scd,rpl,ddsddt(ntens),drplde(ntens),drpldt, stran(ntens)
     $     ,dstran(ntens),time(2),dtime,temp,dtemp,predef(*),dpred(*),
     $     props(nprops) ,coords(3),drot(3,3),pnewdt,celent,dfgrd0(3,3)
     $     ,dfgrd1(3,3),layer
      character*80 cmname
c
c     Additional LS-DYNA parameters you may use
      real crv(lq1,2),capa
      integer nnpcrv,index,mt
      logical failels,reject
c     Initializing user message
      character*80 message
      message = 'No UMAT subroutine implemented!'
c     Material name string
      write(cmname,'(A3,I2)') 'MAT',mt
c
c     Calling UMAT routines (41-50 available)
c
c      write(*,*) 'Checking extent umat'
      if (mt.eq.41) then
c        Set message and replace below routine call with your routine.
         message = 'Running default ext_umat41'
         call ext_umat41(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
      elseif (mt.eq.42) then
c        Set message and replace below routine call with your routine.
         message = 'Running default ext_umat42'
         call ext_umat42(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
      elseif (mt.eq.43) then
c        Set message and replace below routine call with your routine.
         message = 'Running default ext_umat43'
         call ext_umat43(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
      elseif (mt.eq.44) then
c        Set message and replace below routine call with your routine.
         message = 'Running default ext_umat44'            
         call ext_umat44(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
      elseif (mt.eq.45) then
c        Set message and replace below routine call with your routine.
         message = 'Running default ext_umat45'            
         call ext_umat45(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
      elseif (mt.eq.46) then
c        Set message and replace below routine call with your routine.
         message = 'Running default ext_umat46'            
         call ext_umat46(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
      elseif (mt.eq.47) then
c        Set message and replace below routine call with your routine.
         message = 'Running default ext_umat47'            
         call ext_umat47(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
      elseif (mt.eq.48) then
c        Set message and replace below routine call with your routine.
         message = 'Running default ext_umat48'            
         call ext_umat48(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
      elseif (mt.eq.49) then
c        Set message and replace below routine call with your routine.
         message = 'Running default ext_umat49'            
         call ext_umat49(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
      elseif (mt.eq.50) then
c        Set message and replace below routine call with your routine.
         message = 'Running default ext_umat49'            
         call ext_umat49(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
      endif
      call ext_user_message (message,mt)
      return
      end
c
      subroutine ext_umat41(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
c     ******************************************************************
c     |  Livermore Software Technology Corporation  (LSTC)             |
c     |  ------------------------------------------------------------  |
c     |  Copyright 1987-2008 Livermore Software Tech. Corp             |
c     |  All rights reserved                                           |
c     ******************************************************************
      use userinterface
      use user_global_variable_FE
      use user_global_variable_OPT
      use user_global_variable_GEOM
c      
      implicit none
      include "iounits.inc"
c     Isotropic linear elasticity hyperelastic example routine for solids/shells
c
c     Example keyword input:
c     *MAT_USER_DEFINED_MATERIAL_MODELS
c     $      MID        RO        MT       LMC       NHV    IORTHO     IBULK        IG
c              1    1.0E-6        41         2         0         0         1         2
c     $    IVECT     IFAIL    ITHERM    IHYPER      IEOS      LMCA       EXT     EPSHV
c              1         0         0         1         0         2         3         0 
c     $     AOPT      MACF        XP        YP        ZP        A1        A2        A3
c            0.0         0       0.0       0.0       0.0       0.0       0.0       0.0
c     $       V1        V2        V3        D1        D2        D3      BETA
c            0.0       0.0       0.0       0.0       0.0       0.0       0.0         0
c     $     BULK         G
c            1.1      0.51
c     $       E1        PR        E3      PR21      PR31      PR32       G12       G23
c              1       0.3
c     Abaqus parameters
      integer ndi,nshr,ntens,nstatv,nprops,noel,npt,kspt,kstep,kinc
      real stress(ntens),statev(nstatv), ddsdde(ntens,ntens),sse ,spd
     $     ,scd,rpl,ddsddt(ntens),drplde(ntens),drpldt, stran(ntens)
     $     ,dstran(ntens),time(2),dtime,temp,dtemp,predef(*),dpred(*),
     $     props(nprops) ,coords(3),drot(3,3),pnewdt,celent,dfgrd0(3,3)
     $     ,dfgrd1(3,3),layer
      character*80 cmname
c     Local variables
      real sig(6),d(6),f(3,3),u(3,3),r(3,3),tmp(6,6)
      integer itmax,j,k,l,n
      real e1,e2,e3,v21,v31,v32,g12,g23,g31,v12,v23,v13,s,c11,c12,c13
     $     ,c21,c22,c23,c31,c32,c33,c44,c55,c66,fs11,fs12,fs13,fs21,fs22
     $     ,fs23,fs31,fs32,fs33,detu,g1,g2,g3,g4,g5,g6,s1,s2,s3,s4,s5,s6
     $     ,d3n,sig3o,d3o,e,v
     $     ,us11,us12,us13,us21,us22
     $     ,us23,us31,us32,us33     
c     Parameters
      E = props(1)*PENALIZED_ELEM_DENS(noel)
      v = props(2)
c     Stiffness matrix C^SE
      s   = E/((1-2*v)*(1+v))
      c11 = (1-v)*s
      c12 = v*s
      c21 = c12
      c13 = v*s
      c31 = c13
      c22 = (1-v)*s
      c23 = v*s
      c32 = c23
      c33 = (1-v)*s
      c44 = 0.5*(1-2*v)*s
      c55 = 0.5*(1-2*v)*s
      c66 = 0.5*(1-2*v)*s
c     Hyperelastic example routine for solids corresponding to MAT_002
      f(1,1) = dfgrd1(1,1)
      f(2,1) = dfgrd1(2,1)
      f(3,1) = dfgrd1(3,1)
      f(1,2) = dfgrd1(1,2)
      f(2,2) = dfgrd1(2,2)
      f(3,2) = dfgrd1(3,2)
      f(1,3) = dfgrd1(1,3)
      f(2,3) = dfgrd1(2,3)
      f(3,3) = dfgrd1(3,3)
c     Stretch from polar decomposition F=R*U
      call ext_plrdec_s(f,r,u)
c     Right green-st. venant strain tensor E
!      g1 = 0.5*(u(1,1)*u(1,1)+u(2,1)*u(2,1)+ u(3,1)*u(3,1)-1.)
!      g2 = 0.5*(u(1,2)*u(1,2)+u(2,2)*u(2,2)+ u(3,2)*u(3,2)-1.)
!      g3 = 0.5*(u(1,3)*u(1,3)+u(2,3)*u(2,3)+ u(3,3)*u(3,3)-1.)
!      g4 = 0.5*(u(1,1)*u(1,2)+u(2,1)*u(2,2)+ u(3,1)*u(3,2))
!      g5 = 0.5*(u(1,2)*u(1,3)+u(2,2)*u(2,3)+ u(3,2)*u(3,3))
!      g6 = 0.5*(u(1,1)*u(1,3)+u(2,1)*u(2,3)+ u(3,1)*u(3,3))
c     Second piola-kirchhoff stress tensor S
!      s1 = c11*g1 + c12*g2 + c13*g3
!      s2 = c21*g1 + c22*g2 + c23*g3
!      s3 = c31*g1 + c32*g2 + c33*g3
!      s4 = 2.*c44*g4
!      s5 = 2.*c55*g5
!      s6 = 2.*c66*g6
c     Jacobian
!      detu = u(1,1)*(u(2,2)*u(3,3)-u(2,3)*u(3,2))-
!     .     u(1,2)*(u(2,1)*u(3,3)-u(2,3)*u(3,1))+
!     .     u(1,3)*(u(2,1)*u(3,2)-u(2,2)*u(3,1))
c     Cauchy stresses f*s*f^t
!      us11 = u(1,1)*s1 + u(1,2)*s4 + u(1,3)*s6
!      us12 = u(1,1)*s4 + u(1,2)*s2 + u(1,3)*s5
!      us13 = u(1,1)*s6 + u(1,2)*s5 + u(1,3)*s3
!      us21 = u(2,1)*s1 + u(2,2)*s4 + u(2,3)*s6
!      us22 = u(2,1)*s4 + u(2,2)*s2 + u(2,3)*s5
!      us23 = u(2,1)*s6 + u(2,2)*s5 + u(2,3)*s3
!      us31 = u(3,1)*s1 + u(3,2)*s4 + u(3,3)*s6
!      us32 = u(3,1)*s4 + u(3,2)*s2 + u(3,3)*s5
!      us33 = u(3,1)*s6 + u(3,2)*s5 + u(3,3)*s3
!      sig(1) = 1./detu*(us11*u(1,1)+us12*u(1,2)+us13*u(1,3))
!      sig(2) = 1./detu*(us21*u(2,1)+us22*u(2,2)+us23*u(2,3))
!      sig(3) = 1./detu*(us31*u(3,1)+us32*u(3,2)+us33*u(3,3))
!      sig(4) = 1./detu*(us11*u(2,1)+us12*u(2,2)+us13*u(2,3))
!      sig(5) = 1./detu*(us21*u(3,1)+us22*u(3,2)+us23*u(3,3))
!      sig(6) = 1./detu*(us11*u(3,1)+us12*u(3,2)+us13*u(3,3))
c     Cauchy stress by Constitutive law
      sig(1) = c11*dstran(1) + c12*dstran(2) + c13*dstran(3)
      sig(2) = c21*dstran(1) + c22*dstran(2) + c23*dstran(3)
      sig(3) = c31*dstran(1) + c32*dstran(2) + c33*dstran(3)
      sig(4) = c44*dstran(4)
      sig(5) = c55*dstran(5)
      sig(6) = c66*dstran(6)
c     Write to check strain value in umat      
c      write(*,*) '----------------------------------------------------'
c      write(*,'(I10,6f15.5)') noel, (dstran(n), n = 1,6)
c      write(*,*) f(1,1), f(1,2), f(1,3)
c      write(*,*) f(2,1), f(2,2), f(2,3)
c      write(*,*) f(3,1), f(3,2), f(3,3)      
c     Abaqus format
      do j=1,4
         stress(j) = sig(j)
      enddo
      if (nshr.eq.3) then
         stress(5) = sig(6)
         stress(6) = sig(5)
      endif      
c     Tangent stiffness C^SE = dS/dE
      do j=1,6
         do k=1,6
            tmp(j,k) = 0.
         enddo
      enddo
      tmp(1,1) = c11
      tmp(1,2) = c12
      tmp(1,3) = c13
      tmp(2,1) = c21
      tmp(2,2) = c22
      tmp(2,3) = c23
      tmp(3,1) = c31
      tmp(3,2) = c32
      tmp(3,3) = c33
      tmp(4,4) = c44
      tmp(5,5) = c55
      tmp(6,6) = c66
c     Push forward to C^sigeps = dsig/deps
      call ext_push_forward_s(tmp,u)
c     Abaqus format
      do j=1,4
         do k=1,4
            ddsdde(j,k) = tmp(j,k)
         enddo
      enddo
      if (nshr.eq.3) then
         do j=1,4
            ddsdde(j,5) = tmp(j,6)
            ddsdde(j,6) = tmp(j,5)
            ddsdde(5,j) = tmp(6,j)
            ddsdde(6,j) = tmp(5,j)
         enddo
         ddsdde(5,5) = tmp(6,6)
         ddsdde(6,6) = tmp(5,5)
         ddsdde(5,6) = tmp(6,5)
         ddsdde(6,5) = tmp(5,6)
      endif
      STATEV(1) = PENALIZED_ELEM_DENS(noel)
      return
      end


      subroutine ext_umat42(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
c     ******************************************************************
c     |  Livermore Software Technology Corporation  (LSTC)             |
c     |  ------------------------------------------------------------  |
c     |  Copyright 1987-2008 Livermore Software Tech. Corp             |
c     |  All rights reserved                                           |
c     ******************************************************************
c
      use userinterface
      use user_global_variable_FE
      use user_global_variable_OPT
      use user_global_variable_GEOM
c      
      implicit none
      include "iounits.inc"
c     Orthotropic hyperelastic example routine for solids/shells
c
c     Example keyword input:
c     *MAT_USER_DEFINED_MATERIAL_MODELS
c     $      MID        RO        MT       LMC       NHV    IORTHO     IBULK        IG
c              3    1.0E-6        42         2         0         1         1         2
c     $    IVECT     IFAIL    ITHERM    IHYPER      IEOS      LMCA       EXT     EPSHV
c              1         0         0        -1         0         9         3         0 
c     $     AOPT      MACF        XP        YP        ZP        A1        A2        A3
c            2.0       1.0       0.0       0.0       0.0       1.0       1.0       0.0
c     $       V1        V2        V3        D1        D2        D3      BETA
c            0.0       0.0       0.0      -1.0       1.0       0.0       0.0         0
c     $     BULK         G
c        7361.53      84.0
c     $       E1        E2        E3      PR21      PR31      PR32       G12       G23
c        7361.53   2788.49    1000.0      0.48      0.01      0.01   1764.07      84.0
c     $      G31        P2        P3        P4        P5        P6        P7        P8
c           84.0       0.0       0.0       0.0       0.0       0.0       0.0       0.0
c     Abaqus parameters
      integer ndi,nshr,ntens,nstatv,nprops,noel,npt,kspt,kstep,kinc
      real stress(ntens),statev(nstatv), ddsdde(ntens,ntens),sse ,spd
     $     ,scd,rpl,ddsddt(ntens),drplde(ntens),drpldt, stran(ntens)
     $     ,dstran(ntens),time(2),dtime,temp,dtemp,predef(*),dpred(*),
     $     props(nprops) ,coords(3),drot(3,3),pnewdt,celent,dfgrd0(3,3)
     $     ,dfgrd1(3,3),layer
      character*80 cmname
c     Local variables
      real sig(6),d(6),f(3,3),u(3,3),r(3,3),tmp(6,6)
      integer itmax,j,k,l
      real e1,e2,e3,v21,v31,v32,g12,g23,g31,v12,v23,v13,s,c11,c12,c13
     $     ,c21,c22,c23,c31,c32,c33,c44,c55,c66,us11,us12,us13,us21,us22
     $     ,us23,us31,us32,us33,detu,g1,g2,g3,g4,g5,g6,s1,s2,s3,s4,s5,s6
     $     ,d3n,sig3o,d3o
c     Parameters
      e1  = props(1)!*PENALIZED_ELEM_DENS(noel)
      e2  = props(2)!*PENALIZED_ELEM_DENS(noel)
      e3  = props(3)!*PENALIZED_ELEM_DENS(noel)
      v21 = props(4)
      v31 = props(5)
      v32 = props(6)
      g12 = props(7)!*PENALIZED_ELEM_DENS(noel)
      g23 = props(8)!*PENALIZED_ELEM_DENS(noel)
      g31 = props(9)!*PENALIZED_ELEM_DENS(noel)          
      v12 = v21*e1/e2
      v23 = v32*e2/e3
      v13 = v31*e1/e3
c     Stiffness matrix C^SE
      s   = (1.-v12*v21-v23*v32-v31*v13-2*v21*v32*v13)/(e1*e2*e3)
      c11 = (1. - v23*v32)/(e2*e3*s)
      c12 = (v21 + v31*v23)/(e2*e3*s)
      c21 = c12
      c13 = (v31 + v21*v32)/(e2*e3*s)
      c31 = c13
      c22 = (1. - v31*v13)/(e1*e3*s)
      c23 = (v32 + v31*v12)/(e1*e3*s)
      c32 = c23
      c33 = (1. - v12*v21)/(e1*e2*s)
      c44 = g12
      c55 = g23
      c66 = g31
c     Hyperelastic example routine for solids corresponding to MAT_002
      f(1,1) = dfgrd1(1,1)
      f(2,1) = dfgrd1(2,1)
      f(3,1) = dfgrd1(3,1)
      f(1,2) = dfgrd1(1,2)
      f(2,2) = dfgrd1(2,2)
      f(3,2) = dfgrd1(3,2)
      f(1,3) = dfgrd1(1,3)
      f(2,3) = dfgrd1(2,3)
      f(3,3) = dfgrd1(3,3)
c     Stretch from polar decomposition F=R*U
      call ext_plrdec_s(f,r,u)
c     Right green-st. venant strain tensor E
      g1 = 0.5*(u(1,1)*u(1,1)+u(2,1)*u(2,1)+ u(3,1)*u(3,1)-1.)
      g2 = 0.5*(u(1,2)*u(1,2)+u(2,2)*u(2,2)+ u(3,2)*u(3,2)-1.)
      g3 = 0.5*(u(1,3)*u(1,3)+u(2,3)*u(2,3)+ u(3,3)*u(3,3)-1.)
      g4 = 0.5*(u(1,1)*u(1,2)+u(2,1)*u(2,2)+ u(3,1)*u(3,2))
      g5 = 0.5*(u(1,2)*u(1,3)+u(2,2)*u(2,3)+ u(3,2)*u(3,3))
      g6 = 0.5*(u(1,1)*u(1,3)+u(2,1)*u(2,3)+ u(3,1)*u(3,3))
c     Second piola-kirchhoff stress tensor S
      s1 = c11*g1 + c12*g2 + c13*g3
      s2 = c21*g1 + c22*g2 + c23*g3
      s3 = c31*g1 + c32*g2 + c33*g3
      s4 = 2.*c44*g4
      s5 = 2.*c55*g5
      s6 = 2.*c66*g6
c     Jacobian
      detu = u(1,1)*(u(2,2)*u(3,3)-u(2,3)*u(3,2))-
     .     u(1,2)*(u(2,1)*u(3,3)-u(2,3)*u(3,1))+
     .     u(1,3)*(u(2,1)*u(3,2)-u(2,2)*u(3,1))
c     Cauchy stresses f*s*f^t
      us11 = u(1,1)*s1 + u(1,2)*s4 + u(1,3)*s6
      us12 = u(1,1)*s4 + u(1,2)*s2 + u(1,3)*s5
      us13 = u(1,1)*s6 + u(1,2)*s5 + u(1,3)*s3
      us21 = u(2,1)*s1 + u(2,2)*s4 + u(2,3)*s6
      us22 = u(2,1)*s4 + u(2,2)*s2 + u(2,3)*s5
      us23 = u(2,1)*s6 + u(2,2)*s5 + u(2,3)*s3
      us31 = u(3,1)*s1 + u(3,2)*s4 + u(3,3)*s6
      us32 = u(3,1)*s4 + u(3,2)*s2 + u(3,3)*s5
      us33 = u(3,1)*s6 + u(3,2)*s5 + u(3,3)*s3
      sig(1) = 1./detu*(us11*u(1,1)+us12*u(1,2)+us13*u(1,3))
      sig(2) = 1./detu*(us21*u(2,1)+us22*u(2,2)+us23*u(2,3))
      sig(3) = 1./detu*(us31*u(3,1)+us32*u(3,2)+us33*u(3,3))
      sig(4) = 1./detu*(us11*u(2,1)+us12*u(2,2)+us13*u(2,3))
      sig(5) = 1./detu*(us21*u(3,1)+us22*u(3,2)+us23*u(3,3))
      sig(6) = 1./detu*(us11*u(3,1)+us12*u(3,2)+us13*u(3,3))
c     Cauchy stress by Constitutive law
!      sig(1) = c11*dstran(1) + c12*dstran(2) + c13*dstran(3)
!      sig(2) = c21*dstran(1) + c22*dstran(2) + c23*dstran(3) 
!      sig(3) = c31*dstran(1) + c32*dstran(2) + c33*dstran(3)
!      sig(4) = c44*dstran(4)
!      sig(5) = c55*dstran(5)
!      sig(6) = c66*dstran(6)
c     Write to check strain value in umat      
c      write(*,*) 'Checking strain value'
c      write(*,*) stran(1), stran(2), stran(3)

c     Abaqus format
      do j=1,4
         stress(j) = sig(j)
      enddo
      if (nshr.eq.3) then
         stress(5) = sig(6)
         stress(6) = sig(5)
      endif      
c     Tangent stiffness C^SE = dS/dE
      do j=1,6
         do k=1,6
            tmp(j,k) = 0.
         enddo
      enddo
      tmp(1,1) = c11
      tmp(1,2) = c12
      tmp(1,3) = c13
      tmp(2,1) = c21
      tmp(2,2) = c22
      tmp(2,3) = c23
      tmp(3,1) = c31
      tmp(3,2) = c32
      tmp(3,3) = c33
      tmp(4,4) = c44
      tmp(5,5) = c55
      tmp(6,6) = c66
c     Push forward to C^sigeps = dsig/deps
      call ext_push_forward_s(tmp,u)
c     Abaqus format
      do j=1,4
         do k=1,4
            ddsdde(j,k) = tmp(j,k)
         enddo
      enddo
      if (nshr.eq.3) then
         do j=1,4
            ddsdde(j,5) = tmp(j,6)
            ddsdde(j,6) = tmp(j,5)
            ddsdde(5,j) = tmp(6,j)
            ddsdde(6,j) = tmp(5,j)
         enddo
         ddsdde(5,5) = tmp(6,6)
         ddsdde(6,6) = tmp(5,5)
         ddsdde(5,6) = tmp(6,5)
         ddsdde(6,5) = tmp(5,6)
      endif
      return
      end
c
c
      subroutine ext_umat43(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
c     ******************************************************************
c     |  Livermore Software Technology Corporation  (LSTC)             |
c     |  ------------------------------------------------------------  |
c     |  Copyright 1987-2008 Livermore Software Tech. Corp             |
c     |  All rights reserved                                           |
c     ******************************************************************
      use userinterface
      use user_global_variable_FE
      use user_global_variable_OPT
      use user_global_variable_GEOM
c      
      implicit none
      include "iounits.inc"
c     Isotropic linear elasticity hyperelastic example routine for solids/shells
c
c     Example keyword input:
c     *MAT_USER_DEFINED_MATERIAL_MODELS
c     $      MID        RO        MT       LMC       NHV    IORTHO     IBULK        IG
c              1    1.0E-6        41         2         0         0         1         2
c     $    IVECT     IFAIL    ITHERM    IHYPER      IEOS      LMCA       EXT     EPSHV
c              1         0         0         1         0         2         3         0 
c     $     AOPT      MACF        XP        YP        ZP        A1        A2        A3
c            0.0         0       0.0       0.0       0.0       0.0       0.0       0.0
c     $       V1        V2        V3        D1        D2        D3      BETA
c            0.0       0.0       0.0       0.0       0.0       0.0       0.0         0
c     $     BULK         G
c            1.1      0.51
c     $       E1        PR        E3      PR21      PR31      PR32       G12       G23
c              1       0.3
c     Abaqus parameters
      integer ndi,nshr,ntens,nstatv,nprops,noel,npt,kspt,kstep,kinc
      real stress(ntens),statev(nstatv), ddsdde(ntens,ntens),sse ,spd
     $     ,scd,rpl,ddsddt(ntens),drplde(ntens),drpldt, stran(ntens)
     $     ,dstran(ntens),time(2),dtime,temp,dtemp,predef(*),dpred(*),
     $     props(nprops) ,coords(3),drot(3,3),pnewdt,celent,dfgrd0(3,3)
     $     ,dfgrd1(3,3),layer
      character*80 cmname
c     Local variables
      real sig(6),d(6),f(3,3),u(3,3),r(3,3),tmp(6,6)
      integer itmax,j,k,l,n
      real e1,e2,e3,v21,v31,v32,g12,g23,g31,v12,v23,v13,s,c11,c12,c13
     $     ,c21,c22,c23,c31,c32,c33,c44,c55,c66,fs11,fs12,fs13,fs21,fs22
     $     ,fs23,fs31,fs32,fs33,detu,g1,g2,g3,g4,g5,g6,s1,s2,s3,s4,s5,s6
     $     ,d3n,sig3o,d3o,e,v
     $     ,us11,us12,us13,us21,us22
     $     ,us23,us31,us32,us33
     $     ,g,b,bg23,bg43
     $     ,p,q1,q3,davg         
c     Parameters
      E = props(1)!*PENALIZED_ELEM_DENS(noel)
      v = props(2)
c
      g2 =abs(E)/(1.+v)
      g=.5*abs(E)/(1.+v)
      b=abs(E)/3./(1.-2.*v)
      bg23=b-2.*g/3.
      bg43=b+4.*g/3.      
c     Stiffness matrix C^SE
      s   = E/((1-2*v)*(1+v))
      c11 = (1-v)*s
      c12 = v*s
      c21 = c12
      c13 = v*s
      c31 = c13
      c22 = (1-v)*s
      c23 = v*s
      c32 = c23
      c33 = (1-v)*s
      c44 = 0.5*(1-2*v)*s
      c55 = 0.5*(1-2*v)*s
      c66 = 0.5*(1-2*v)*s
c     Hyperelastic example routine for solids corresponding to MAT_002
      f(1,1) = dfgrd1(1,1)
      f(2,1) = dfgrd1(2,1)
      f(3,1) = dfgrd1(3,1)
      f(1,2) = dfgrd1(1,2)
      f(2,2) = dfgrd1(2,2)
      f(3,2) = dfgrd1(3,2)
      f(1,3) = dfgrd1(1,3)
      f(2,3) = dfgrd1(2,3)
      f(3,3) = dfgrd1(3,3)
c     Stretch from polar decomposition F=R*U
      call ext_plrdec_s(f,r,u)
c     Right green-st. venant strain tensor E
!      g1 = 0.5*(u(1,1)*u(1,1)+u(2,1)*u(2,1)+ u(3,1)*u(3,1)-1.)
!      g2 = 0.5*(u(1,2)*u(1,2)+u(2,2)*u(2,2)+ u(3,2)*u(3,2)-1.)
!      g3 = 0.5*(u(1,3)*u(1,3)+u(2,3)*u(2,3)+ u(3,3)*u(3,3)-1.)
!      g4 = 0.5*(u(1,1)*u(1,2)+u(2,1)*u(2,2)+ u(3,1)*u(3,2))
!      g5 = 0.5*(u(1,2)*u(1,3)+u(2,2)*u(2,3)+ u(3,2)*u(3,3))
!      g6 = 0.5*(u(1,1)*u(1,3)+u(2,1)*u(2,3)+ u(3,1)*u(3,3))
c     Second piola-kirchhoff stress tensor S
!      s1 = c11*g1 + c12*g2 + c13*g3
!      s2 = c21*g1 + c22*g2 + c23*g3
!      s3 = c31*g1 + c32*g2 + c33*g3
!      s4 = 2.*c44*g4
!      s5 = 2.*c55*g5
!      s6 = 2.*c66*g6
c     Jacobian
!      detu = u(1,1)*(u(2,2)*u(3,3)-u(2,3)*u(3,2))-
!     .     u(1,2)*(u(2,1)*u(3,3)-u(2,3)*u(3,1))+
!     .     u(1,3)*(u(2,1)*u(3,2)-u(2,2)*u(3,1))
c     Cauchy stresses f*s*f^t
!      us11 = u(1,1)*s1 + u(1,2)*s4 + u(1,3)*s6
!      us12 = u(1,1)*s4 + u(1,2)*s2 + u(1,3)*s5
!      us13 = u(1,1)*s6 + u(1,2)*s5 + u(1,3)*s3
!      us21 = u(2,1)*s1 + u(2,2)*s4 + u(2,3)*s6
!      us22 = u(2,1)*s4 + u(2,2)*s2 + u(2,3)*s5
!      us23 = u(2,1)*s6 + u(2,2)*s5 + u(2,3)*s3
!      us31 = u(3,1)*s1 + u(3,2)*s4 + u(3,3)*s6
!      us32 = u(3,1)*s4 + u(3,2)*s2 + u(3,3)*s5
!      us33 = u(3,1)*s6 + u(3,2)*s5 + u(3,3)*s3
!      sig(1) = 1./detu*(us11*u(1,1)+us12*u(1,2)+us13*u(1,3))
!      sig(2) = 1./detu*(us21*u(2,1)+us22*u(2,2)+us23*u(2,3))
!      sig(3) = 1./detu*(us31*u(3,1)+us32*u(3,2)+us33*u(3,3))
!      sig(4) = 1./detu*(us11*u(2,1)+us12*u(2,2)+us13*u(2,3))
!      sig(5) = 1./detu*(us21*u(3,1)+us22*u(3,2)+us23*u(3,3))
!      sig(6) = 1./detu*(us11*u(3,1)+us12*u(3,2)+us13*u(3,3))
c     Cauchy stress by Constitutive law
      q1    =abs(E)*v/((1.0+v)*(1.0-2.0*v))
      q3    =1./(q1+g2)
      dstran(3)=-q1*(dstran(1)+dstran(2))*q3                      
      davg=(-dstran(1)-dstran(2)-dstran(3))/3.
      p=-davg*abs(E)/(1.-2.*v)
      sig(1)=p+g2*(dstran(1)+davg)
      sig(2)=p+g2*(dstran(2)+davg)
      sig(3)=p+g2*(dstran(3)+davg)
      sig(4)=g*dstran(4)
      sig(5)=g*dstran(5)
      sig(6)=g*dstran(6)
c     Write to check strain value in umat      
c      write(*,*) '----------------------------------------------------'
c      write(*,'(I10,6f15.5)') noel, (dstran(n), n = 1,6)
c      write(*,*) f(1,1), f(1,2), f(1,3)
c      write(*,*) f(2,1), f(2,2), f(2,3)
c      write(*,*) f(3,1), f(3,2), f(3,3)      
c     Abaqus format
      do j=1,4
         stress(j) = sig(j)
      enddo
      if (nshr.eq.3) then
         stress(5) = sig(6)
         stress(6) = sig(5)
      endif      
c     Tangent stiffness C^SE = dS/dE
      do j=1,6
         do k=1,6
            tmp(j,k) = 0.
         enddo
      enddo
      tmp(1,1) = bg43
      tmp(1,2) = bg23
      tmp(1,3) = bg23
      tmp(2,1) = bg23
      tmp(2,2) = bg43
      tmp(2,3) = bg23
      tmp(3,1) = bg23
      tmp(3,2) = bg23
      tmp(3,3) = bg43
      tmp(4,4) = g
      tmp(5,5) = g
      tmp(6,6) = g
c     Push forward to C^sigeps = dsig/deps
c      call ext_push_forward_s(tmp,u)
c     Abaqus format
      do j=1,4
         do k=1,4
            ddsdde(j,k) = tmp(j,k)
         enddo
      enddo
      if (nshr.eq.3) then
         do j=1,4
            ddsdde(j,5) = tmp(j,6)
            ddsdde(j,6) = tmp(j,5)
            ddsdde(5,j) = tmp(6,j)
            ddsdde(6,j) = tmp(5,j)
         enddo
         ddsdde(5,5) = tmp(6,6)
         ddsdde(6,6) = tmp(5,5)
         ddsdde(5,6) = tmp(6,5)
         ddsdde(6,5) = tmp(5,6)
      endif
      STATEV(1) = PENALIZED_ELEM_DENS(noel)
      return
      end
c      
      subroutine ext_umat44(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
c     ******************************************************************
c     |  Livermore Software Technology Corporation  (LSTC)             |
c     |  ------------------------------------------------------------  |
c     |  Copyright 1987-2008 Livermore Software Tech. Corp             |
c     |  All rights reserved                                           |
c     ******************************************************************
      use userinterface
      use user_global_variable_FE
      use user_global_variable_OPT
      use user_global_variable_GEOM
c      
      implicit none
      include "iounits.inc"
c     Isotropic linear elasticity hyperelastic example routine for solids/shells
c
c     Example keyword input:
c     *MAT_USER_DEFINED_MATERIAL_MODELS
c     $      MID        RO        MT       LMC       NHV    IORTHO     IBULK        IG
c              1    1.0E-6        41         2         0         0         1         2
c     $    IVECT     IFAIL    ITHERM    IHYPER      IEOS      LMCA       EXT     EPSHV
c              1         0         0         1         0         2         3         0 
c     $     AOPT      MACF        XP        YP        ZP        A1        A2        A3
c            0.0         0       0.0       0.0       0.0       0.0       0.0       0.0
c     $       V1        V2        V3        D1        D2        D3      BETA
c            0.0       0.0       0.0       0.0       0.0       0.0       0.0         0
c     $     BULK         G
c            1.1      0.51
c     $       E1        PR        E3      PR21      PR31      PR32       G12       G23
c              1       0.3
c     Abaqus parameters
      integer ndi,nshr,ntens,nstatv,nprops,noel,npt,kspt,kstep,kinc
      real stress(ntens),statev(nstatv), ddsdde(ntens,ntens),sse ,spd
     $     ,scd,rpl,ddsddt(ntens),drplde(ntens),drpldt, stran(ntens)
     $     ,dstran(ntens),time(2),dtime,temp,dtemp,predef(*),dpred(*),
     $     props(nprops) ,coords(3),drot(3,3),pnewdt,celent,dfgrd0(3,3)
     $     ,dfgrd1(3,3),layer
      character*80 cmname
c     Local variables
      real sig(6),d(6),f(3,3),u(3,3),r(3,3),tmp(6,6)
      integer itmax,j,k,l,n
      real e1,e2,e3,v21,v31,v32,g12,g23,g31,v12,v23,v13,s,c11,c12,c13
     $     ,c21,c22,c23,c31,c32,c33,c44,c55,c66,fs11,fs12,fs13,fs21,fs22
     $     ,fs23,fs31,fs32,fs33,detu,g1,g2,g3,g4,g5,g6,s1,s2,s3,s4,s5,s6
     $     ,d3n,sig3o,d3o,e,v
     $     ,us11,us12,us13,us21,us22
     $     ,us23,us31,us32,us33
     $     ,g,b,bg23,bg43       
c
      return
      end
c
      subroutine ext_umat45(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
c     ******************************************************************
c     |  Livermore Software Technology Corporation  (LSTC)             |
c     |  ------------------------------------------------------------  |
c     |  Copyright 1987-2008 Livermore Software Tech. Corp             |
c     |  All rights reserved                                           |
c     ******************************************************************
      use userinterface
      use user_global_variable_FE
      use user_global_variable_OPT
      use user_global_variable_GEOM
c      
      implicit none
      include "iounits.inc"
c     Isotropic linear elasticity hyperelastic example routine for solids/shells
c
c     Example keyword input:
c     *MAT_USER_DEFINED_MATERIAL_MODELS
c     $      MID        RO        MT       LMC       NHV    IORTHO     IBULK        IG
c              1    1.0E-6        41         2         0         0         1         2
c     $    IVECT     IFAIL    ITHERM    IHYPER      IEOS      LMCA       EXT     EPSHV
c              1         0         0         1         0         2         3         0 
c     $     AOPT      MACF        XP        YP        ZP        A1        A2        A3
c            0.0         0       0.0       0.0       0.0       0.0       0.0       0.0
c     $       V1        V2        V3        D1        D2        D3      BETA
c            0.0       0.0       0.0       0.0       0.0       0.0       0.0         0
c     $     BULK         G
c            1.1      0.51
c     $       E1        PR        E3      PR21      PR31      PR32       G12       G23
c              1       0.3
c     Abaqus parameters
      integer ndi,nshr,ntens,nstatv,nprops,noel,npt,kspt,kstep,kinc
      real stress(ntens),statev(nstatv), ddsdde(ntens,ntens),sse ,spd
     $     ,scd,rpl,ddsddt(ntens),drplde(ntens),drpldt, stran(ntens)
     $     ,dstran(ntens),time(2),dtime,temp,dtemp,predef(*),dpred(*),
     $     props(nprops) ,coords(3),drot(3,3),pnewdt,celent,dfgrd0(3,3)
     $     ,dfgrd1(3,3),layer
      character*80 cmname
c     Local variables
      real sig(6),d(6),f(3,3),u(3,3),r(3,3),tmp(6,6)
      integer itmax,j,k,l,n
      real e1,e2,e3,v21,v31,v32,g12,g23,g31,v12,v23,v13,s,c11,c12,c13
     $     ,c21,c22,c23,c31,c32,c33,c44,c55,c66,fs11,fs12,fs13,fs21,fs22
     $     ,fs23,fs31,fs32,fs33,detu,g1,g2,g3,g4,g5,g6,s1,s2,s3,s4,s5,s6
     $     ,d3n,sig3o,d3o,e,v
     $     ,us11,us12,us13,us21,us22
     $     ,us23,us31,us32,us33
     $     ,g,b,bg23,bg43       
c
      return
      end      
c
      subroutine ext_umat46(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
c     ******************************************************************
c     |  Livermore Software Technology Corporation  (LSTC)             |
c     |  ------------------------------------------------------------  |
c     |  Copyright 1987-2008 Livermore Software Tech. Corp             |
c     |  All rights reserved                                           |
c     ******************************************************************
      use userinterface
      use user_global_variable_FE
      use user_global_variable_OPT
      use user_global_variable_GEOM
c      
      implicit none
      include "iounits.inc"
c     Isotropic linear elasticity hyperelastic example routine for solids/shells
c
c     Example keyword input:
c     *MAT_USER_DEFINED_MATERIAL_MODELS
c     $      MID        RO        MT       LMC       NHV    IORTHO     IBULK        IG
c              1    1.0E-6        41         2         0         0         1         2
c     $    IVECT     IFAIL    ITHERM    IHYPER      IEOS      LMCA       EXT     EPSHV
c              1         0         0         1         0         2         3         0 
c     $     AOPT      MACF        XP        YP        ZP        A1        A2        A3
c            0.0         0       0.0       0.0       0.0       0.0       0.0       0.0
c     $       V1        V2        V3        D1        D2        D3      BETA
c            0.0       0.0       0.0       0.0       0.0       0.0       0.0         0
c     $     BULK         G
c            1.1      0.51
c     $       E1        PR        E3      PR21      PR31      PR32       G12       G23
c              1       0.3
c     Abaqus parameters
      integer ndi,nshr,ntens,nstatv,nprops,noel,npt,kspt,kstep,kinc
      real stress(ntens),statev(nstatv), ddsdde(ntens,ntens),sse ,spd
     $     ,scd,rpl,ddsddt(ntens),drplde(ntens),drpldt, stran(ntens)
     $     ,dstran(ntens),time(2),dtime,temp,dtemp,predef(*),dpred(*),
     $     props(nprops) ,coords(3),drot(3,3),pnewdt,celent,dfgrd0(3,3)
     $     ,dfgrd1(3,3),layer
      character*80 cmname
c     Local variables
      real sig(6),d(6),f(3,3),u(3,3),r(3,3),tmp(6,6)
      integer itmax,j,k,l,n
      real e1,e2,e3,v21,v31,v32,g12,g23,g31,v12,v23,v13,s,c11,c12,c13
     $     ,c21,c22,c23,c31,c32,c33,c44,c55,c66,fs11,fs12,fs13,fs21,fs22
     $     ,fs23,fs31,fs32,fs33,detu,g1,g2,g3,g4,g5,g6,s1,s2,s3,s4,s5,s6
     $     ,d3n,sig3o,d3o,e,v
     $     ,us11,us12,us13,us21,us22
     $     ,us23,us31,us32,us33
     $     ,g,b,bg23,bg43       
c
      return
      end
c
      subroutine ext_umat47(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
c     ******************************************************************
c     |  Livermore Software Technology Corporation  (LSTC)             |
c     |  ------------------------------------------------------------  |
c     |  Copyright 1987-2008 Livermore Software Tech. Corp             |
c     |  All rights reserved                                           |
c     ******************************************************************
      use userinterface
      use user_global_variable_FE
      use user_global_variable_OPT
      use user_global_variable_GEOM
c      
      implicit none
      include "iounits.inc"
c     Isotropic linear elasticity hyperelastic example routine for solids/shells
c
c     Example keyword input:
c     *MAT_USER_DEFINED_MATERIAL_MODELS
c     $      MID        RO        MT       LMC       NHV    IORTHO     IBULK        IG
c              1    1.0E-6        41         2         0         0         1         2
c     $    IVECT     IFAIL    ITHERM    IHYPER      IEOS      LMCA       EXT     EPSHV
c              1         0         0         1         0         2         3         0 
c     $     AOPT      MACF        XP        YP        ZP        A1        A2        A3
c            0.0         0       0.0       0.0       0.0       0.0       0.0       0.0
c     $       V1        V2        V3        D1        D2        D3      BETA
c            0.0       0.0       0.0       0.0       0.0       0.0       0.0         0
c     $     BULK         G
c            1.1      0.51
c     $       E1        PR        E3      PR21      PR31      PR32       G12       G23
c              1       0.3
c     Abaqus parameters
      integer ndi,nshr,ntens,nstatv,nprops,noel,npt,kspt,kstep,kinc
      real stress(ntens),statev(nstatv), ddsdde(ntens,ntens),sse ,spd
     $     ,scd,rpl,ddsddt(ntens),drplde(ntens),drpldt, stran(ntens)
     $     ,dstran(ntens),time(2),dtime,temp,dtemp,predef(*),dpred(*),
     $     props(nprops) ,coords(3),drot(3,3),pnewdt,celent,dfgrd0(3,3)
     $     ,dfgrd1(3,3),layer
      character*80 cmname
c     Local variables
      real sig(6),d(6),f(3,3),u(3,3),r(3,3),tmp(6,6)
      integer itmax,j,k,l,n
      real e1,e2,e3,v21,v31,v32,g12,g23,g31,v12,v23,v13,s,c11,c12,c13
     $     ,c21,c22,c23,c31,c32,c33,c44,c55,c66,fs11,fs12,fs13,fs21,fs22
     $     ,fs23,fs31,fs32,fs33,detu,g1,g2,g3,g4,g5,g6,s1,s2,s3,s4,s5,s6
     $     ,d3n,sig3o,d3o,e,v
     $     ,us11,us12,us13,us21,us22
     $     ,us23,us31,us32,us33
     $     ,g,b,bg23,bg43       
c
      return
      end
c
      subroutine ext_umat48(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
c     ******************************************************************
c     |  Livermore Software Technology Corporation  (LSTC)             |
c     |  ------------------------------------------------------------  |
c     |  Copyright 1987-2008 Livermore Software Tech. Corp             |
c     |  All rights reserved                                           |
c     ******************************************************************
      use userinterface
      use user_global_variable_FE
      use user_global_variable_OPT
      use user_global_variable_GEOM
c      
      implicit none
      include "iounits.inc"
c     Isotropic linear elasticity hyperelastic example routine for solids/shells
c
c     Example keyword input:
c     *MAT_USER_DEFINED_MATERIAL_MODELS
c     $      MID        RO        MT       LMC       NHV    IORTHO     IBULK        IG
c              1    1.0E-6        41         2         0         0         1         2
c     $    IVECT     IFAIL    ITHERM    IHYPER      IEOS      LMCA       EXT     EPSHV
c              1         0         0         1         0         2         3         0 
c     $     AOPT      MACF        XP        YP        ZP        A1        A2        A3
c            0.0         0       0.0       0.0       0.0       0.0       0.0       0.0
c     $       V1        V2        V3        D1        D2        D3      BETA
c            0.0       0.0       0.0       0.0       0.0       0.0       0.0         0
c     $     BULK         G
c            1.1      0.51
c     $       E1        PR        E3      PR21      PR31      PR32       G12       G23
c              1       0.3
c     Abaqus parameters
      integer ndi,nshr,ntens,nstatv,nprops,noel,npt,kspt,kstep,kinc
      real stress(ntens),statev(nstatv), ddsdde(ntens,ntens),sse ,spd
     $     ,scd,rpl,ddsddt(ntens),drplde(ntens),drpldt, stran(ntens)
     $     ,dstran(ntens),time(2),dtime,temp,dtemp,predef(*),dpred(*),
     $     props(nprops) ,coords(3),drot(3,3),pnewdt,celent,dfgrd0(3,3)
     $     ,dfgrd1(3,3),layer
      character*80 cmname
c     Local variables
      real sig(6),d(6),f(3,3),u(3,3),r(3,3),tmp(6,6)
      integer itmax,j,k,l,n
      real e1,e2,e3,v21,v31,v32,g12,g23,g31,v12,v23,v13,s,c11,c12,c13
     $     ,c21,c22,c23,c31,c32,c33,c44,c55,c66,fs11,fs12,fs13,fs21,fs22
     $     ,fs23,fs31,fs32,fs33,detu,g1,g2,g3,g4,g5,g6,s1,s2,s3,s4,s5,s6
     $     ,d3n,sig3o,d3o,e,v
     $     ,us11,us12,us13,us21,us22
     $     ,us23,us31,us32,us33
     $     ,g,b,bg23,bg43       
c
      return
      end
      subroutine ext_umat49(stress,statev,ddsdde,sse,spd,scd, rpl,ddsddt
     $        ,drplde,drpldt, stran,dstran,time,dtime,temp,dtemp,predef
     $        ,dpred,cmname, ndi,nshr,ntens,nstatv,props,nprops,coords
     $        ,drot ,pnewdt, celent,dfgrd0,dfgrd1,noel,npt,layer,kspt
     $        ,kstep,kinc)
c     ******************************************************************
c     |  Livermore Software Technology Corporation  (LSTC)             |
c     |  ------------------------------------------------------------  |
c     |  Copyright 1987-2008 Livermore Software Tech. Corp             |
c     |  All rights reserved                                           |
c     ******************************************************************
      use userinterface
      use user_global_variable_FE
      use user_global_variable_OPT
      use user_global_variable_GEOM
c      
      implicit none
      include "iounits.inc"
c     Isotropic linear elasticity hyperelastic example routine for solids/shells
c
c     Example keyword input:
c     *MAT_USER_DEFINED_MATERIAL_MODELS
c     $      MID        RO        MT       LMC       NHV    IORTHO     IBULK        IG
c              1    1.0E-6        41         2         0         0         1         2
c     $    IVECT     IFAIL    ITHERM    IHYPER      IEOS      LMCA       EXT     EPSHV
c              1         0         0         1         0         2         3         0 
c     $     AOPT      MACF        XP        YP        ZP        A1        A2        A3
c            0.0         0       0.0       0.0       0.0       0.0       0.0       0.0
c     $       V1        V2        V3        D1        D2        D3      BETA
c            0.0       0.0       0.0       0.0       0.0       0.0       0.0         0
c     $     BULK         G
c            1.1      0.51
c     $       E1        PR        E3      PR21      PR31      PR32       G12       G23
c              1       0.3
c     Abaqus parameters
      integer ndi,nshr,ntens,nstatv,nprops,noel,npt,kspt,kstep,kinc
      real stress(ntens),statev(nstatv), ddsdde(ntens,ntens),sse ,spd
     $     ,scd,rpl,ddsddt(ntens),drplde(ntens),drpldt, stran(ntens)
     $     ,dstran(ntens),time(2),dtime,temp,dtemp,predef(*),dpred(*),
     $     props(nprops) ,coords(3),drot(3,3),pnewdt,celent,dfgrd0(3,3)
     $     ,dfgrd1(3,3),layer
      character*80 cmname
c     Local variables
      real sig(6),d(6),f(3,3),u(3,3),r(3,3),tmp(6,6)
      integer itmax,j,k,l,n
      real e1,e2,e3,v21,v31,v32,g12,g23,g31,v12,v23,v13,s,c11,c12,c13
     $     ,c21,c22,c23,c31,c32,c33,c44,c55,c66,fs11,fs12,fs13,fs21,fs22
     $     ,fs23,fs31,fs32,fs33,detu,g1,g2,g3,g4,g5,g6,s1,s2,s3,s4,s5,s6
     $     ,d3n,sig3o,d3o,e,v
     $     ,us11,us12,us13,us21,us22
     $     ,us23,us31,us32,us33
     $     ,g,b,bg23,bg43       
c
      return
      end                        
c------------------------------------------------------------------
c     VUANISOHYPER_INV-interface - EXPERIMENTAL
c------------------------------------------------------------------
      subroutine ext_vuanisohyper_inv(nblock, totaltime, dt, nfiber,
     $     ninv, jelem, kintpt, klayer, ksecpt, nstatev ,nfieldv
     $     , nprops, props, tempold, tempnew, fieldold, fieldnew
     $     ,stateold ,sinvariant, zeta, udev, dudi, d2udidi, statenew,
     $     capa, failels ,crv, nnpcrv,lft,llt,mt)
c
c     ******************************************************************
c     |  Livermore Software Technology Corporation  (LSTC)             |
c     |  ------------------------------------------------------------  |
c     |  Copyright 1987-2008 Livermore Software Tech. Corp             |
c     |  All rights reserved                                           |
c     ******************************************************************
c
      implicit none
      include 'nlqparm'
      include 'iounits.inc'
c
c     Abaqus parameters
      integer nblock,nfiber,ninv,jelem,kintpt,klayer,ksecpt,nstatev
     $     ,nfieldv,nprops
      real props(nprops), tempold(nblock), fieldold(nblock,nfieldv)
     $     ,stateold(nblock,nstatev), tempnew(nblock), fieldnew(nblock
     $     ,nfieldv), statenew(nblock,nstatev), sinvariant(nblock,ninv),
     $     zeta(nblock,nfiber*(nfiber-1)/2), udev(nblock), dudi(nblock
     $     ,ninv), d2udidi(nblock,ninv*(ninv+1)/2),totaltime,dt
      character*80 cmname
c     Additional LS-DYNA parameters you may use
      real crv(lq1,2,*),capa
      integer nnpcrv(*),lft,llt,mt
      logical failels(*)
c     Initializing user message
      character*80 message
      message = 'No VUANISOHYPER_INV subroutine implemented!'
c     Material name string
      write(cmname,'(A3,I2)') 'MAT',mt
c
c     Currently this interface is called by setting parameter 7 on card
c     2 (EXT) in *MAT_USER_DEFINED_MATERIAL_MODELS to 4. Parameter 8
c     on card 2 (EPSHV) defines which history variable contains
c     effective plastic strain (for post-processing), if used.
c     
c     LMC should be set to 4 for IBULK, IG, NFIBER, FIBPNT. User
c     material parameters are set using LMCA only and position FIBPNT to
c     FIBPNT+NFIBER*3-1 after card 6 contains the NFIBER fiber vectors.
c
c     OBSERVE: Fiber directions are relative to the local material
c     direction set with AOPT.
c
c     IORTHO, IVECT, and IHYPER are automatically set as below and
c     cannot be changed by the user.
c
c     Keyword input:
c     *MAT_USER_DEFINED_MATERIAL_MODELS
c     $      MID        RO        MT       LMC       NHV    IORTHO     IBULK        IG
c                                            4                   1         1         2
c     $    IVECT     IFAIL    ITHERM    IHYPER      IEOS      LMCA       EXT     EPSHV
c              1                            -1                             4
c     $     AOPT      MACF        XP        YP        ZP        A1        A2        A3
c
c     $       V1        V2        V3        D1        D2        D3      BETA
c
c     $     BULK         G    NFIBER    FIBPNT
c
c     $       P1        P2        P3        P4        P5        P6        P7        P8
c
c     $       P9       P10   ... etc ...
c
c
c     Input parameters:
c     
c     nblock     = block size, i.e. number of elements to loop over
c     totaltime  = current time
c     dt         = step size
c     nfiber     = no. fibers (max 3)
c     ninv       = no. invariants
c     jelem      = array of element numbers
c     kintpt     = integration point number
c     klayer     = layer number (not used)
c     ksecpt     = section point number within layer (not used)
c     cmname     = material name, MATXX where XX=41-50
c     nstatev    = no. history variables
c     nfieldv    = no. field variables (not used)
c     nprops     = no. input parameters, P1, P2, ...
c     props      = input parameters, P1, P2, ...
c     tempold    = previous temperature (set to current)
c     tempnew    = current temperature
c     fieldold   = previous field values (not used)
c     fieldnew   = current field values (not used)
c     stateold   = previous history variables
c     sinvariant = invariants
c     zeta       = inner products between fibers      
c
c     Output parameters:
c
c     udev       = deviatoric part of strain energy density
c     dudi       = first derivatives of udev w.r.t invariants
c     d2udidi    = second derivatives of udev w.r.t invariants
c     statenew   = current history variables
c
c
c     Additional LS-DYNA parameters: (These should be accessed for index lft to llt
c     and not 1 to nblock.)
c
c     capa        = transverse shear correction factor
c     crv, nnpcrv = curve data 
c     failels     = flag for failure of elements
c     lft,llt     = index bounds
c
c
c     Calling user routines (MAT41-MAT50 available)
c
      if (mt.eq.41) then
c        Insert your message and routine call here
      elseif (mt.eq.42) then
c        Insert your message and routine call here
      elseif (mt.eq.43) then
c        Set message and replace below routine call with your routine.
         message = 'Running default ext_vuanisohyper_inv43'
         call ext_vuanisohyper_inv43(nblock, nfiber, ninv, jelem, kintpt
     $        ,klayer, ksecpt, cmname, nstatev, nfieldv, nprops, props
     $        ,tempold, tempnew, fieldold, fieldnew, stateold,
     $        sinvariant, zeta, udev, dudi, d2udidi, statenew)
      elseif (mt.eq.44) then
c        Insert your message and routine call here
      elseif (mt.eq.45) then
c        Insert your message and routine call here
      elseif (mt.eq.46) then
c        Insert your message and routine call here
      elseif (mt.eq.47) then
c        Insert your message and routine call here
      elseif (mt.eq.48) then
c        Insert your message and routine call here
      elseif (mt.eq.49) then
c        Insert your message and routine call here
      elseif (mt.eq.50) then
c        Insert your message and routine call here
      endif
      call ext_user_message (message,mt)
      return
      end
      subroutine ext_vuanisohyper_inv43(nblock, nfiber, ninv, jelem,
     $     kintpt, klayer, ksecpt, cmname, nstatev, nfieldv, nprops,
     $     props,tempold, tempnew, fieldold, fieldnew, stateold,
     $     sinvariant,zeta, udev, dudi, d2udidi, statenew)
c
c     ******************************************************************
c     |  Livermore Software Technology Corporation  (LSTC)             |
c     |  ------------------------------------------------------------  |
c     |  Copyright 1987-2008 Livermore Software Tech. Corp             |
c     |  All rights reserved                                           |
c     ******************************************************************
c
      implicit none
      include 'iounits.inc'
c     Abaqus parameters
      integer nblock,nfiber,ninv,jelem,kintpt,klayer,ksecpt,nstatev
     $     ,nfieldv,nprops
      real props(nprops), tempold(nblock), fieldold(nblock,nfieldv)
     $     ,stateold(nblock,nstatev), tempnew(nblock), fieldnew(nblock
     $     ,nfieldv), statenew(nblock,nstatev), sinvariant(nblock,ninv),
     $     zeta(nblock,nfiber*(nfiber-1)/2), udev(nblock), dudi(nblock
     $     ,ninv), d2udidi(nblock,ninv*(ninv+1)/2)
      character*80 cmname
c
c     Example of Neo-Hookean material corresponging to the default umat45.
c
c     Keyword example:
c     
c     *MAT_USER_DEFINED_MATERIAL_MODELS
c     $#     mid        ro        mt       lmc       nhv    iortho     ibulk        ig
c              31.00000E-6        43         4         0         1         1         2
c     $#   ivect     ifail    itherm    ihyper      ieos      lmca       EXT     EPSHV
c              1         0         0        -1         0         2         4         0
c     $#    aopt      mafc        xp        yp        zp        a1        a2        a3
c            2.0       1.0       0.0       0.0       0.0       1.0       1.0       0.0
c     $#      v1        v2        v3        d1        d2        d3      beta     ievts
c            0.0       0.0       0.0      -1.0       1.0       0.0       0.0         0
c     $#      p1        p2        p3        p4        p5        p6        p7        p8
c         61346.    2487.0         0         0
c     $#      p1        p2        p3        p4        p5        p6        p7        p8
c        7361.53      0.48
c
c     This corresponds to umat45 keyword:
c
c     *MAT_USER_DEFINED_MATERIAL_MODELS
c     $#     mid        ro        mt       lmc       nhv    iortho     ibulk        ig
c              21.00000E-6        45         4         0         1         3         4
c     $#   ivect     ifail    itherm    ihyper      ieos      lmca    unused    unused
c              0         0         0        -1         0         0
c     $#    aopt      mafc        xp        yp        zp        a1        a2        a3
c            2.0       1.0       0.0       0.0       0.0       1.0       1.0       0.0
c     $#      v1        v2        v3        d1        d2        d3      beta     ievts
c            0.0       0.0       0.0      -1.0       1.0       0.0       0.0         0
c     $#      p1        p2        p3        p4        p5        p6        p7        p8
c        7361.53      0.48    61346.    2487.0
c
      real lambda, mu, J, Ibar1
      integer i
c     Compute lame parameters
      lambda = props(1)*props(2)/((1.+props(2))*(1.-2.*props(2)))
      mu = .5*props(1)/(1.+props(2))
      do i=1,nblock
         Ibar1 = sinvariant(i,1)
         J = sinvariant(i,3)
c        Strain energy density
         udev(i) =  0.5*lambda*log(J)**2.-mu*log(J)+0.5*mu*(Ibar1*J**(2.
     $        /3.)-3.)
c        Derivatives
         dudi(i,1) = 0.5*mu*J**(2./3.)
         dudi(i,2) = 0.
         dudi(i,3) = lambda*log(J)/J-mu/J+1./3.*mu*J**(-1./3.)*Ibar1
      enddo
      return
      end
c------------------------------------------------------------------
c     UANISOHYPER_INV-interface - EXPERIMENTAL
c------------------------------------------------------------------
      subroutine ext_uanisohyper_inv(ainv,ua,zeta,nfibers,ninv,ui1 ,ui2
     $     ,ui3,temp,noel,incmpflag,ihybflag,numstatev,statev
     $     ,numfieldv,fieldv,fieldvinc,numprops,props,tt,capa,failel
     $     ,crv,nnpcrv,reject,index,mt)
c
c     ******************************************************************
c     |  Livermore Software Technology Corporation  (LSTC)             |
c     |  ------------------------------------------------------------  |
c     |  Copyright 1987-2008 Livermore Software Tech. Corp             |
c     |  All rights reserved                                           |
c     ******************************************************************
c
      implicit none
      include 'nlqparm'
      include 'iounits.inc'
c     Abaqus parameters
c     Parameters
      integer nfibers,ninv,noel,numstatev,numfieldv,numprops,incmpflag
     $     ,ihybflag
      real ainv(ninv),ua(2),zeta(nfibers*(nfibers-1)/2),
     $     ui1(ninv), ui2(ninv*(ninv+1)/2), ui3(ninv*(ninv+1)/2),
     $     statev(numstatev), fieldv(numfieldv), fieldvinc(numfieldv),
     $     props(numprops),temp
      character*80 cmname
c     Additional LS-DYNA parameters you may use
      real crv(lq1,2,*),tt,capa
      integer nnpcrv(*),index,mt
      logical failel,reject
c     Initializing user message
      character*80 message
      message = 'No UANISHYPER_INV subroutine implemented!'
c     Material name string
      write(cmname,'(A3,I2)') 'MAT',mt
c
c     Currently this interface is called by setting parameter 7 on card
c     2 (EXT) in *MAT_USER_DEFINED_MATERIAL_MODELS to 6. Parameter 8
c     on card 2 (EPSHV) defines which history variable contains
c     effective plastic strain (for post-processing), if used.
c     
c     LMC should be set to 4 for IBULK, IG, NFIBER, FIBPNT. User
c     material parameters are set using LMCA only and position FIBPNT to
c     FIBPNT+NFIBER*3-1 after card 6 contains the NFIBER fiber vectors.
c
c     OBSERVE: Fiber directions are relative to the local material
c     direction set with AOPT.
c
c     IORTHO, IVECT, and IHYPER are automatically set as below and
c     cannot be changed by the user.
c
c     Keyword input:
c     *MAT_USER_DEFINED_MATERIAL_MODELS
c     $      MID        RO        MT       LMC       NHV    IORTHO     IBULK        IG
c                                            4                   1         1         2
c     $    IVECT     IFAIL    ITHERM    IHYPER      IEOS      LMCA       EXT     EPSHV
c              1                            -1                             6
c     $     AOPT      MACF        XP        YP        ZP        A1        A2        A3
c
c     $       V1        V2        V3        D1        D2        D3      BETA
c
c     $     BULK         G    NFIBER    FIBPNT
c
c     $       P1        P2        P3        P4        P5        P6        P7        P8
c
c     $       P9       P10   ... etc ...
c
c
c     Input parameters:
c     
c     ain        = invariants
c     zeta       = inner products between fibers      
c     nfibers    = no. fibers (max 3)
c     ninv       = no. invariants
c     temp       = current temperature
c     jelem      = element number
c     cmname     = material name, MATXX where XX=41-50
c     incmpflag  = not used
c     inhybflag  = not used
c     numstatev  = no. history variables
c     statev     = history variables
c     numfieldv  = no. field variables (not used)
c     fieldv     = field values (not used)
c     fieldvinc  = field values increment (not used)
c     numprops   = no. input parameters, P1, P2, ...
c     props      = input parameters, P1, P2, ...
c
c     Output parameters:
c
c     ua         = total and deviatoric part of strain energy density
c     ui1        = first derivatives of udev w.r.t invariants
c     ui2        = second derivatives of udev w.r.t invariants
c     ui3        = derivative of ui2 w.r.t. J
c     statev     = history variables
c
c
c     Additional LS-DYNA parameters:
c
c     tt          = current time
c     capa        = transverse shear correction factor
c     crv         = curve data 
c     nnpcrv      = # of discretization points per crv()
c     failel      = flag for failure of element
c     reject      = flag to reject implicit iterate
c     index       = current element index
c
c     Calling user routines (MAT41-MAT50 available)
c
      if (mt.eq.41) then
c        Insert your message and routine call here
      elseif (mt.eq.42) then
c        Insert your message and routine call here
      elseif (mt.eq.43) then
c        Insert your message and routine call here
      elseif (mt.eq.44) then
c        Set message and replace below routine call with your routine.
         message = 'Running default ext_uanisohyper_inv44'
         call ext_uanisohyper_inv44(ainv,ua,zeta,nfibers,ninv,ui1 ,ui2
     $        ,ui3,temp,noel,cmname,incmpflag,ihybflag,numstatev,statev
     $        ,numfieldv,fieldv,fieldvinc,numprops,props)
      elseif (mt.eq.45) then
c        Insert your message and routine call here
      elseif (mt.eq.46) then
c        Insert your message and routine call here
      elseif (mt.eq.47) then
c        Insert your message and routine call here
      elseif (mt.eq.48) then
c        Insert your message and routine call here
      elseif (mt.eq.49) then
c        Insert your message and routine call here
      elseif (mt.eq.50) then
c        Insert your message and routine call here
      endif
      call ext_user_message (message,mt)
      return
      end
      subroutine  ext_uanisohyper_inv44(ainv,ua,zeta,nfibers,ninv,ui1
     $     ,ui2,ui3,temp,noel,cmname,incmpflag,ihybflag,numstatev,statev
     $     ,numfieldv,fieldv,fieldvinc,numprops,props)
c
c     ******************************************************************
c     |  Livermore Software Technology Corporation  (LSTC)             |
c     |  ------------------------------------------------------------  |
c     |  Copyright 1987-2008 Livermore Software Tech. Corp             |
c     |  All rights reserved                                           |
c     ******************************************************************
c
      implicit none
      include 'iounits.inc'
c     Abaqus parameters
c     Parameters
      integer nfibers,ninv,noel,numstatev,numfieldv,numprops,incmpflag
     $     ,ihybflag
      real ainv(ninv),ua(2),zeta(nfibers*(nfibers-1)/2),
     $     ui1(ninv), ui2(ninv*(ninv+1)/2), ui3(ninv*(ninv+1)/2),
     $     statev(numstatev), fieldv(numfieldv), fieldvinc(numfieldv),
     $     props(numprops),temp
      character*80 cmname
c
c     Example of Neo-Hookean material corresponging to the default umat45.
c
c     Keyword example:
c     
c     *MAT_USER_DEFINED_MATERIAL_MODELS
c     $#     mid        ro        mt       lmc       nhv    iortho     ibulk        ig
c              31.00000E-6        44         4         0         1         1         2
c     $#   ivect     ifail    itherm    ihyper      ieos      lmca       EXT     EPSHV
c              1         0         0        -1         0         2         6         0
c     $#    aopt      mafc        xp        yp        zp        a1        a2        a3
c            2.0       1.0       0.0       0.0       0.0       1.0       1.0       0.0
c     $#      v1        v2        v3        d1        d2        d3      beta     ievts
c            0.0       0.0       0.0      -1.0       1.0       0.0       0.0         0
c     $#      p1        p2        p3        p4        p5        p6        p7        p8
c         61346.    2487.0         0         0
c     $#      p1        p2        p3        p4        p5        p6        p7        p8
c        7361.53      0.48
c
c     This corresponds to umat45 keyword:
c
c     *MAT_USER_DEFINED_MATERIAL_MODELS
c     $#     mid        ro        mt       lmc       nhv    iortho     ibulk        ig
c              21.00000E-6        45         4         0         1         3         4
c     $#   ivect     ifail    itherm    ihyper      ieos      lmca    unused    unused
c              0         0         0        -1         0         0
c     $#    aopt      mafc        xp        yp        zp        a1        a2        a3
c            2.0       1.0       0.0       0.0       0.0       1.0       1.0       0.0
c     $#      v1        v2        v3        d1        d2        d3      beta     ievts
c            0.0       0.0       0.0      -1.0       1.0       0.0       0.0         0
c     $#      p1        p2        p3        p4        p5        p6        p7        p8
c        7361.53      0.48    61346.    2487.0
c
      real lambda, mu, J, Ibar1
c     Compute lame parameters
      lambda = props(1)*props(2)/((1.+props(2))*(1.-2.*props(2)))
      mu = .5*props(1)/(1.+props(2))
      Ibar1 = ainv(1)
      J = ainv(3)
c     Strain energy density in deviatoric terms
      ua(1) = 0.5*lambda*log(J)**2.-mu*log(J)+0.5*mu*(Ibar1*J**(2./3.)
     $     -3.)
c     Derivatives
      ui1(1) = 0.5*mu*J**(2./3.)
      ui1(2) = 0.
      ui1(3) = (lambda*log(J)-mu)/J+1./3.*mu*J**(-1./3.)*Ibar1
c     Second derivatives (u11,u12,u22,u13,u23,u33)
      ui2(4) = 1./3.*mu*J**(-1./3.)
      ui2(6) = (lambda-lambda*log(J)+mu)/J**2-1./9.*mu*J**(-4./3.)*Ibar1            
      return
      end
c------------------------------------------------------------------
c     Utility routines
c------------------------------------------------------------------
      subroutine sinv(s,sinv1,sinv2,ndi,nshr)
c     Calculate stress invariants (assume ndi=3)
c
c     s(ndi+nshr) - stress tensor
c     sinv1 - first invariant
c     sinv2 - second invariant
c     ndi   - no. direct components
c     nshr  - no. shear components
      implicit none
      include 'iounits.inc'
      integer ndi,nshr,i
      real s(*), sinv1, sinv2
      if (ndi.ne.3.and.(nshr.ne.1.or.nshr.ne.3)) then
         write(iotty,*) 'ext_sinv: only ndi=3 and nshr=1 or 3 allowed'
         call adios(2)
      endif
c     Hydrostatic stress
      sinv1 = 0.
      do i=1,3
         sinv1 = sinv1 + s(i)
      enddo
      sinv1 = sinv1/3
c     Effective stress
      sinv2 = 0.
      do i=1,3
         sinv2 = sinv2 + (s(i)-sinv1)**2
      enddo
      do i=1,nshr
         sinv2 = sinv2 + 2.*s(3+i)**2
      enddo
      sinv2 = sqrt(3/2*sinv2)
      return
      end
      subroutine sprinc(s,ps,lstr,ndi,nshr)
c     Calculate principal values (assume ndi=3)
c
c     s(ndi+nshr) - stress/strain tensor
c     ps(3) - principal values
c     lstr  - 1 for stress, 2 for strains
c     ndi   - no. direct components
c     nshr  - no. shear components
      implicit none
      integer ndi,nshr,lstr
      real s(*), ps(3)
      call ext_sprinc_internal(s,ps,lstr,ndi,nshr)
      return
      end
      subroutine vsprinc(nblock,s,eigval,ndir,nshr)
c     Calculate principal values (assume ndir=3)
c
c     nblock - no- material points
c     s(nblock,ndi+nshr) - stress/strain tensor
c     eigval(nblock,3) - principal values
c     ndir  - no. direct components
c     nshr  - no- shear components
      implicit none
      integer ndir,nshr,nblock,i
      real s(nblock,ndir+nshr), eigval(nblock,3),ps(3),ss(6)
      do i=1,nblock
         ss(1)=s(i,1) 
         ss(2)=s(i,2) 
         ss(3)=s(i,3) 
         ss(4)=s(i,4) 
         if (nshr.eq.3) then
            ss(5)=s(i,6) 
            ss(6)=s(i,5) 
         else
            ss(5)=0.
            ss(6)=0.
         endif
         call ext_sprinc_internal(ss,ps,1,ndir,nshr)
         eigval(i,1)=ps(1)
         eigval(i,2)=ps(2)
         eigval(i,3)=ps(3)
      enddo
      return
      end
      subroutine sprind(s,ps,an,lstr,ndi,nshr)
c     Calculate principal values and vectors (assume ndi=3)
c
c     s(ndi+nshr) - stress/strain tensor
c     ps(3)   - principal values
c     an(3,3) - principal vectors, row wise
c     lstr  - 1 for stress, 2 for strains
c     ndi   - no. direct components
c     nshr  - no. shear components
      implicit none
      integer ndi,nshr,lstr
      real s(*), ps(3),an(3,3)
      call ext_sprind_internal(s,ps,an,lstr,ndi,nshr)
      return
      end
      subroutine vsprind(nblock,s,eigval,eigvec,ndir,nshr)
c     Calculate principal values and vectors (assume ndir=3)
c
c     nblock - no. material points
c     s(nblock,ndi+nshr) - stress/strain tensor
c     eigval(nblock,3) - principal values
c     eigvec(nblock,3,3) - principal vectors, column wise
c     ndir  - no. direct components
c     nshr  - no. shear components
      implicit none
      integer ndir,nshr,nblock,i
      real s(nblock,ndir+nshr), eigval(nblock,3),eigvec(nblock,3,3)
     $     ,ps(3),ss(6),an(3,3)
      do i=1,nblock
         ss(1)=s(i,1) 
         ss(2)=s(i,2) 
         ss(3)=s(i,3) 
         ss(4)=s(i,4) 
         if (nshr.eq.3) then
            ss(5)=s(i,6) 
            ss(6)=s(i,5) 
         else
            ss(5)=0.
            ss(6)=0.
         endif
         call ext_sprind_internal(ss,ps,an,1,ndir,nshr)
         eigval(i,1)=ps(1)
         eigval(i,2)=ps(2)
         eigval(i,3)=ps(3)
         eigvec(i,1,1)=an(1,1)
         eigvec(i,2,1)=an(1,2)
         eigvec(i,3,1)=an(1,3)
         eigvec(i,1,2)=an(2,1)
         eigvec(i,2,2)=an(2,2)
         eigvec(i,3,2)=an(2,3)
         eigvec(i,1,3)=an(3,1)
         eigvec(i,2,3)=an(3,2)
         eigvec(i,3,3)=an(3,3)
      enddo
      return
      end
      subroutine stdb_abqerr(lop,string,intv,realv,charv)
      implicit none
      integer lop, intv(*)
      real realv(*)
      character*8 charv(*)
      character*500 string
      call xplb_abqerr(lop,string,intv,realv,charv)
      return
      end
c
c------------------------------------------------------------------
c     OLD ABAQUS VUMAT ROUTINES
c------------------------------------------------------------------
c
c     This is yet another way to include your own
c     material routines into a LS-DYNA simulation.
c
c     It is activated on the same card as standard
c     LS-DYNA USER MATERIAL routines. 
c     Use the keyword: *MAT_USER_DEFINED_MATERIAL_MODELS
c     Two new slots must be activated:
c
c     Card 2 slot 7 |  1 = activate VecUmat calls.
c                   |  0 = default (no VecUmats calls)
c                   | <0 = activate VecUmat calls and
c                   |      read in the material parameters
c                   |      from a load curve with the absolut
c                   |      value as ID. 
c                   | This option is usefull if the VecUmats
c                   | include a lot of material properties (>40).
c                   |
c                   | The load curve should be defined with the
c                   | property numbers as abscissa values and 
c                   | the property values as the ordinate.
c                   | For example:
c                   | *DEFINE_CURVE
c                   | 1
c                   | prop number 1, prop value 1
c                   | ...
c                   | prop number N, prop value N
c                   
c     Card 2 slot 8 | The state variable (in your vecumat)
c                   | containing effective plastic strain.
c
c     IVECT is automatically activated.
c     IHYPER is automatically activated and set to 1. It 
c     can be overridded if you need the deformation gradient
c     in another frame (-1).
c
c     The interface you need to use is described below.
c
c     NOTE:
c     the implementation is not as fast as the original 
c     LS-DYNA umat implementation. On the other hand
c     this interface may be more simpler to use and 
c     maintain.
c
c     The implementation can be done in two ways. Firstly,
c     inside a VecUmatXY interface, where XY is a 
c     number between 41-50. This number must be unique
c     and must be the same number given on the material 
c     card as variable MT.
c
c     Secondly by using a seperate file for your VecUmats
c     and include them into the code by the include 
c     statement. See example of this below.
c
c     If you use your own file you need to delete or
c     put comments around the corrsponding VecUmat
c     routine below. Note that each subroutine must
c     have an unique name otherwise you get compiler
c     problems.
c
c     INTERFACE:
c     The interface for the VecUmats are described below.
c     jblock     = jblock(1) is the number of elements in current block. 
c     ndir       = number of diagonal element in stress/strain tensors
c     nshr       = number of shear components in stress/srtain tensors
c     nstatev    = number of history variables
c     nfieldv    = number of field variables (not used)
c     nprops     = number of material parameters
c     lanneal    = (not used)
c     stepTime   = (not used)
c     totTime    = total time since the beginning
c     dt         = current time increment
c     cmname     = a string with the current VecUmatXY name
c     coordMp    = not used
c     charLen    = element length (not used)
c     props      = material parameters
c     density    = current density
c     Dstrain    = strain increment
c     rSpinInc   = rotation increment
c     temp0      = timeperature 
c     U0         = strain tensor at last time step
c     F0         = deformation gradient at last time step
c     field0     = field variables (not used)
c     stressVec0 = stress tensor at last time step
c     state0     = history variables at last time step
c     intEne0    = internal energy at last time step
c     inelaEn0   = inelastic energy (not used)
c     temp1      = updated temperature at current time
c     U1         = updated strain tensor at current time 
c     F1         = updated deformation gradient at current time 
c     field1     = updated field variables at current time (not used)
c     stressVec1 = updated stress tensor at current time
c     state1     = updated history variables at current time
c     intEne1    = updated internal energy at current time
c     inelaEn1   = updated inelastic energy (not used)
C     lft        = Local element id of the first element in the block
C     llt        = Local element id of the last element in the block
C     nlq        = Length of the element block
C    nnm1        = 
c     
c     Do not forget to comment the skeleton code below if
c     you activate the include statement here.
c
c#include "VecUmat41.F"
c#include "VecUmat42.F"
c#include "VecUmat43.F"
c#include "VecUmat44.F"
c#include "VecUmat45.F"
c#include "VecUmat46.F"
c#include "VecUmat47.F"
c#include "VecUmat48.F"
c#include "VecUmat49.F"
c#include "VecUmat50.F"
c
      subroutine ext_vecumat(mt,jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .    lanneal,stepTime,totTime,dt,cmname,coordMp,
     .    charLen,props,density,Dstrain,rSpinInc,temp0,
     .    U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,
     .    U1,F1,field1,stressVec1,state1,intEne1,inelaEn1,
     .    lft,llt,nlq,nnm1)
      implicit none
      integer mt,lft,llt,nlq,nnm1
      integer jblock,i
      dimension jblock(*)
      integer nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal
      real stepTime, totTime, dt
      character*80 cmname
      real props(nprops), density(jblock(1)),
     1     charLen(jblock(1)), Dstrain(jblock(1),ndir+nshr),
     2     rSpinInc(jblock(1),nshr), temp0(jblock(1)),
     3     U0(jblock(1),ndir+nshr),
     4     F0(jblock(1),ndir+nshr+nshr),
     5     field0(jblock(1),nfieldv), stressVec0(jblock(1),ndir+nshr),
     6     state0(jblock(1),nstatev), intEne0(jblock(1)),
     7     inelaEn0(jblock(1)), temp1(jblock(1)),
     8     U1(jblock(1),ndir+nshr),
     9     F1(jblock(1),ndir+nshr+nshr),
     1     field1(jblock(1),nfieldv),
     2     stressVec1(jblock(1),ndir+nshr),state1(jblock(1),nstatev),
     3     intEne1(jblock(1)),inelaEn1(jblock(1)),
     4     coordMp(jblock(1),*) 
c
      if (mt.eq.41) then
        call ext_vecumat41(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .       lanneal,stepTime,totTime,dt,cmname,coordMp,
     .       charLen,props,density,Dstrain,rSpinInc,temp0,
     .       U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,
     .       U1,F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,
     .       nlq,nnm1) 
      elseif (mt.eq.42) then
       call ext_vecumat42(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .       lanneal,stepTime,totTime,dt,cmname,coordMp,
     .       charLen,props,density,Dstrain,rSpinInc,temp0,
     .       U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,
     .       U1,F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,
     .       nlq,nnm1)
      elseif (mt.eq.43) then
       call ext_vecumat43(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .       lanneal,stepTime,totTime,dt,cmname,coordMp,
     .       charLen,props,density,Dstrain,rSpinInc,temp0,
     .       U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,
     .       U1,F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,
     .       nlq,nnm1)
      elseif (mt.eq.44) then
       call ext_vecumat44(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .       lanneal,stepTime,totTime,dt,cmname,coordMp,
     .       charLen,props,density,Dstrain,rSpinInc,temp0,
     .       U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,
     .       U1,F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,
     .       nlq,nnm1)
      elseif (mt.eq.45) then
       call ext_vecumat45(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .       lanneal,stepTime,totTime,dt,cmname,coordMp,
     .       charLen,props,density,Dstrain,rSpinInc,temp0,
     .       U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,
     .       U1,F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,
     .       nlq,nnm1)
      elseif (mt.eq.46) then
       call ext_vecumat46(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .       lanneal,stepTime,totTime,dt,cmname,coordMp,
     .       charLen,props,density,Dstrain,rSpinInc,temp0,
     .       U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,
     .       U1,F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,
     .       nlq,nnm1)
      elseif (mt.eq.47) then
       call ext_vecumat47(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .       lanneal,stepTime,totTime,dt,cmname,coordMp,
     .       charLen,props,density,Dstrain,rSpinInc,temp0,
     .       U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,
     .       U1,F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,
     .       nlq,nnm1)
      elseif (mt.eq.48) then
       call ext_vecumat48(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .       lanneal,stepTime,totTime,dt,cmname,coordMp,
     .       charLen,props,density,Dstrain,rSpinInc,temp0,
     .       U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,
     .       U1,F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,
     .       nlq,nnm1)
      elseif (mt.eq.49) then
       call ext_vecumat49(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .       lanneal,stepTime,totTime,dt,cmname,coordMp,
     .       charLen,props,density,Dstrain,rSpinInc,temp0,
     .       U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,
     .       U1,F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,
     .       nlq,nnm1)
      elseif (mt.eq.50) then
       call ext_vecumat50(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .       lanneal,stepTime,totTime,dt,cmname,coordMp,
     .       charLen,props,density,Dstrain,rSpinInc,temp0,
     .       U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,
     .       U1,F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,
     .       nlq,nnm1)
      endif
c
      return
      end
c
c     ***  E X A M P L E   V E C U M A T  ***
c     Here is an example ext_vecumat41 describing J2 plasticity
c     with kinematic hardening.
C     Elastic predictor, radial corrector algorithm.
c
      subroutine ext_vecumat41(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .     lanneal,stepTime,totTime,dt,cmname,coordMp,
     .     charLen,props,density,Dstrain,rSpinInc,temp0,
     .     U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,U1,
     .    F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,nlq,nnm1)
      implicit none
      integer lft,llt,nlq,nnm1
      integer jblock,i
      dimension jblock(*)
      integer nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal
      real stepTime, totTime, dt
      character*80 cmname
      real props(nprops), density(jblock(1)),
     1     charLen(jblock(1)), Dstrain(jblock(1),ndir+nshr),
     2     rSpinInc(jblock(1),nshr), temp0(jblock(1)),
     3     U0(jblock(1),ndir+nshr),
     4     F0(jblock(1),ndir+nshr+nshr),
     5     field0(jblock(1),nfieldv), stressVec0(jblock(1),ndir+nshr),
     6     state0(jblock(1),nstatev), intEne0(jblock(1)),
     7     inelaEn0(jblock(1)), temp1(jblock(1)),
     8     U1(jblock(1),ndir+nshr),
     9     F1(jblock(1),ndir+nshr+nshr),
     1     field1(jblock(1),nfieldv),
     2     stressVec1(jblock(1),ndir+nshr),state1(jblock(1),nstatev),
     3     intEne1(jblock(1)),inelaEn1(jblock(1)),
     4     coordMp(jblock(1),*) 
c    
C     The state variables are stored as:
C     STATE(*,1) = back stress component 11
C     STATE(*,2) = back stress component 22
C     STATE(*,3) = back stress component 33
C     STATE(*,4) = back stress component 12
C     STATE(*,5) = back stress component 22
C     STATE(*,6) = back stress component 13
C     STATE(*,7) = equivalent plastic strain
C
      real e,xnu,yield,hard,twomu,thremu,sixmu,alamda,term,con1
      real trace,sig1,sig2,sig3,sig4,sig5,sig6
      real s1,s2,s3,s4,s5,s6
      real smean,ds1,ds2,ds3
      real dsmag,radius,facyld,diff,dgamma,deqps,factor
      real stressPower,equivStress,plasticWorkInc
      real zero,one,two,three,third,half,twoThirds,threeHalfs
      character*500 string
      integer intv(100)
      real realv(100)
      character*8 charv(10)
      parameter( zero = 0., one = 1., two = 2., three = 3.,
     1     third = one/three, half = .5, twoThirds = two/three,
     2     threeHalfs = 1.5 )
c
      nblock=jblock(1)
c
      e      =   props(1)
      xnu    =   props(2)
      yield  =   props(3)
      hard   =   props(4)
C     
      twomu    =  e / ( one + xnu )
      thremu   =  threeHalfs * twomu
      sixmu    =  three * twomu
      alamda   =  twomu * ( e - twomu ) / ( sixmu - two * e )
      term     =  one / ( twomu * ( one + hard/thremu ) )
      con1     =  sqrt( twoThirds )
C     
      do 100 i = 1,nblock
C     
C     Trial stress
        trace = Dstrain(i,1) + Dstrain(i,2) + Dstrain(i,3)
        sig1 = stressVec0(i,1) + alamda*trace + twomu*Dstrain(i,1)
        sig2 = stressVec0(i,2) + alamda*trace + twomu*Dstrain(i,2)
        sig3 = stressVec0(i,3) + alamda*trace + twomu*Dstrain(i,3)
        sig4 = stressVec0(i,4)                + twomu*Dstrain(i,4)
        sig5 = stressVec0(i,5)                + twomu*Dstrain(i,5)
        sig6 = stressVec0(i,6)                + twomu*Dstrain(i,6)
C
C Trial stress measured from the back stress
        s1 = sig1 - state0(i,1)
        s2 = sig2 - state0(i,2)
        s3 = sig3 - state0(i,3)
        s4 = sig4 - state0(i,4)
        s5 = sig5 - state0(i,5)
        s6 = sig6 - state0(i,6)
C
C Deviatoric part of trial stress measured from the back stress
        smean = third * ( s1 + s2 + s3 )
        ds1 = s1 - smean
        ds2 = s2 - smean
        ds3 = s3 - smean
C
C Magnitude of the deviatoric trial stress difference
        dsmag = sqrt( ds1**2 + ds2**2 + ds3**2 + 2.*(s4**2+s5**2+s6**2))
C
C Check for yield by determining the factor for plasticity,
C zero for elastic, one for yield
        radius = con1 * yield
        facyld = zero
        if( dsmag - radius .ge. zero ) facyld = one
C
C Add a protective addition factor to prevent a divide by zero
C when dsmag is zero. If dsmag is zero, we will not have exceeded
C the yield stress and facyld will be zero.
        dsmag = dsmag + ( one - facyld )
C
C Calculated increment in gamma (this explicitly includes the
C time step)
        diff   = dsmag - radius
        dgamma = facyld * term * diff
C
C Update equivalent plastic strain
        deqps = con1 * dgamma
        state1(i,7) = state0(i,7) + deqps
C
C Divide dgamma by dsmag so that the deviatoric stresses are
C explicitly converted to tensors of unit magnitude in the
C following calculations
        dgamma = dgamma / dsmag
C
C Update back stress
        factor = hard * dgamma * twoThirds
        state1(i,1) = state0(i,1) + factor * ds1
        state1(i,2) = state0(i,2) + factor * ds2
        state1(i,3) = state0(i,3) + factor * ds3
        state1(i,4) = state0(i,4) + factor * s4
        state1(i,5) = state0(i,5) + factor * s5
        state1(i,6) = state0(i,6) + factor * s6
C     
C     Update the stress
        factor   = twomu * dgamma
        stressVec1(i,1) = sig1 - factor * ds1
        stressVec1(i,2) = sig2 - factor * ds2
        stressVec1(i,3) = sig3 - factor * ds3
        stressVec1(i,4) = sig4 - factor * s4
        stressVec1(i,5) = sig5 - factor * s5
        stressVec1(i,6) = sig6 - factor * s6
C
C     Update the specific internal energy -
        stressPower = half * (
     1       ( stressVec0(i,1)+stressVec1(i,1) )*Dstrain(i,1)
     1       +     ( stressVec0(i,2)+stressVec1(i,2) )*Dstrain(i,2)
     1       +     ( stressVec0(i,3)+stressVec1(i,3) )*Dstrain(i,3)
     1       + two*( stressVec0(i,4)+stressVec1(i,4) )*Dstrain(i,4) 
     1       + two*( stressVec0(i,5)+stressVec1(i,5) )*Dstrain(i,5)
     $       + two*( stressVec0(i,6)+stressVec1(i,6) )*Dstrain(i,6) )
C     
        intEne1(i) = intEne0(i)
     1       + stressPower / density(i)
C     
C     Update the dissipated inelastic specific energy -
        smean = third * ( stressVec1(i,1) + stressVec1(i,2)
     1       + stressVec1(i,3) )
        equivStress = sqrt( threeHalfs *
     1       ( (stressVec1(i,1)-smean)**2
     1       + (stressVec1(i,2)-smean)**2
     1       + (stressVec1(i,3)-smean)**2
     1       + two * stressVec1(i,4)**2 
     $       + two * stressVec1(i,5)**2 
     $       + two * stressVec1(i,6)**2 ))
        plasticWorkInc = equivStress * deqps
        inelaEn1(i) = inelaEn0(i)
     1       + plasticWorkInc / density(i)
 100  continue
c
      return
      end
      subroutine ext_vecumat42(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .     lanneal,stepTime,totTime,dt,cmname,coordMp,
     .     charLen,props,density,Dstrain,rSpinInc,temp0,
     .     U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,U1,
     .    F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,nlq,nnm1)
c
c     V E C U M A T 4 2 
c     
      implicit none
      integer lft,llt,nlq,nnm1
      integer jblock,i
      dimension jblock(*)
      integer nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal
      real stepTime, totTime, dt
      character*80 cmname
      real props(nprops), density(nlq),
     1     charLen(nlq), Dstrain(nlq,ndir+nshr),
     2     rSpinInc(nlq,nshr), temp0(nlq),
     3     U0(nlq,ndir+nshr),
     4     F0(nlq,ndir+nshr+nshr),
     5     field0(nlq,nfieldv), stressVec0(nlq,ndir+nshr),
     6     state0(nlq,nstatev), intEne0(nlq),
     7     inelaEn0(nlq), temp1(nlq),
     8     U1(nlq,ndir+nshr),
     9     F1(nlq,ndir+nshr+nshr),
     1     field1(nlq,nfieldv),
     2     stressVec1(nlq,ndir+nshr),state1(nlq,nstatev),
     3     intEne1(nlq),inelaEn1(nlq),
     4     coordMp(nlq,*) 
c
c************************************************************************
c
c     Hyperelastic example routine for solids corresponding to MAT_002
c
c************************************************************************
c
      real e1,e2,e3,v21,v31,v32,g12,g23,g31,v12,v23,v13,s,c11,c12,c13,
     $     c21,c22,c23,c31,c32,c33,c44,c55,c66,d(6),sig(6),g1,g2,g3,g4
     $     ,g5,g6,s1,s2 ,s3,s4,s5,s6,detf,fs11,fs12,fs13,fs21,fs22,fs23
     $     ,fs31,fs32 ,fs33, F(nlq,9)
      integer j
c
      nblock=nlq
c
      E1 = props(1)
      E2 = props(2)
      E3 = props(3)
      v21 = props(4)
      v31=props(5)
      v32=props(6)
      G12 = props(7)
      G23 = props(8)
      G31 = props(9)            
c      
      v12 = v21*E1/E2
      v23 = v32*E2/E3
      v13 = v31*E1/E3
c
c     stiffness matrix 
c
      S = (1.-v12*v21-v23*v32-v31*v13-2*v21*v32*v13)/(E1*E2*E3)
c
      C11=(1. - v23*v32)/(E2*E3*S)
      C12=(v21 + v31*v23)/(E2*E3*S)
      C13=(v31 + v21*v32)/(E2*E3*S)
      C22=(1. - v31*v13)/(E1*E3*S)
      C23=(v32 + v31*v12)/(E1*E3*S)
      C33=(1. - v12*v21)/(E1*E2*S)
      C44=G12
      C55=G23
      C66=G31
c
      do i=lft,llt
c
         do j=1,6
            sig(j) = stressVec0(i,j)
         enddo        
         do j=1,3
            d(j) = Dstrain(i,j)
         enddo
         do j=4,6
            d(j) = 2.0*Dstrain(i,j)
         enddo
c
        F(i,1) = F1(i,1)
        F(i,2) = F1(i,7)
        F(i,3) = F1(i,6)
        F(i,4) = F1(i,4)
        F(i,5) = F1(i,2)
        F(i,6) = F1(i,8)
        F(i,7) = F1(i,9)
        F(i,8) = F1(i,5)
        F(i,9) = F1(i,3)
c
c       Right Green-St. Venant Strain Tensor
        G1 = 0.5*(F(i,1)*F(i,1)+F(i,2)*F(i,2)+
     .       F(i,3)*F(i,3)-1.)
        G2 = 0.5*(F(i,4)*F(i,4)+F(i,5)*F(i,5)+
     .       F(i,6)*F(i,6)-1.)
        G3 = 0.5*(F(i,7)*F(i,7)+F(i,8)*F(i,8)+
     .       F(i,9)*F(i,9)-1.)
        G4 = 0.5*(F(i,1)*F(i,4)+F(i,2)*F(i,5)+
     .       F(i,3)*F(i,6))
        G5 = 0.5*(F(i,4)*F(i,7)+F(i,5)*F(i,8)+
     .       F(i,6)*F(i,9))
        G6 = 0.5*(F(i,1)*F(i,7)+F(i,2)*F(i,8)+
     .       F(i,3)*F(i,9))
c
c       Second Piola-Kirchhoff Stress Tensor
        S1 = C11*G1 + C12*G2 + C13*G3
        S2 = C12*G1 + C22*G2 + C23*G3
        S3 = C13*G1 + C23*G2 + C33*G3
        S4 = 2.*C44*G4
        S5 = 2.*C55*G5
        S6 = 2.*C66*G6
c
c       Jacobian
        detF=F(i,1)*(F(i,5)*F(i,9)-F(i,6)*F(i,8))-
     .       F(i,2)*(F(i,4)*F(i,9)-F(i,6)*F(i,7))+
     .       F(i,3)*(F(i,4)*F(i,8)-F(i,5)*F(i,7))
c
c       Cauchy Stresses (F*S*F^T)
        FS11 = F(i,1)*S1 + F(i,4)*S4 + F(i,7)*S6
        FS12 = F(i,1)*S4 + F(i,4)*S2 + F(i,7)*S5
        FS13 = F(i,1)*S6 + F(i,4)*S5 + F(i,7)*S3
        FS21 = F(i,2)*S1 + F(i,5)*S4 + F(i,8)*S6
        FS22 = F(i,2)*S4 + F(i,5)*S2 + F(i,8)*S5
        FS23 = F(i,2)*S6 + F(i,5)*S5 + F(i,8)*S3
        FS31 = F(i,3)*S1 + F(i,6)*S4 + F(i,9)*S6
        FS32 = F(i,3)*S4 + F(i,6)*S2 + F(i,9)*S5
        FS33 = F(i,3)*S6 + F(i,6)*S5 + F(i,9)*S3
c
        sig(1) = 1./detF*(FS11*F(i,1)+FS12*F(i,4)+FS13*F(i,7))
        sig(2) = 1./detF*(FS21*F(i,2)+FS22*F(i,5)+FS23*F(i,8))
        sig(3) = 1./detF*(FS31*F(i,3)+FS32*F(i,6)+FS33*F(i,9))
        sig(4) = 1./detF*(FS11*F(i,2)+FS12*F(i,5)+FS13*F(i,8))
        sig(5) = 1./detF*(FS21*F(i,3)+FS22*F(i,6)+FS23*F(i,9))
        sig(6) = 1./detF*(FS11*F(i,3)+FS12*F(i,6)+FS13*F(i,9))
c
         do j=1,6
            stressVec1(i,j) = sig(j)
         enddo
c        
      enddo
c      
      return
      end
      subroutine ext_vecumat43(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .     lanneal,stepTime,totTime,dt,cmname,coordMp,
     .     charLen,props,density,Dstrain,rSpinInc,temp0,
     .     U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,U1,
     .    F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,nlq,nnm1)
c
c     V E C U M A T 4 3
c
      implicit none
      include 'iounits.inc'
      integer lft,llt,nlq,nnm1
      integer jblock,i
      dimension jblock(*)
      integer nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal
      real stepTime, totTime, dt
      character*80 cmname
      real props(nprops), density(nlq),
     1     charLen(nlq), Dstrain(nlq,ndir+nshr),
     2     rSpinInc(nlq,nshr), temp0(nlq),
     3     U0(nlq,ndir+nshr),
     4     F0(nlq,ndir+nshr+nshr),
     5     field0(nlq,nfieldv), stressVec0(nlq,ndir+nshr),
     6     state0(nlq,nstatev), intEne0(nlq),
     7     inelaEn0(nlq), temp1(nlq),
     8     U1(nlq,ndir+nshr),
     9     F1(nlq,ndir+nshr+nshr),
     1     field1(nlq,nfieldv),
     2     stressVec1(nlq,ndir+nshr),state1(nlq,nstatev),
     3     intEne1(nlq),inelaEn1(nlq),
     4     coordMp(nlq,*) 
c
c************************************************************************
c
c     Hyperelastic example routine for shells corresponding to MAT_002
c
c************************************************************************
c
      real e1,e2,e3,v21,v31,v32,g12,g23,g31,v12,v23,v13,s,c11,c12,c13,
     $     c21,c22,c23,c31,c32,c33,c44,c55,c66,d(6),sig(6),g1,g2,g3,g4
     $     ,g5,g6,s1,s2 ,s3,s4,s5,s6,detf,fs11,fs12,fs13,fs21,fs22,fs23
     $     ,fs31,fs32 ,fs33, F(nlq,9), d3o,sig3o,itmax,d3n,d31,d32,d33
     $     ,fdt7,fdt8,fdt9,detfi,capa
      integer j,k
      integer if11,if21,if31,if12,if22,if32,if13,if23,if33
      real f11,f21,f31,f12,f22,f32,
     1     f13,f23,f33,u11,u22,u33,u12
c
      nblock=nlq
c
      E1 = props(1)
      E2 = props(2)
      E3 = props(3)
      v21 = props(4)
      v31 = props(5)
      v32 = props(6)
      G12 = props(7)
      G23 = props(8)
      G31 = props(9)            
c      
      v12 = v21*E1/E2
      v23 = v32*E2/E3
      v13 = v31*E1/E3
c
c     stiffness matrix 
c
      S = (1.-v12*v21-v23*v32-v31*v13-2*v21*v32*v13)/(E1*E2*E3)
c
      C11=(1. - v23*v32)/(E2*E3*S)
      C12=(v21 + v31*v23)/(E2*E3*S)
      C13=(v31 + v21*v32)/(E2*E3*S)
      C22=(1. - v31*v13)/(E1*E3*S)
      C23=(v32 + v31*v12)/(E1*E3*S)
      C33=(1. - v12*v21)/(E1*E2*S)
      C44=G12
      C55=G23
      C66=G31
c
c     Indices
      if11 = 1
      if22 = 2
      if33 = 3
      if12 = 4
      if21 = 5
c
      do i=lft,llt
c
         do j=1,6
            sig(j) = stressVec0(i,j)
         enddo        
         do j=1,3
            d(j) = Dstrain(i,j)
         enddo
         do j=4,6
            d(j) = 2.0*Dstrain(i,j)
         enddo
c
c        Secant method to find sig3(d3)=0: d3_2 = d3_1 - sig3_1*(d3_1-d3_0)/(sig3_1-sig3_0)
c
         itmax = 100
         do j = 1,itmax
            if (j.eq.1) then
c              Starting guess for d3
               d(3) = 0.0
            elseif (j.eq.2) then
c              Second starting guess for d3
               d3o = d(3)
               sig3o = sig(3)
               d(3) = 0.01
            elseif (j.ge.3) then               
c              Secant update
               d3n = d(3) - sig(3)*(d(3)-d3o)/(sig(3)-sig3o)
               d3o = d(3)
               sig3o = sig(3)
               d(3) = d3n
            endif
c
c           Deformation gradient
            f11=F1(i,if11)
            f21=F1(i,if21)
            f12=F1(i,if12)
            f22=F1(i,if22)
            f33=F1(i,if33)
c            
c           Update F33
            f33=f33+d(3)*f33
c           
c           Right Green-St. Venant Strain Tensor
            g1=0.5*(f11*f11+f21*f21-1.)
            g2=0.5*(f12*f12+f22*f22-1.)
            g3=0.5*(f33*f33-1.)
            g4=0.5*(f11*f12+f21*f22)
c           
c           Second Piola-Kirchhoff Stress Tensor
            s1 = c11*g1 + c12*g2 + c13*g3
            s2 = c12*g1 + c22*g2 + c23*g3
            s3 = c13*g1 + c23*g2 + c33*g3
            s4 = 2.*c44*g4
c           Jacobian
            detf=f11*(f22*f33)-f21*(f12*f33)
c           
c           Convert to Cauchy stress (SIG = 1/J*F*S*F^-1)
            detf=f11*(f22*f33)-f21*(f12*f33) 
            detfi=1./detf
c           
            fs11=f11*s1+f12*s4
            fs12=f11*s4+f12*s2
            fs21=f21*s1+f22*s4
            fs22=f21*s4+f22*s2
            fs33=f33*s3
c           
            sig(1)=fs11*f11+fs12*f12
            sig(2)=fs21*f21+fs22*f22
            sig(3)=fs33*f33
            sig(4)=fs11*f21+fs12*f22
c           
            sig(1)=detfi*sig(1)
            sig(2)=detfi*sig(2)
            sig(3)=detfi*sig(3)
            sig(4)=detfi*sig(4)
c           
c           Convergence check
            if (j.ge.3) then               
               if (abs(sig(3)).le.1.0e-9)
     $              goto 1
            endif
         enddo
 1       continue
c        
c        Set last row of deformation gradient
         F1(i,if33)=f33
c
c        Hypoelastic update of transverse shear
         capa = 1.0
         sig(5)=sig(5)+capa*C55*d(5)
         sig(6)=sig(6)+capa*C66*d(6)
         if (j.ge.itmax) then
            write(iotty,*) 'Secant method did not converge'
            call adios(2)
         endif
         Dstrain(i,3) = d(3)
         do j=1,6
            stressVec1(i,j) = sig(j)
         enddo
c        
      enddo
c     
      return
      end
      subroutine ext_vecumat44(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .     lanneal,stepTime,totTime,dt,cmname,coordMp,
     .     charLen,props,density,Dstrain,rSpinInc,temp0,
     .     U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,U1,
     .    F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,nlq,nnm1)
c
c     V E C U M A T 4 4
c
      implicit none
      integer lft,llt,nlq,nnm1
      integer jblock,i
      dimension jblock(*)
      integer nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal
      real stepTime, totTime, dt
      character*80 cmname
      real props(nprops), density(jblock(1)),
     1     charLen(jblock(1)), Dstrain(jblock(1),ndir+nshr),
     2     rSpinInc(jblock(1),nshr), temp0(jblock(1)),
     3     U0(jblock(1),ndir+nshr),
     4     F0(jblock(1),ndir+nshr+nshr),
     5     field0(jblock(1),nfieldv), stressVec0(jblock(1),ndir+nshr),
     6     state0(jblock(1),nstatev), intEne0(jblock(1)),
     7     inelaEn0(jblock(1)), temp1(jblock(1)),
     8     U1(jblock(1),ndir+nshr),
     9     F1(jblock(1),ndir+nshr+nshr),
     1     field1(jblock(1),nfieldv),
     2     stressVec1(jblock(1),ndir+nshr),state1(jblock(1),nstatev),
     3     intEne1(jblock(1)),inelaEn1(jblock(1)),
     4     coordMp(jblock(1),*) 
c
c     your code goes here
c
      return
      end
      subroutine ext_vecumat45(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .     lanneal,stepTime,totTime,dt,cmname,coordMp,
     .     charLen,props,density,Dstrain,rSpinInc,temp0,
     .     U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,U1,
     .    F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,nlq,nnm1)
c
c     V E C U M A T 4 5
c
      implicit none
      integer lft,llt,nlq,nnm1
      integer jblock,i
      dimension jblock(*)
      integer nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal
      real stepTime, totTime, dt
      character*80 cmname
      real props(nprops), density(jblock(1)),
     1     charLen(jblock(1)), Dstrain(jblock(1),ndir+nshr),
     2     rSpinInc(jblock(1),nshr), temp0(jblock(1)),
     3     U0(jblock(1),ndir+nshr),
     4     F0(jblock(1),ndir+nshr+nshr),
     5     field0(jblock(1),nfieldv), stressVec0(jblock(1),ndir+nshr),
     6     state0(jblock(1),nstatev), intEne0(jblock(1)),
     7     inelaEn0(jblock(1)), temp1(jblock(1)),
     8     U1(jblock(1),ndir+nshr),
     9     F1(jblock(1),ndir+nshr+nshr),
     1     field1(jblock(1),nfieldv),
     2     stressVec1(jblock(1),ndir+nshr),state1(jblock(1),nstatev),
     3     intEne1(jblock(1)),inelaEn1(jblock(1)),
     4     coordMp(jblock(1),*) 
c
c     your code goes here
c
      return
      end
      subroutine ext_vecumat46(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .     lanneal,stepTime,totTime,dt,cmname,coordMp,
     .     charLen,props,density,Dstrain,rSpinInc,temp0,
     .     U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,U1,
     .    F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,nlq,nnm1)
c
c     V E C U M A T 4 6
c     
      implicit none
      integer lft,llt,nlq,nnm1
      integer jblock,i
      dimension jblock(*)
      integer nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal
      real stepTime, totTime, dt
      character*80 cmname
      real props(nprops), density(jblock(1)),
     1     charLen(jblock(1)), Dstrain(jblock(1),ndir+nshr),
     2     rSpinInc(jblock(1),nshr), temp0(jblock(1)),
     3     U0(jblock(1),ndir+nshr),
     4     F0(jblock(1),ndir+nshr+nshr),
     5     field0(jblock(1),nfieldv), stressVec0(jblock(1),ndir+nshr),
     6     state0(jblock(1),nstatev), intEne0(jblock(1)),
     7     inelaEn0(jblock(1)), temp1(jblock(1)),
     8     U1(jblock(1),ndir+nshr),
     9     F1(jblock(1),ndir+nshr+nshr),
     1     field1(jblock(1),nfieldv),
     2     stressVec1(jblock(1),ndir+nshr),state1(jblock(1),nstatev),
     3     intEne1(jblock(1)),inelaEn1(jblock(1)),
     4     coordMp(jblock(1),*) 
c
c     your code goes here
c
      return
      end
      subroutine ext_vecumat47(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .     lanneal,stepTime,totTime,dt,cmname,coordMp,
     .     charLen,props,density,Dstrain,rSpinInc,temp0,
     .     U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,U1,
     .    F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,nlq,nnm1)
c
c     V E C U M A T 4 7
c
      implicit none
      integer lft,llt,nlq,nnm1
      integer jblock,i
      dimension jblock(*)
      integer nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal
      real stepTime, totTime, dt
      character*80 cmname
      real props(nprops), density(jblock(1)),
     1     charLen(jblock(1)), Dstrain(jblock(1),ndir+nshr),
     2     rSpinInc(jblock(1),nshr), temp0(jblock(1)),
     3     U0(jblock(1),ndir+nshr),
     4     F0(jblock(1),ndir+nshr+nshr),
     5     field0(jblock(1),nfieldv), stressVec0(jblock(1),ndir+nshr),
     6     state0(jblock(1),nstatev), intEne0(jblock(1)),
     7     inelaEn0(jblock(1)), temp1(jblock(1)),
     8     U1(jblock(1),ndir+nshr),
     9     F1(jblock(1),ndir+nshr+nshr),
     1     field1(jblock(1),nfieldv),
     2     stressVec1(jblock(1),ndir+nshr),state1(jblock(1),nstatev),
     3     intEne1(jblock(1)),inelaEn1(jblock(1)),
     4     coordMp(jblock(1),*) 
c
c     your code goes here
c
      return
      end
      subroutine ext_vecumat48(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .     lanneal,stepTime,totTime,dt,cmname,coordMp,
     .     charLen,props,density,Dstrain,rSpinInc,temp0,
     .     U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,U1,
     .    F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,nlq,nnm1)
c
c     V E C U M A T 4 8
c
      implicit none
      integer lft,llt,nlq,nnm1
      integer jblock,i
      dimension jblock(*)
      integer nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal
      real stepTime, totTime, dt
      character*80 cmname
      real props(nprops), density(jblock(1)),
     1     charLen(jblock(1)), Dstrain(jblock(1),ndir+nshr),
     2     rSpinInc(jblock(1),nshr), temp0(jblock(1)),
     3     U0(jblock(1),ndir+nshr),
     4     F0(jblock(1),ndir+nshr+nshr),
     5     field0(jblock(1),nfieldv), stressVec0(jblock(1),ndir+nshr),
     6     state0(jblock(1),nstatev), intEne0(jblock(1)),
     7     inelaEn0(jblock(1)), temp1(jblock(1)),
     8     U1(jblock(1),ndir+nshr),
     9     F1(jblock(1),ndir+nshr+nshr),
     1     field1(jblock(1),nfieldv),
     2     stressVec1(jblock(1),ndir+nshr),state1(jblock(1),nstatev),
     3     intEne1(jblock(1)),inelaEn1(jblock(1)),
     4     coordMp(jblock(1),*) 
c
c     your code goes here
c
      return
      end
      subroutine ext_vecumat49(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .     lanneal,stepTime,totTime,dt,cmname,coordMp,
     .     charLen,props,density,Dstrain,rSpinInc,temp0,
     .     U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,U1,
     .    F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,nlq,nnm1)
c
c     V E C U M A T 4 9
c
      implicit none
      integer lft,llt,nlq,nnm1
      integer jblock,i
      dimension jblock(*)
      integer nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal
      real stepTime, totTime, dt
      character*80 cmname
      real props(nprops), density(jblock(1)),
     1     charLen(jblock(1)), Dstrain(jblock(1),ndir+nshr),
     2     rSpinInc(jblock(1),nshr), temp0(jblock(1)),
     3     U0(jblock(1),ndir+nshr),
     4     F0(jblock(1),ndir+nshr+nshr),
     5     field0(jblock(1),nfieldv), stressVec0(jblock(1),ndir+nshr),
     6     state0(jblock(1),nstatev), intEne0(jblock(1)),
     7     inelaEn0(jblock(1)), temp1(jblock(1)),
     8     U1(jblock(1),ndir+nshr),
     9     F1(jblock(1),ndir+nshr+nshr),
     1     field1(jblock(1),nfieldv),
     2     stressVec1(jblock(1),ndir+nshr),state1(jblock(1),nstatev),
     3     intEne1(jblock(1)),inelaEn1(jblock(1)),
     4     coordMp(jblock(1),*) 
c
c     your code goes here
c
      return
      end
      subroutine ext_vecumat50(jblock,ndir,nshr,nstatev,nfieldv,nprops,
     .     lanneal,stepTime,totTime,dt,cmname,coordMp,
     .     charLen,props,density,Dstrain,rSpinInc,temp0,
     .     U0,F0,field0,stressVec0,state0,intEne0,inelaEn0,temp1,U1,
     .    F1,field1,stressVec1,state1,intEne1,inelaEn1,lft,llt,nlq,nnm1)
c
c     V E C U M A T 5 0
c
      implicit none
      integer lft,llt,nlq,nnm1
      integer jblock,i
      dimension jblock(*)
      integer nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal
      real stepTime, totTime, dt
      character*80 cmname
      real props(nprops), density(jblock(1)),
     1     charLen(jblock(1)), Dstrain(jblock(1),ndir+nshr),
     2     rSpinInc(jblock(1),nshr), temp0(jblock(1)),
     3     U0(jblock(1),ndir+nshr),
     4     F0(jblock(1),ndir+nshr+nshr),
     5     field0(jblock(1),nfieldv), stressVec0(jblock(1),ndir+nshr),
     6     state0(jblock(1),nstatev), intEne0(jblock(1)),
     7     inelaEn0(jblock(1)), temp1(jblock(1)),
     8     U1(jblock(1),ndir+nshr),
     9     F1(jblock(1),ndir+nshr+nshr),
     1     field1(jblock(1),nfieldv),
     2     stressVec1(jblock(1),ndir+nshr),state1(jblock(1),nstatev),
     3     intEne1(jblock(1)),inelaEn1(jblock(1)),
     4     coordMp(jblock(1),*) 
c
c     your code goes here
c
      return
      end
