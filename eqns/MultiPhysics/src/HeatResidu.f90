      module HeatResiduMod
      use ErrorMod
      use BlasAddonsMod
      use ElementMod
      use QuadratureMod
      use NodalInterpolationMod
      use SUPGParameterMod
      implicit none 
!======================================================================!
! TABLEAUX DE L'ESPACE DE TRAVAIL I.E. LE "WORKSPACE"                  !
!======================================================================!
      type :: HTResiduWorkspace
      private
         double precision,dimension(:),pointer       :: RESIDU  =>NULL()
         double precision,dimension(:,:),pointer     :: VRESIDU =>NULL()
         double precision,dimension(:,:),pointer     :: DVRESIDU=>NULL()
         double precision,dimension(:,:),pointer     :: ETA     =>NULL()
         double precision,dimension(:,:,:),pointer   :: GRADETA =>NULL()
         double precision,dimension(:,:,:,:),pointer :: HESETA  =>NULL()
         double precision,dimension(:), pointer      :: TAU     =>NULL()
         
         logical  :: INITIALIZED = .false.
      end type HTResiduWorkspace
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                                   :: HTDConvectionT
      private                                   :: HTDDiffusionT
      private                                   :: HTDViscDiss
      private                                   :: HTDJoule
      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HTResiduInitialize(RW,err)
      implicit none 
! ARGUMENT
      type(HTResiduWorkspace), intent(inout)    :: RW
      integer, intent(out)                      :: err
      
! VERIFICATION 
      if(RW%INITIALIZED)then 
         err = FAILURE()
         call WriteErrMessage(err,'HTResiduInitialize')
         return
      endif
      
! CORPS DE LA FONCTION 
      allocate(RW%RESIDU(MAXNBELDOF),stat=err)
      if(err==0) allocate(RW%VRESIDU(MAXNBELDOF,3),stat=err)
      if(err==0) allocate(RW%DVRESIDU(MAXNBELDOF,MAXQUAD),stat=err)
      if(err==0) allocate(RW%ETA(MAXVARDOF,MAXQUAD),stat=err)
      if(err==0) allocate(RW%GRADETA(MAXVARDOF,3,MAXQUAD),stat=err)
      if(err==0) allocate(RW%HESETA(MAXVARDOF,3,3,MAXQUAD),stat=err)
      if(err==0) allocate(RW%TAU(MAXQUAD),stat=err)
      
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'HTResiduInitialize')
         return
      endif

      RW%INITIALIZED = .true.
      err = OK()
      return 
      end subroutine HTResiduInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HTResiduFinalize(RW,err)
      implicit none 
! ARGUMENT
      type(HTResiduWorkspace), intent(inout)    :: RW
      integer, intent(out)                      :: err
      
! VERIFICATION 
      if(.not. RW%INITIALIZED)then 
         err = OK()
         return
      endif
      
! CORPS DE LA FONCTION 
      deallocate(RW%RESIDU)
      deallocate(RW%VRESIDU)
      deallocate(RW%DVRESIDU)
      deallocate(RW%ETA)
      deallocate(RW%GRADETA)
      deallocate(RW%HESETA)
      deallocate(RW%TAU)
      
      nullify(RW%RESIDU)
      nullify(RW%VRESIDU)
      nullify(RW%DVRESIDU)
      nullify(RW%ETA)
      nullify(RW%GRADETA)
      nullify(RW%HESETA)
      nullify(RW%TAU)
     
      RW%INITIALIZED = .false.
      err = OK()
      return 
      end subroutine HTResiduFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HTMassT
     &  (
     &  RW, ED, dTdt, PhiT, nbPhiT, FDrhok, HTCvk, Cj, A, nbQuad, 
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(HTResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: dTdt
      double precision, dimension(:,:), intent(in)    :: PhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:), intent(in)      :: FDrhok
      double precision, dimension(:), intent(in)      :: HTCvk
      double precision, intent(in)                    :: Cj
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)

! CONSTRUCTION dU TERME DE MASSE
      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiT) =
     &      RW%RESIDU(1:nbPhiT) +
     &      FDrhok(k)*HTCvk(k)*PhiT(n,k)*weight(k)*PhiT(1:nbPhiT,k)
         enddo 
         RW%RESIDU(1:nbPhiT)=RW%RESIDU(1:nbPhiT)*ABS(jac)*A

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
         CINDEX = TOffset + n
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      RW%RESIDU(1:nbPhiT)*Cj
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   RW%RESIDU(1:nbPhiT)*dTdt(n)
      enddo

      err = OK()
      return
      end subroutine HTMassT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HTSUPGMassT
     &  (
     &  RW, ED, dTdt, PhiT, PhiU, GradPhiT, nbPhiT, nbPhiU, FDrhok, 
     &  HTCvk, Cj, A, nbQuad, Uk, dTkdt, weight, jac, buildMat, diff, 
     &  elDim, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(HTResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: dTdt
      double precision, dimension(:,:), intent(in)    :: PhiT
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiT
      integer, intent(in)                             :: nbPhiT
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: FDrhok
      double precision, dimension(:), intent(in)      :: HTCvk
      double precision, intent(in)                    :: Cj
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: dTkdt
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:), intent(in)      :: elDim
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0
      integer                                   :: UOffset      = 0

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)
      UOffset = getElVarOffset(ED,'U1',err)

      do k = 1, nbQuad
! PREPARATION DE UGradPhiT
         RW%ETA(1:nbPhiT,k) = Uk(1,k)*GradPhiT(1:nbPhiT,1,k)
     &                   + Uk(2,k)*GradPhiT(1:nbPhiT,2,k)
     &                   + Uk(3,k)*GradPhiT(1:nbPhiT,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CONSTRUCTION dU TERME DE MASSE SUPG
      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiT) =
     &      RW%RESIDU(1:nbPhiT) +
     &      FDrhok(k)*HTCvk(k)*PhiT(n,k)*RW%ETA(1:nbPhiT,k)*
     &      RW%TAU(k)*weight(k)
         enddo 
         RW%RESIDU(1:nbPhiT)=RW%RESIDU(1:nbPhiT)*ABS(jac)*A

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
         CINDEX = TOffset + n
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      RW%RESIDU(1:nbPhiT)*Cj
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   RW%RESIDU(1:nbPhiT)*dTdt(n)
      enddo

! TERMES SUPPLEMENTAIRES POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then
! CONSTRUCTION DU TERME DE SUPGMassF
         do n = 1, nbPhiU
            do i = 1, 3
               call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))

               do k = 1, nbQuad
                  RW%RESIDU(1:nbPhiT) =
     &            RW%RESIDU(1:nbPhiT) +
     &            dTkDt(k)*(PhiU(n,k)*GradPhiT(1:nbPhiT,i,k))*
     &            RW%TAU(k)*weight(k)
               enddo 
               RW%RESIDU(1:nbPhiT) = 
     &         RW%RESIDU(1:nbPhiT)*ABS(jac)*A

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
               FINDEX = TOffset + 1
               LINDEX = TOffset + nbPhiT
               CINDEX = UOffset + n + (i-1)*nbPhiU

! AJOUT A LA MATRICE ELEMENTAIRE

               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RW%RESIDU(1:nbPhiT)
            enddo 
         enddo
      endif

      err = OK()
      return
      end subroutine HTSUPGMassT
!======================================================================!
!                                                                      !
!======================================================================!      
      subroutine HTConvectionT
     &  (
     &  RW, ED, PhiU, nbPhiU, Uk, T, PhiT, GradPhiT, nbPhiT, GradTk, 
     &  FDrhok, HTCvk, A, nbQuad, weight, jac, buildMat, diff, elMat, 
     &  elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(HTResiduWorkspace), intent(inout)            :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: T
      double precision, dimension(:,:), intent(in)    :: PhiT
      double precision, dimension(:,:,:), intent(in)  :: GradPhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:), intent(in)    :: GradTk
      double precision, dimension(:), intent(in)      :: FDrhok
      double precision, dimension(:), intent(in)      :: HTCvk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0
      
! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)

! CALCUL dU RW%RESIDU DE L'EQUATION DE TRANSPORT U*Gard(T)*PhiT
      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))

! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiT) = 
     &      RW%RESIDU(1:nbPhiT) +
     &      (Uk(1,k)*GradPhiT(n,1,k) + 
     &       Uk(2,k)*GradPhiT(n,2,k) +
     &       Uk(3,k)*GradPhiT(n,3,k)
     &      )*weight(k)*FDrhok(k)*HTCvk(k)*PhiT(1:nbPhiT,k)
         enddo
         RW%RESIDU(1:nbPhiT)=RW%RESIDU(1:nbPhiT)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT
         CINDEX = TOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiT)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiT)*T(n)
      enddo

! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
      call HTDConvectionT
     &  (
     &  RW, ED, PhiU, nbPhiU, PhiT, nbPhiT, GradTk, FDrhok, HTCvk, A, 
     &  nbQuad, weight, jac, buildMat, diff, elMat, err
     &  )

      err = OK()
      return
      end subroutine HTConvectionT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HTDConvectionT
     &  (
     &  RW, ED, PhiU, nbPhiU, PhiT, nbPhiT, GradTk, FDrhok, HTCvk, A, 
     &  nbQuad, weight, jac, buildMat, diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(HTResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: PhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:), intent(in)    :: GradTk
      double precision, dimension(:), intent(in)      :: FDrhok
      double precision, dimension(:), intent(in)      :: HTCvk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0
      integer                                   :: UOffset      = 0

! VERIFICATION 
      if((.not. buildMat) .or. (.not. diff))then 
         err = OK()
         return
      endif

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)
      UOffset = getElVarOffset(ED,'U1',err)

! CALCUL DU RW%RESIDU DE LA DERIVEE DU TERME DE CONVECTION
      FINDEX = TOffset + 1
      LINDEX = TOffset + nbPhiT

      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RW%VRESIDU(1:nbPhiT,1))
         call DZEROS(nbPhiT, RW%VRESIDU(1:nbPhiT,2))
         call DZEROS(nbPhiT, RW%VRESIDU(1:nbPhiT,3))
! INTEGRATION
         do k = 1, nbQuad
!RW%RESIDU i
            do i =1, 3
               RW%VRESIDU(1:nbPhiT,i) = 
     &         RW%VRESIDU(1:nbPhiT,i) +
     &         GradTk(i,k)*PhiU(n,k)*
     &         weight(k)*PhiT(1:nbPhiT,k)*FDrhok(k)*HTCvk(k)
            enddo
         enddo
         RW%VRESIDU(1:nbPhiT,1:3) = 
     &   RW%VRESIDU(1:nbPhiT,1:3)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + UOffset + n
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%VRESIDU(1:nbPhiT,i)
         enddo
      enddo

      err = OK()
      return
      end subroutine HTDConvectionT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HTSUPGConvectionT
     &  (
     &  RW, ED, UNI, PhiU, nbPhiU, Uk, T, PhiT, GradPhiT, nbPhiT, 
     &  GradTk, FDrhok, HTCvk, A, nbQuad, weight, jac, buildMat, 
     &  elDim, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(HTResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      type(NodalInterp), intent(in)                   :: UNI
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: T
      double precision, dimension(:,:), intent(in)    :: PhiT
      double precision, dimension(:,:,:), intent(in)  :: GradPhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:), intent(in)    :: GradTk
      double precision, dimension(:), intent(in)      :: FDrhok
      double precision, dimension(:), intent(in)      :: HTCvk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:), intent(in)      :: elDim
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0
      integer                                   :: UOffset      = 0
      double precision                          :: invdU        = 0.0d0
      double precision, dimension(3)            :: UkpdUn       = 0.0d0
      double precision, dimension(3)            :: UkmdUn       = 0.0d0
      
! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)
      UOffset = getElVarOffset(ED,'U1',err)

      do k = 1, nbQuad
! PREPARATION DE UGradPhiT
         RW%ETA(1:nbPhiT,k) = Uk(1,k)*GradPhiT(1:nbPhiT,1,k) 
     &                   + Uk(2,k)*GradPhiT(1:nbPhiT,2,k)
     &                   + Uk(3,k)*GradPhiT(1:nbPhiT,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CALCUL dU RW%RESIDU SUPG DE L'EQUATION DE TRANSPORT U*Gard(T)*PhiT
      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))

! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiT) = 
     &      RW%RESIDU(1:nbPhiT) +
     &      (Uk(1,k)*GradPhiT(n,1,k) + 
     &       Uk(2,k)*GradPhiT(n,2,k) +
     &       Uk(3,k)*GradPhiT(n,3,k)
     &      )*RW%TAU(k)*RW%ETA(1:nbPhiT,k)*weight(k)*FDrhok(k)
     &      *HTCvk(k)
         enddo
         RW%RESIDU(1:nbPhiT)=RW%RESIDU(1:nbPhiT)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT
         CINDEX = TOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiT)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiT)*T(n)
      enddo

! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then
         invdU = 1.0d0/CST_DU

         do n = 1, 3*nbPhiU
            call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))
! INTEGRATION
            do k = 1, nbQuad

               call VectShiftNI
     &         (
     &         UNI, CST_DU, Uk(1:3,k), n, k, UkpdUn, err
     &         )

               call VectShiftNI
     &         (
     &         UNI, -CST_DU, Uk(1:3,k), n, k, UkmdUn, err
     &         )

               RW%RESIDU(1:nbPhiT) = 
     &         RW%RESIDU(1:nbPhiT) +
     &         ((UkpdUn(1)*GradTk(1,k) +
     &           UkpdUn(2)*GradTk(2,k) +
     &           UkpdUn(3)*GradTk(3,k)
     &          )*
     &          (UkpdUn(1)*GradPhiT(1:nbPhiT,1,k) + 
     &           UkpdUn(2)*GradPhiT(1:nbPhiT,2,k) +
     &           UkpdUn(3)*GradPhiT(1:nbPhiT,3,k)
     &          )-
     &          (UkmdUn(1)*GradTk(1,k) +
     &           UkmdUn(2)*GradTk(2,k) +
     &           UkmdUn(3)*GradTk(3,k)
     &          )*
     &          (UkmdUn(1)*GradPhiT(1:nbPhiT,1,k) + 
     &           UkmdUn(2)*GradPhiT(1:nbPhiT,2,k) +
     &           UkmdUn(3)*GradPhiT(1:nbPhiT,3,k)
     &          ))*RW%TAU(k)*weight(k)*0.5d0*invdU*
     &             HTCvk(k)*FDrhok(k)
            enddo
            RW%RESIDU(1:nbPhiT) = 
     &      RW%RESIDU(1:nbPhiT)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = TOffset + 1
            LINDEX = TOffset + nbPhiT
            CINDEX = UOffset + n

            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiT)
         enddo 
      endif 

      err = OK()
      return
      end subroutine HTSUPGConvectionT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HTDiffusionT
     &  (
     &  RW, ED, nbPhiU, T, GradPhiT, nbPhiT, GradTk, FDrhok, HTCvk, 
     &  HTCkk, HTaTk, dHTaTk, A1, A2, nbQuad, weight, jac, buildMat, 
     &  diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(HTResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: T
      double precision, dimension(:,:,:), intent(in)  :: GradPhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:), intent(in)    :: GradTk
      double precision, dimension(:), intent(in)      :: FDrhok
      double precision, dimension(:), intent(in)      :: HTCvk
      double precision, dimension(:), intent(in)      :: HTCkk
      double precision, dimension(:), intent(in)      :: HTaTk
      double precision, dimension(:,:), intent(in)    :: dHTaTk
      double precision, intent(in)                    :: A1
      double precision, intent(in)                    :: A2
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)

! CALCUL DU RW%RESIDU DU TERME DE DISSIPATION Gard(T)*GRAD(PhiT)
      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))

! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiT) = 
     &      RW%RESIDU(1:nbPhiT) +
     &      (GradPhiT(n,1,k)*GradPhiT(1:nbPhiT,1,k) + 
     &       GradPhiT(n,2,k)*GradPhiT(1:nbPhiT,2,k) +
     &       GradPhiT(n,3,k)*GradPhiT(1:nbPhiT,3,k)
     &      )*weight(k)*(A1*HTCkk(k)+A2*FDrhok(k)*HTCvk(k)*HTaTk(k))
         enddo
         RW%RESIDU(1:nbPhiT)=RW%RESIDU(1:nbPhiT)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT
         CINDEX = TOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiT)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiT)*T(n)
      enddo

! TERME LINEAIRE, PAS DE TERME SUPPLEMENTAIRE POUR LA DERIVEE DE GATEAUX
      call HTDDiffusionT
     &  (
     &  RW, ED, nbPhiU, GradPhiT, nbPhiT, GradTk, FDrhok, HTCvk, dHTaTk, 
     &  A2, nbQuad, weight, jac, buildMat, diff, elMat, err
     &  )
      err = OK()
      return
      end subroutine HTDiffusionT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HTDDiffusionT
     &  (
     &  RW, ED, nbPhiU, GradPhiT, nbPhiT, GradTk, FDrhok, HTCvk, dHTaTk, 
     &  A2, nbQuad, weight, jac, buildMat, diff, elMat,err
     &  )
      implicit none 
! ARGUMENT(S)
      type(HTResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:), intent(in)    :: GradTk
      double precision, dimension(:), intent(in)      :: FDrhok
      double precision, dimension(:), intent(in)      :: HTCvk
      double precision, dimension(:,:), intent(in)    :: dHTaTk
      double precision, intent(in)                    :: A2
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0
      double precision                          :: norm1

! VERIFICATION
      if((.not. buildMat) .or. (.not. diff))then 
         err = OK()
         return
      endif

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)

! VERIFICATION DE dHTaTk
      norm1 = 0.0d0
      do n = 1, 3*nbPhiU
         do k = 1, nbQuad
            norm1 = norm1 + ABS(dHTaTk(n,k))
         enddo 
      enddo 

      if(norm1 == 0.0d0)then 
         err = OK()
         return
      endif 

! CALCUL DU RW%RESIDU DU TERME DE DISSIPATION Gard(T)*GRAD(PhiT)
      do n = 1, 3*nbPhiU
         call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))

! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiT) = 
     &      RW%RESIDU(1:nbPhiT) +
     &      (GradTk(1,k)*GradPhiT(1:nbPhiT,1,k) + 
     &       GradTk(2,k)*GradPhiT(1:nbPhiT,2,k) +
     &       GradTk(3,k)*GradPhiT(1:nbPhiT,3,k)
     &      )*weight(k)*A2*FDrhok(k)*HTCvk(k)*dHTaTk(n,k)
         enddo
         RW%RESIDU(1:nbPhiT)=RW%RESIDU(1:nbPhiT)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT
         CINDEX = TOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiT)
         endif
      enddo

      err = OK()
      return
      end subroutine HTDDiffusionT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HTSUPGDiffusionT
     &  (
     &  RW, ED, nbPhiU, Uk, T, GradPhiT, HesPhiT, nbPhiT, GradTk, 
     &  FDrhok, HTCvk, HTCkk, HTaTk, dHTaTk, A1, A2, nbQuad, weight, 
     &  jac, buildMat, diff, elDim, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(HTResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: T
      double precision, dimension(:,:,:), intent(in)  :: GradPhiT
      double precision, dimension(:,:,:,:), intent(in):: HesPhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:), intent(in)    :: GradTk
      double precision, dimension(:), intent(in)      :: FDrhok
      double precision, dimension(:), intent(in)      :: HTCvk
      double precision, dimension(:), intent(in)      :: HTCkk
      double precision, dimension(:), intent(in)      :: HTaTk
      double precision, dimension(:,:), intent(in)    :: dHTaTk
      double precision, intent(in)                    :: A1
      double precision, intent(in)                    :: A2
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:), intent(in)      :: elDim
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0
      integer                                   :: UOffset      = 0

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)
      UOffset = getElVarOffset(ED,'U1',err)

      do k = 1, nbQuad
! PREPARATION DE UGradPhiT
         RW%ETA(1:nbPhiT,k) = Uk(1,k)*GradPhiT(1:nbPhiT,1,k) 
     &                   + Uk(2,k)*GradPhiT(1:nbPhiT,2,k)
     &                   + Uk(3,k)*GradPhiT(1:nbPhiT,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CALCUL DU RW%RESIDU DU TERME DE DISSIPATION DivGrad(T)*GRAD(PhiT)
      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))
         
! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiT) = 
     &      RW%RESIDU(1:nbPhiT) +
     &      (HesPhiT(n,1,1,k) + 
     &       HesPhiT(n,2,2,k) + 
     &       HesPhiT(n,3,3,k))*
     &      RW%TAU(k)*RW%ETA(1:nbPhiT,k)*weight(k)*
     &      (A1*HTCkk(k)+A2*FDrhok(k)*HTCvk(k)*HTaTk(k))
         enddo
         RW%RESIDU(1:nbPhiT)=RW%RESIDU(1:nbPhiT)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT
         CINDEX = TOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiT)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiT)*T(n)
      enddo


      err = OK()
      return
      end subroutine HTSUPGDiffusionT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HTViscDiss
     &  (
     &  RW, ED, GradPhiU, nbPhiU, PhiT, nbPhiT, GammaUk, FDmuk, dFDmuk, 
     &  A, nbQuad, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(HTResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: PhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(in)      :: FDmuk
      double precision, dimension(:,:), intent(in)    :: dFDmuk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: TOffset      = 0
      double precision                          :: GammaUijGammaUij

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)

! CALCUL DU RW%RESIDU DE LA DISSIPATION VISQUEUSE
      FINDEX = TOffset + 1
      LINDEX = TOffset + nbPhiT

      call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))
      do k = 1, nbQuad
         GammaUijGammaUij = 0.0d0

         do i = 1, 3
            GammaUijGammaUij = GammaUijGammaUij 
     &                       + GammaUk(1,i,k)*GammaUk(1,i,k)
     &                       + GammaUk(2,i,k)*GammaUk(2,i,k)
     &                       + GammaUk(3,i,k)*GammaUk(3,i,k)
         enddo 
         
         RW%RESIDU(1:nbPhiT) = RW%RESIDU(1:nbPhiT) 
     &                    + 2.0d0*FDmuk(k)*GammaUijGammaUij
     &                    * PhiT(1:nbPhiT,k)*weight(k)
      enddo 
      RW%RESIDU(1:nbPhiT) = RW%RESIDU(1:nbPhiT)*ABS(jac)*A

      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) + RW%RESIDU(1:nbPhiT)

! DERIVEE DE GATEAUX
      call HTDViscDiss
     &  (
     &  RW, ED, GradPhiU, nbPhiU, PhiT, nbPhiT, GammaUk, FDmuk, dFDmuk,  
     &  A, nbQuad, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )

      err = OK()
      return
      end subroutine HTViscDiss
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HTDViscDiss
     &  (
     &  RW, ED, GradPhiU, nbPhiU, PhiT, nbPhiT, GammaUk, FDmuk, dFDmuk, 
     &  A, nbQuad, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(HTResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: PhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(in)      :: FDmuk
      double precision, dimension(:,:), intent(in)    :: dFDmuk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0
      integer                                   :: UOffset      = 0

! VERIFICATION 
      if((.not. buildMat) .or. (.not. diff))then 
         err = OK()
         return
      endif

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)
      UOffset = getElVarOffset(ED,'U1',err)

! CALCUL DU RW%RESIDU DE LA DERIVEE DU TERME DE CONVECTION
      FINDEX = TOffset + 1
      LINDEX = TOffset + nbPhiT

! EVALUATION
      RW%ETA(1,1:nbQuad)                  = 0.0d0
      RW%GRADETA(1:3*nbPhiU,1:3,1:nbQuad) = 0.0d0

! CONSTRUCTION DE GAMMAUIJ:GAMMAPHIUIJ ET DE GAMMAUIJ:GAMMAUIJ.
      do i = 1, 3
         RW%ETA(1,1:nbQuad)= RW%ETA(1,1:nbQuad)
     &                   + GammaUk(1,i,1:nbQuad)*GammaUk(1,i,1:nbQuad)
     &                   + GammaUk(2,i,1:nbQuad)*GammaUk(2,i,1:nbQuad)
     &                   + GammaUk(3,i,1:nbQuad)*GammaUk(3,i,1:nbQuad)

         do k = 1, nbQuad
            RW%GRADETA(1:nbPhiU,i,k) = 
     &      RW%GRADETA(1:nbPhiU,i,k) +
     &      GammaUk(i,1,k)*GradPhiU(1:nbPhiU,1,k) +
     &      GammaUk(i,2,k)*GradPhiU(1:nbPhiU,2,k) + 
     &      GammaUk(i,3,k)*GradPhiU(1:nbPhiU,3,k)
         enddo
      enddo

! CALCUL DU RW%RESIDU DE LA DERIVEE DE GATEAU DE LA DISSIPATION VISQUEUSE
      do n = 1,nbPhiU
         call DZEROS(nbPhiT, RW%VRESIDU(1:nbPhiT,1))
         call DZEROS(nbPhiT, RW%VRESIDU(1:nbPhiT,2))
         call DZEROS(nbPhiT, RW%VRESIDU(1:nbPhiT,3))

         do k = 1, nbQuad
            do i = 1, 3
               CINDEX = (i-1)*nbPhiU + n 
               RW%VRESIDU(1:nbPhiT,i) = 
     &         RW%VRESIDU(1:nbPhiT,i) +
     &         (2.0d0*dFDmuk(CINDEX,k)*RW%ETA(1,k) +
     &          4.0d0*FDmuk(k)*RW%GRADETA(n,i,k))  *
     &          PhiT(1:nbPhiT,k)*weight(k)
            enddo
         enddo 
         RW%VRESIDU(1:nbPhiT,1:3) = RW%VRESIDU(1:nbPhiT,1:3)*ABS(jac)*A

! AJOUT AU SYSTEME ELEMENTAIRE
         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + UOffset + n
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) - 
     &      RW%VRESIDU(1:nbPhiT,i)
         enddo
      enddo 

      err = OK()
      return
      end subroutine HTDViscDiss
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HTSUPGViscDiss
     &  (
     &  RW, ED, GradPhiU, nbPhiU, Uk, PhiT, GradPhiT, nbPhiT, GammaUk, 
     &  FDmuk, dFDmuk, A, nbQuad, weight, jac, buildMat, diff, elDim, 
     &  elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(HTResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:), intent(in)    :: PhiT
      double precision, dimension(:,:,:), intent(in)  :: GradPhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(in)      :: FDmuk
      double precision, dimension(:,:), intent(in)    :: dFDmuk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:), intent(in)      :: elDim
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: TOffset      = 0
      integer                                   :: UOffset      = 0
      double precision                          :: GammaUijGammaUij

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)
      UOffset = getElVarOffset(ED,'U1',err)

      do k = 1, nbQuad
! PREPARATION DE UGradPhiT
         RW%ETA(1:nbPhiT,k) = Uk(1,k)*GradPhiT(1:nbPhiT,1,k) 
     &                   + Uk(2,k)*GradPhiT(1:nbPhiT,2,k)
     &                   + Uk(3,k)*GradPhiT(1:nbPhiT,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CALCUL DU RW%RESIDU DE LA DISSIPATION VISQUEUSE
      FINDEX = TOffset + 1
      LINDEX = TOffset + nbPhiT

      call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))
      do k = 1, nbQuad
         GammaUijGammaUij = 0.0d0

         do i = 1, 3
            GammaUijGammaUij = GammaUijGammaUij 
     &                       + GammaUk(1,i,k)*GammaUk(1,i,k)
     &                       + GammaUk(2,i,k)*GammaUk(2,i,k)
     &                       + GammaUk(3,i,k)*GammaUk(3,i,k)
         enddo 
         
         RW%RESIDU(1:nbPhiT) = RW%RESIDU(1:nbPhiT) 
     &                    + 2.0d0*FDmuk(k)*GammaUijGammaUij
     &                    * RW%ETA(1:nbPhiT,k)*RW%TAU(k)*weight(k)
      enddo 
      RW%RESIDU(1:nbPhiT) = RW%RESIDU(1:nbPhiT)*ABS(jac)*A

      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) + RW%RESIDU(1:nbPhiT)


      err = OK()
      return
      end subroutine HTSUPGViscDiss
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HTJoule
     &  (
     &  RW, ED, PhiT, nbPhiT, CurlPsiH, nbPsiH, CurlHk, EMrhok, dEMrhok, 
     &  A, nbQuad, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(HTResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:,:), intent(in)  :: CurlPsiH
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:,:), intent(in)    :: CurlHk
      double precision, dimension(:), intent(in)      :: EMrhok
      double precision, dimension(:,:), intent(in)    :: dEMrhok
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err
      
! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: HOffset      = 0
      integer                                   :: TOffset      = 0 
      
! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)
      HOffset = getElVarOffset(ED,'H',err)
      
! CALCUL DU TERME DE L'EFFET JOULE
      RW%RESIDU(1:nbPhiT) = 0.0d0  
      
      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiT) = RW%RESIDU(1:nbPhiT)
     &   + (CurlHk(1,k)*CurlHk(1,k)
     &   +  CurlHk(2,k)*CurlHk(2,k)
     &   +  CurlHk(3,k)*CurlHk(3,k))
     &   * EMrhok(k)*weight(k)*PhiT(1:nbPhiT,k)           
      enddo
      RW%RESIDU(1:nbPhiT) = RW%RESIDU(1:nbPhiT)*ABS(jac)*A
      
      FINDEX = TOffset + 1
      LINDEX = TOffset + nbPhiT
      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) + RW%RESIDU(1:nbPhiT) 
      
!TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then  
         call HTDJoule
     &   (
     &   RW, ED, PhiT, nbPhiT, CurlPsiH, nbPsiH, CurlHk, EMrhok, 
     &   dEMrhok, A, nbQuad, weight, jac, buildMat, diff, elMat, err
     &   )
      endif 
      
      err = OK()
      return 
      end subroutine HTJoule
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HTDJoule
     &  (
     &  RW, ED, PhiT, nbPhiT, CurlPsiH, nbPsiH, CurlHk, EMrhok, dEMrhok, 
     &  A, nbQuad, weight, jac, buildMat, diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(HTResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:,:), intent(in)  :: CurlPsiH
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:,:), intent(in)    :: CurlHk
      double precision, dimension(:), intent(in)      :: EMrhok
      double precision, dimension(:,:), intent(in)    :: dEMrhok
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      integer, intent(out)                            :: err
      
! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: HOffset      = 0
      integer                                   :: TOffset      = 0 
      
! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)
      HOffset = getElVarOffset(ED,'H',err)
      
! CALCUL DU TERME DE L'EFFET JOULE
      do n = 1, nbPsiH
         RW%RESIDU(1:nbPhiT) = 0.0d0  
      
         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiT) = RW%RESIDU(1:nbPhiT)
     &      + (CurlHk(1,k)*CurlHk(1,k)
     &      +  CurlHk(2,k)*CurlHk(2,k)
     &      +  CurlHk(3,k)*CurlHk(3,k))
     &      * dEMrhok(n,k)*weight(k)*PhiT(1:nbPhiT,k) 
     &      + (CurlPsiH(n,1,k)*CurlHk(1,k)
     &      +  CurlPsiH(n,2,k)*CurlHk(2,k)
     &      +  CurlPsiH(n,3,k)*CurlHk(3,k))
     &      *  2.0d0*EMrhok(k)*weight(k)*PhiT(1:nbPhiT,k) 
         enddo
         RW%RESIDU(1:nbPhiT) = RW%RESIDU(1:nbPhiT)*ABS(jac)*A
      
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT
         CINDEX = HOffset + n
         elMat(FINDEX:LINDEX,CINDEX) = elMat(FINDEX:LINDEX,CINDEX) 
     &                               + RW%RESIDU(1:nbPhiT)  
      enddo
      
      err = OK()
      return 
      end subroutine HTDJoule  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HTSUPGJoule
     &  (
     &  RW, ED, PhiT, GradPhiT, nbPhiT, PhiU, nbPhiU, Uk, CurlPsiH, 
     &  nbPsiH, CurlHk, EMrhok, dEMrhok, A, nbQuad, weight, jac, 
     &  buildMat, diff, elDim, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(HTResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiT
      double precision, dimension(:,:,:), intent(in)  :: GradPhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: CurlPsiH
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:,:), intent(in)    :: CurlHk
      double precision, dimension(:), intent(in)      :: EMrhok
      double precision, dimension(:,:), intent(in)    :: dEMrhok
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:), intent(in)      :: elDim
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err
      
! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: HOffset      = 0
      integer                                   :: TOffset      = 0
      integer                                   :: UOffset      = 0 
      
! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)
      HOffset = getElVarOffset(ED,'H',err)
      UOffset = getElVarOffset(ED,'U1',err)

      do k = 1, nbQuad
! PREPARATION DE UGradPhiT
         RW%ETA(1:nbPhiT,k) = Uk(1,k)*GradPhiT(1:nbPhiT,1,k) 
     &                   + Uk(2,k)*GradPhiT(1:nbPhiT,2,k)
     &                   + Uk(3,k)*GradPhiT(1:nbPhiT,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 
      
! CALCUL DU TERME DE L'EFFET JOULE
      RW%RESIDU(1:nbPhiT) = 0.0d0  
      
      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiT) = RW%RESIDU(1:nbPhiT)
     &   + (CurlHk(1,k)*CurlHk(1,k)
     &   +  CurlHk(2,k)*CurlHk(2,k)
     &   +  CurlHk(3,k)*CurlHk(3,k))
     &   * EMrhok(k)*weight(k)*RW%ETA(1:nbPhiT,k)*RW%TAU(k)           
      enddo
      RW%RESIDU(1:nbPhiT) = RW%RESIDU(1:nbPhiT)*ABS(jac)*A
      
      FINDEX = TOffset + 1
      LINDEX = TOffset + nbPhiT
      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) + RW%RESIDU(1:nbPhiT) 
      
      err = OK()
      return 
      end subroutine HTSUPGJoule
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HTForce
     &  (
     &  RW, ED, PhiT, nbPhiT, Forcek, DForcek, A, nbQuad, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(HTResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:), intent(in)      :: Forcek
      double precision, dimension(:,:), intent(in)    :: DForcek
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0
      integer                                   :: ELDOF        = 0
      double precision                          :: norm1
      double precision                          :: normInf

! INITIALISATION
      ELDOF   = getVarNBELDOF(ED,'', err)
      TOffset = getElVarOffset(ED,'T',err)

! VERIFICATION
      norm1 = 0.0d0
      do k = 1, nbQuad
         norm1 = norm1 + ABS(Forcek(k))    
      enddo
      if(norm1 == 0.0d0)then
         err = OK()
         return
      endif

! CONSTRUCTION dU TERME DE FORCE EXTERNE
      RW%RESIDU(1:nbPhiT) = 0.0d0

      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiT) = 
     &   RW%RESIDU(1:nbPhiT) +
     &   Forcek(k)*weight(k)*PhiT(1:nbPhiT,k)
      enddo
      RW%RESIDU(1:nbPhiT) = RW%RESIDU(1:nbPhiT)*ABS(jac)*A
      
      FINDEX = TOffset + 1
      LINDEX = TOffset + nbPhiT
      elRHS(FINDEX:LINDEX)  = elRHS(FINDEX:LINDEX) 
     &                      + RW%RESIDU(1:nbPhiT)

!TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then 
! CALCUL DE L'INTEGRAL DE LA DERIVEE
! NOTE : CE N'EST PAS OPTIMAL, MAIS C'EST PLUS "CLAIR" ET PLUS 
!        FACILE A CODER COMME CA.
         do n = 1, ELDOF
            normInf = DNRMINF(nbQuad,DForcek(n,1:nbQuad))
            
            if(normInf > 0.0d0)then
               RW%RESIDU(1:nbPhiT) = 0.0d0
               
               do k = 1, nbQuad
                  RW%RESIDU(1:nbPhiT) = 
     &            RW%RESIDU(1:nbPhiT) +
     &            DForcek(n,k)*PhiT(1:nbPhiT,k)*weight(k)
               enddo 
               RW%RESIDU(1:nbPhiT)  = RW%RESIDU(1:nbPhiT)*ABS(jac)*A
               
               FINDEX = TOffset + 1
               LINDEX = TOffset + nbPhiT
               CINDEX = n
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) - RW%RESIDU(1:nbPhiT)
            endif
         enddo 
      endif 
      err = OK()
      return
      end subroutine HTForce
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HTSUPGForce
     &  (
     &  RW, ED, PhiT, GradPhiT, nbPhiT, PhiU, Uk, nbPhiU, Forcek, 
     &  DForcek, A, nbQuad, weight, jac, buildMat, diff, elDim, elMat, 
     &  elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(HTResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiT
      double precision, dimension(:,:,:), intent(in)  :: GradPhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: Forcek
      double precision, dimension(:,:), intent(in)    :: DForcek
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:), intent(in)      :: elDim
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0
      integer                                   :: UOffset      = 0
      integer                                   :: ELDOF        = 0
      double precision                          :: norm1
      double precision                          :: normInf

! INITIALISATION
      ELDOF   = getVarNBELDOF(ED,'', err)
      TOffset = getElVarOffset(ED,'T',err)
      UOffset = getElVarOffset(ED,'U1',err)

      do k = 1, nbQuad
! PREPARATION DE UGradPhiT
         RW%ETA(1:nbPhiT,k) = Uk(1,k)*GradPhiT(1:nbPhiT,1,k) 
     &                   + Uk(2,k)*GradPhiT(1:nbPhiT,2,k)
     &                   + Uk(3,k)*GradPhiT(1:nbPhiT,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! VERIFICATION
      norm1 = 0.0d0
      do k = 1, nbQuad
         norm1 = norm1 + ABS(Forcek(k))    
      enddo
      if(norm1 == 0.0d0)then
         err = OK()
         return
      endif

! CONSTRUCTION dU TERME DE FORCE EXTERNE
      RW%RESIDU(1:nbPhiT) = 0.0d0

      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiT) = 
     &   RW%RESIDU(1:nbPhiT) +
     &   Forcek(k)*weight(k)*RW%ETA(1:nbPhiT,k)*RW%TAU(k)
      enddo
      RW%RESIDU(1:nbPhiT) = RW%RESIDU(1:nbPhiT)*ABS(jac)*A
      
      FINDEX = TOffset + 1
      LINDEX = TOffset + nbPhiT
      elRHS(FINDEX:LINDEX)  = elRHS(FINDEX:LINDEX) 
     &                      + RW%RESIDU(1:nbPhiT)

!TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then 
! CALCUL DE L'INTEGRAL DE LA DERIVEE
! NOTE : CE N'EST PAS OPTIMAL, MAIS C'EST PLUS "CLAIR" ET PLUS 
!        FACILE A CODER COMME CA.
         do n = 1, ELDOF
            normInf = DNRMINF(nbQuad,DForcek(n,1:nbQuad))
            
            if(normInf > 0.0d0)then
               RW%RESIDU(1:nbPhiT) = 0.0d0
               
               do k = 1, nbQuad
                  RW%RESIDU(1:nbPhiT) = 
     &            RW%RESIDU(1:nbPhiT) +
     &            DForcek(n,k)*weight(k)*RW%ETA(1:nbPhiT,k)*RW%TAU(k)
               enddo 
               RW%RESIDU(1:nbPhiT)  = RW%RESIDU(1:nbPhiT)*ABS(jac)*A
               
               FINDEX = TOffset + 1
               LINDEX = TOffset + nbPhiT
               CINDEX = n
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) - RW%RESIDU(1:nbPhiT)
            endif
         enddo 
         
! AUTRE MORCEAU
         do n = 1, nbPhiU
            do i = 1, 3
               call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))

               do k = 1, nbQuad
                  RW%RESIDU(1:nbPhiT) =
     &            RW%RESIDU(1:nbPhiT) +
     &            Forcek(k)*(PhiU(n,k)*GradPhiT(1:nbPhiT,i,k))*
     &            RW%TAU(k)*weight(k)
               enddo 
               RW%RESIDU(1:nbPhiT) = 
     &         RW%RESIDU(1:nbPhiT)*ABS(jac)*A

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
               FINDEX = TOffset + 1
               LINDEX = TOffset + nbPhiT
               CINDEX = UOffset + n + (i-1)*nbPhiU

! AJOUT A LA MATRICE ELEMENTAIRE

               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RW%RESIDU(1:nbPhiT)
            enddo 
         enddo         
      endif 
      err = OK()
      return
      end subroutine HTSUPGForce
!======================================================================!
!                                                                      !
!======================================================================!
      end module HeatResiduMod