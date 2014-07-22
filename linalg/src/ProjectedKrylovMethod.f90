!-----------------------------------------------------------------------
! MODULE DE METHODES ITERATIVES PROJETEES
!
!-----------------------------------------------------------------------
!    CETTE IMPLEMENTATION DE DIFFERENTES METHODES ITERATIVES
! N'A PAS LA PRETENTION D'ETRE LA MEILLEUR OU ENCORE D'ETRE GENERIQUE.
! A PREUVE, LES MATRICES DOIVENT ETRE FOURNIENT EXPLICITEMENT.  CETTE
! APPROCHE A ETE FAITE JUSTEMENT POUR EVITER L'UTILISATION DU CALLBACK
! ET AUTRES CHOSES DU GENRE.  POUR UNE LIBRAIRIE PLUS GENERIQUE REGARDEZ
! DU COTE DE ORBAN.
!
! METHODES PERMETTANT DE RESOUDRE UN SYSTEME LINEAIRE DE LA FORME 
! [A Bt] [U] = [F]
! [B 0 ] [P]   [G]
!
! SONT FOURNIES :
! PCG, PGCR, PGMRES, PBICGSTAB, PBICGSTAB2, PTFQMR, PBICG, PCGS, PQMR 
!
! REMARQUE : TOUTES CES METHODES PEUVENT ETRE PRECONDITIONNER A DROITE 
!
! TOUTES CES METHODES SANS EXCEPTION EXIGE QUE LA MATRICE A SOIT 
! CARREE ET AU FORMAT CRS. LA PARTIE TRIANGULAIRE INFERIEURE DE LA 
! PROJECTION PI DOIT ETRE FOURNIE AU FORMAT COO ZD11 . IL EST AUSSI 
! PREFERABLE QUE A SOIT NON SINGULIERE ;-).
!
! PI = [I Bt]
!      [B 0 ]
!-----------------------------------------------------------------------
! Roland Rivard : Hivers 2009 
!-----------------------------------------------------------------------
      module ProjectedKrylovMethodMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use ErrorMod
      use BlasAddonsMod
      use ProjectionMod
      use PreconditionerMod
      use HSL_ZD11_double, Only : ZD11_type

      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! POUR LES BREAKDOWN                                                   !
!======================================================================!
      double precision, parameter, private :: LIMIT = 1.0d8*TINY(1.0d0)

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
      type ProjIterMethData
      private
! LES TOLERANCES
         double precision                       :: ATOL         = 0.0d0
         double precision                       :: MAXTOL       = 0.0d0

! LE PROJECTION (PRECONDITIONNEUR A GAUCHE)
         type(Projection)                       :: PI

! LE PRECONDITIONNEUR A DROITE
         logical                                :: RPRECOND     =.false.
         type(Preconditioner)                   :: RP

! LE PRECONDITIONNEUR A DROITE
         logical                                :: LPRECOND     =.false.
         type(Preconditioner)                   :: LP

! LE MATRICE PRECONDITIONNABLE
         integer                                   :: PRRowDim  = 0
         double precision, dimension(:), pointer   :: PRVal     =>NULL()
         integer, dimension(:), pointer            :: PRRowPtr  =>NULL()
         integer, dimension(:), pointer            :: PRColInd  =>NULL()

! LES BORNES D'ITERATIONS
         integer                                :: RESTART      = 0
         integer                                :: MAXITER      = 0

! CONTROLE D'INITIALISATION
         logical                                :: INITIALIZED  =.false.

      end type ProjIterMethData

!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                                   :: PQMR
      private                                   :: PTFQMR
      private                                   :: PCG
      private                                   :: PCGS
      private                                   :: PBICG
      private                                   :: PBICGSTAB
      private                                   :: PBICGSTAB2
      private                                   :: PMINRES
      private                                   :: PGMRES
      private                                   :: PGCR
      private                                   :: ExtractMatrix

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ProjIterMethInitialize
     &  (
     &   PIMD, PI, ARowDim, AVal, ARowPtr, AColInd, aTol, maxTol, 
     &   LPRECOND, LPtype, RPRECOND, RPType, Maxfil, err 
     &  )
      implicit none 
! ARGUMENT(S)
      type(ProjIterMethData), intent(inout)                 :: PIMD
      type(ZD11_type), pointer                              :: PI
      integer, intent(in)                                   :: ARowDim
      double precision, dimension(:), pointer, intent(in)   :: AVal
      integer, dimension(:), pointer, intent(in)            :: ARowPtr
      integer, dimension(:), pointer, intent(in)            :: AColInd
      double precision, intent(in)                          :: aTol
      double precision, intent(in)                          :: maxTol
      logical, intent(in)                                   :: LPRECOND
      character(len=*), intent(in)                          :: LPtype
      logical, intent(in)                                   :: RPRECOND
      character(len=*), intent(in)                          :: RPtype
      integer, intent(in)                                   :: Maxfil
      integer, intent(out)                                  :: err

! VERIFICATION(S)
      if(PIMD%INITIALIZED) then
         err = FAILURE()
         call WriteErrMessage(err,'ProjIterMethInitialize')
         return
      endif

      if(aTol <= 0.0d0 .or. MAXTOL < 0.0d0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'ProjIterMethInitialize')
         return
      endif 

! INITIALISATION
      call ProjectionInitialize(PIMD%PI, PI, err)
      if(err /= OK()) then
         err = FAILURE()
         call WriteErrMessage(err,'ProjIterMethInitialize')
         return
      endif

! PRECONDITIONNEUR A DROITE
      PIMD%RPRECOND = RPRECOND
      PIMD%LPRECOND = LPRECOND

      if(PIMD%RPRECOND .or. PIMD%LPRECOND)then 
         CALL ExtractMatrix
     &   (
     &    PI, ARowDim, AVal, ARowPtr, AColInd, PIMD%PRRowDim, 
     &    PIMD%PRVal, PIMD%PRRowPtr, PIMD%PRColInd, err
     &    )

         if(PIMD%PRRowDim /= 0) then
! PRECONDITIONNEUR A GAUCHE
            if(PIMD%LPRECOND) then
               call newPrecond
     &         (
     &         PIMD%LP, LPType, Maxfil, PIMD%PRRowDim, PIMD%PRVal, 
     &         PIMD%PRRowPtr, PIMD%PRColInd, err
     &         )
               if(err /= OK()) then
                  err = FAILURE()
                  call WriteErrMessage(err,'ProjIterMethInitialize')
                  return
               endif
            endif

! PRECONDITIONNEUR A DROITE
            if(PIMD%RPRECOND) then
               call newPrecond
     &         (
     &         PIMD%RP, RPType, Maxfil, PIMD%PRRowDim, PIMD%PRVal, 
     &         PIMD%PRRowPtr, PIMD%PRColInd, err
     &         )
               if(err /= OK()) then
                  err = FAILURE()
                  call WriteErrMessage(err,'ProjIterMethInitialize')
                  return
               endif
            endif

! DESALLOCATION DU VECTEUR DES DONNEES TEMPORAIRE
            if(associated(PIMD%PRVal)) deallocate(PIMD%PRVal)
            nullify(PIMD%PRVal)
         else
            PIMD%RPRECOND = .false.
            PIMD%LPRECOND = .false.
         endif
      endif

! LES TOLERANCES
      PIMD%ATOL   = aTol
      PIMD%MAXTOL = maxTol

! LES BORNES D'ITERATIONS
! CE N'EST PEUT-ETRE PAS LA MEILLEURE FACON DE PROCEDER, MAIS 
! C'EST AUTOMATIQUE.
      PIMD%RESTART = min(FLOOR(LOG10(FLOAT(ARowDim))*20), ARowDim)
      PIMD%MAXITER = ARowDim*CEILING(LOG10(FLOAT(ARowDim)))

! CONTROLE D'INITIALISATION
      PIMD%INITIALIZED = .true.

      err = OK()
      return
      end subroutine ProjIterMethInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ExtractMatrix
     & (
     & PI, ARowDim, AVal, ARowPtr, AColInd, PRRowDim, PRVal, PRRowPtr, 
     & PRColInd, err)
      implicit none 
! ARGUMENT(S)
      type(ZD11_type), pointer , intent(in)                 :: PI
      integer, intent(in)                                   :: ARowDim
      double precision, dimension(:), pointer, intent(in)   :: AVal
      integer, dimension(:), pointer, intent(in)            :: ARowPtr
      integer, dimension(:), pointer, intent(in)            :: AColInd
      integer, intent(inout)                                :: PRRowDim
      double precision, dimension(:), pointer, intent(inout):: PRVal
      integer, dimension(:), pointer, intent(inout)         :: PRRowPtr
      integer, dimension(:), pointer, intent(inout)         :: PRColInd
      integer, intent(out)                                  :: err

! NOTE
! LES METHODES PROJETEES PEUVENT ETRE PRECONDITIONNER A DROITE OU A
! GAUCHE SANS INCHOERENCES SI ELLES ONT LA STRUCTURE SUIVANTE :
! [A  0  Bt]          [I  0  0]
! [0  C   0]  => RP = [0  P  0] OU BIEN LP = MEME STRUCTURE
! [B  0   0]          [0  0  I]
! 
! CETTE ROUTINE EXTRAIT LA PARTIE PRECONDITIONNABLE.
 
! VARIABLES
      integer                                :: BColDim
      integer                                :: i
      integer                                :: j
      integer                                :: jj
      logical, dimension(:), pointer         :: isInC => NULL()
      integer                                :: PRnnz
      logical                                :: isInB

! ALLOCATION
      allocate(isInC(ARowDim), stat = err)
      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'ExtractMatrix')
         return
      endif      

! CORPS DE LA ROUTINE

! CALCUL DE LA DIMENSION COLONNE DE B
      BColDim = 0
      isInC   = .true.

      do i = 1, PI%ne
         isInB = (PI%col(i)<=ARowDim) .and. (PI%row(i) > ARowDim)

         if(PI%val(i) /= 0.0d0 .and. isInB)then
            BColDim = MAX(BColDim,PI%col(i))
            isInC(PI%col(i))   = .false.
         endif
      enddo

! VERIFICATION DU CAS OU LA MATRICE PRECONDITIONNABLE EST L'IDENTITE
      PRRowDim = ARowDim

      if(ARowDim == BColDim) then 
         PRRowDim = 0
         err = OK()
         return
      endif

! CALCUL DU NOMBRE DE COEFFS NON-NULS DE LA MATRICE PRECONDITIONNABLE
      PRnnz = 0
      do i = 1, ARowDim
         if(isInC(i))then 
            do j = ARowPtr(i), ARowPtr(i+1)-1
               if(isInC(AColInd(j))) PRnnz = PRnnz + 1
            enddo 
         endif
      enddo
      PRnnz = PRnnz + BColDim

! ALLOCATION DE LA MATRICE PRECONDITIONNABLE
      allocate(PRVal(PRnnz), stat = err)
      if(err == 0) allocate(PRRowPtr(ARowDim+1), stat = err)
      if(err == 0) allocate(PRColInd(PRnnz), stat = err)
      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'ExtractMatrix')
         return
      endif 

! EXTRACTION DE LA MATRICE PRECONDITIONNABLE
      PRRowPtr = 0
      PRColInd = 0
      PRVal    = 0.0d0
      jj = 0

      PRRowPtr(1) = 1
      do i = 1, ARowDim
         if(isInC(i))then 
            do j = ARowPtr(i), ARowPtr(i+1)-1  
               if(isInC(AColInd(j)))then
                  jj           = jj + 1
                  PRColInd(jj) = AColInd(j)
                  PRVal(jj)    = AVal(j)
               endif
            enddo 
         else
            jj           = jj + 1
            PRColInd(jj) = i
            PRval(jj)    = 1.0d0
         endif
         PRRowPtr(i+1) = jj + 1
      enddo

! DESALLOCATION 
      deallocate(isInC)
      nullify(isInC)

      err = OK()
      return 
      end subroutine ExtractMatrix
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ProjIterMethSolve
     &  (
     &   PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, method, err 
     &  )
      implicit none 
! ARGUMENTS
      type(ProjIterMethData), intent(inout)                 :: PIMD
      integer, intent(in)                                   :: ARowDim
      double precision, dimension(:), pointer, intent(in)   :: AVal
      integer, dimension(:), pointer, intent(in)            :: ARowPtr
      integer, dimension(:), pointer, intent(in)            :: AColInd
      double precision, dimension(:), intent(inout)         :: x
      double precision, dimension(:), intent(in)            :: b
      character(len=*), intent(in)                          :: method
      integer, intent(out)                                  :: err 

! VERIFICATION(S)
      if(.not. PIMD%INITIALIZED) then
         err = FAILURE()
         call WriteErrMessage(err,'IterMethSolve')
         return
      endif 

! AIGUILLAGE 
      select case(trim(method))
      case('PCG')
         call PCG(PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err)
         
      case('PSYMMLQ')
         call PSYMMLQ(PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err)

      case('PCGS')
         call PCGS(PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err)

      case('PBICG')
         call PBICG(PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err)

      case('PBICGSTAB')
         call PBICGSTAB(PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b,err)

      case('PBICGSTAB2')
         call PBICGSTAB2(PIMD,ARowDim,AVal,ARowPtr,AColInd,x,b,err)

      case('PQMR')
         call PQMR(PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err)

      case('PTFQMR')
         call PTFQMR(PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err)
         
      case('PMINRES')
         call PMINRES(PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err)

      case('PGMRES')
         call PGMRES(PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err)

      case('PGCR')
         call PGCR(PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err)

      case default 
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err,'IterMethSolve')
      end select

      end subroutine ProjIterMethSolve
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ProjIterMethFinalize(PIMD, err)
      implicit none 
! ARGUMENT(S)
      type(ProjIterMethData), intent(inout)     :: PIMD
      integer, intent(out)                      :: err

! VERIFICATION(S)
      if(.not. PIMD%INITIALIZED) then
         err = OK()
         return
      endif 

! APPEL DES FONCTION NECESSAIRE ET REINITIALISATION DES VARIABLES
      call ProjectionFinalize(PIMD%PI, err)
      if(err /= OK()) then
         err = FAILURE()
         call WriteErrMessage(err,'IterMethFinalize')
         return
      endif

      if(PIMD%LPRECOND)then
         call delPrecond(PIMD%LP, err)
         if(err /= OK()) then
            err = FAILURE()
            call WriteErrMessage(err,'IterMethFinalize')
            return
         endif
      endif

      if(PIMD%RPRECOND)then
         call delPrecond(PIMD%RP, err)
         if(err /= OK()) then
            err = FAILURE()
            call WriteErrMessage(err,'IterMethFinalize')
            return
         endif
      endif

!          if(associated(PIMD%PRVal)) deallocate(PIMD%PRVal)
      if(associated(PIMD%PRRowPtr)) deallocate(PIMD%PRRowPtr)
      if(associated(PIMD%PRColInd)) deallocate(PIMD%PRColInd)
      
!          nullify(PIMD%PRVal)
      nullify(PIMD%PRRowPtr)
      nullify(PIMD%PRColInd)

! REINITIALISATION DES VARIABLES
      PIMD%ATOL     = 0.0d0
      PIMD%MAXTOL   = 0.0d0
      PIMD%RPRECOND = .false.
      PIMD%RESTART  = 0
      PIMD%MAXITER  = 0

      PIMD%INITIALIZED = .false.

      err = OK()
      return
      end subroutine ProjIterMethFinalize
!======================================================================!
!                                                                      !
!======================================================================!


!----------IMPLEMENTATION DES DIFFERENTES METHODES ITERATIVES----------!


!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PQMR
     &  (
     &   PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err
     &  )
      implicit none 
! ARGUMENTS
      type(ProjIterMethData), intent(inout)                 :: PIMD
      integer, intent(in)                                   :: ARowDim
      double precision, dimension(:), pointer, intent(in)   :: AVal
      integer, dimension(:), pointer, intent(in)            :: ARowPtr
      integer, dimension(:), pointer, intent(in)            :: AColInd
      double precision, dimension(:), intent(inout)         :: x
      double precision, dimension(:), intent(in)            :: b
      integer, intent(out)                                  :: err 

! VARIABLE(S)
      double precision, dimension(:,:), pointer :: ryzpqds      =>NULL()
      double precision, dimension(:), pointer   :: PROJ         =>NULL()
      double precision, dimension(:), pointer   :: RHS          =>NULL()
      double precision                          :: nrm2r        = 0.0d0
      double precision                          :: rho0         = 0.0d0
      double precision                          :: rho1         = 0.0d0
      double precision                          :: theta0       = 0.0d0
      double precision                          :: theta1       = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: gamma0       = 0.0d0
      double precision                          :: gamma1       = 0.0d0
      double precision                          :: beta         = 0.0d0
      double precision                          :: delta        = 0.0d0
      double precision                          :: xi           = 0.0d0
      double precision                          :: ep           = 0.0d0
      double precision                          :: dtmp         = 0.0d0
      double precision                          :: STOPTOL      = 0.0d0
      double precision                          :: RTOL         = 0.0d0

      integer                                   :: k            = 0
      integer                                   :: PIRowDim     = 0

! r  y  z  p1 p2 q  d  s  dx tmp1 tmp2
! 
! 1  2  3  4  5  6  7  8  9  10   11

! FONCTION(S)
      double precision, external                :: DDOT
      double precision, external                :: DNRM2

! VERIFICATION(S)
      if(.not. PIMD%INITIALIZED) then
         err = FAILURE()
         call WriteErrMessage(err,'PQMR')
         return
      endif 

! ALLOCATION(S)   
      PIRowDim = getProjectionDim(PIMD%PI)

      allocate(ryzpqds(ARowDim,10), stat = err)
      if(err == 0) allocate(PROJ(PIRowDim), stat = err)
      if(err == 0) allocate(RHS(PIRowDim), stat = err)    
      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'PQMR')
         return
      endif

! INITIALISATION
! CALCUL DE B U1 = G DANS L'IMAGE DE B
      call DZEROS(ARowDim, RHS)
      call DCOPY
     &  (
     &  PIRowDim-ARowDim, b(ARowDim+1:PIRowDim), 1, 
     &  RHS(ARowDim+1:PIRowDim), 1
     &  )
      call VectorProjection(PIMD%PI, RHS, x)

      call DZEROS(PIRowDim-ARowDim, x(ARowDim+1:PIRowDim))
      call DZEROS(PIRowDim-ARowDim, RHS(ARowDim+1:PIRowDim))      
      
! CALCUL DE A U0 = F - A U1
! r = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim), RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! r  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
      if(PIMD%LPRECOND) then
! r = LP*(b-A*x)
         call PrecondVect('N', PIMD%LP, RHS(1:ARowDim))
      endif

! APPLICATION DE LA PROJECTION
! r = PI(b-A*x)
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(ARowDim, PROJ, 1, ryzpqds(:,1), 1)

      STOPTOL = DNRM2(ARowDim, ryzpqds(:,1), 1)

! y = r
      call DCOPY(ARowDim, ryzpqds(:,1), 1, ryzpqds(:,2), 1)

! z = r
      call DCOPY(ARowDim, ryzpqds(:,1), 1, ryzpqds(:,3), 1)

! p1 = 0.0d0
      call DZEROS(ARowDim, ryzpqds(:,4))

! q = 0.0d0
      call DZEROS(ARowDim, ryzpqds(:,6))

! d = 0.0d0
      call DZEROS(ARowDim, ryzpqds(:,7))

! s = 0.0d0
      call DZEROS(ARowDim, ryzpqds(:,8))

! dx = 0.0d0 CORRECTION DANS LE CAS DU PRECONDITIONNEMENT A DROITE
      call DZEROS(ARowDim, ryzpqds(:,9))


! INITIALISATION DES SCALAIRES
      nrm2r  =  DNRM2(ARowDim, ryzpqds(:,1), 1)
      rho0   =  nrm2r
      xi     =  nrm2r
      gamma0 =  1.0d0
      gamma1 =  1.0d0
      eta    = -1.0d0
      theta0 =  0.0d0
      theta1 =  0.0d0
      delta  =  1.0d0
      beta   =  1.0d0
      ep     =  1.0d0
      k      = 0


! TOTERANCE DYNAMIQUE
      RTOL    = MIN(PIMD%MAXTOL, SQRT(STOPTOL))
      STOPTOL = RTOL*STOPTOL
      STOPTOL = STOPTOL + PIMD%ATOL

      nrm2r = nrm2r + STOPTOL

! BOUCLE PRINCIPALE
      do while(k < PIMD%MAXITER .and. nrm2r > STOPTOL)
         k     = k + 1

! y = y/rho0
         call DSCAL(ARowDim, 1.0d0/rho0, ryzpqds(:,2), 1)

! z = z/xi
         call DSCAL(ARowDim, 1.0d0/xi, ryzpqds(:,3), 1)

! delta = <z,y>
         delta = DDOT(ARowDim, ryzpqds(:,3), 1, ryzpqds(:,2), 1)
         if(ABS(delta) <= LIMIT) then
            err = FAILURE()
            call WriteErrMessage(err,'PQMR','BREAKDOWN')
            deallocate(ryzpqds)
            nullify(ryzpqds)
            deallocate(RHS)
            nullify(RHS)
            deallocate(PROJ)
            nullify(PROJ)
            return
         endif

! p1 = y - (xi*delta/ep)*p1
         call DSCAL(ARowDim, -xi*delta/ep, ryzpqds(:,4), 1)
         call DAXPY(ARowDim, 1.0d0, ryzpqds(:,2), 1, ryzpqds(:,4), 1)

! q = z - (rho*delta/ep)*q
         call DSCAL(ARowDim, -rho0*delta/ep, ryzpqds(:,6), 1)
         call DAXPY(ARowDim, 1.0d0, ryzpqds(:,3), 1, ryzpqds(:,6), 1)

! APPLICATION DU PRECONDITIONNEUR A DROITE
         if(PIMD%RPRECOND) then
! tmp1 = p1
            call DCOPY(ARowDim, ryzpqds(:,4), 1, ryzpqds(:,10), 1)
! tmp1 = RP*p1
            call PrecondVect('N', PIMD%RP, ryzpqds(:,10))
! p2  = A*RP*p1
            call DCRSGEMV
     &      (
     &       'N', ARowDim, AVal, ARowPtr, AColInd, ryzpqds(:,10), 
     &       RHS(1:ARowDim)
     &      )
         else

! p2  = A*p1
            call DCRSGEMV
     &      (
     &       'N', ARowDim, AVal, ARowPtr, AColInd, ryzpqds(:,4),
     &       RHS(1:ARowDim)
     &      )
         endif

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
         if(PIMD%LPRECOND) then
! p2 = LP*A*p2
            call PrecondVect('N', PIMD%LP, RHS(1:ARowDim))
         endif

! APPLICATION DE LA PROJECTION
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(ARowDim, PROJ, 1, ryzpqds(:,5), 1)

! ep = <q,p2>
         ep = DDOT(ARowDim, ryzpqds(:,6), 1, ryzpqds(:,5), 1)
         if(ABS(ep) <= LIMIT) then
            err = FAILURE()
            call WriteErrMessage(err,'PQMR','BREAKDOWN')
            deallocate(ryzpqds)
            nullify(ryzpqds)
            deallocate(RHS)
            nullify(RHS)
            deallocate(PROJ)
            nullify(PROJ)
            return
         endif

         beta = ep/delta
         if(ABS(beta) <= LIMIT) then
            err = FAILURE()
            call WriteErrMessage(err,'PQMR','BREAKDOWN')
            deallocate(ryzpqds)
            nullify(ryzpqds)
            return
         endif

! y = p2 - beta*y 
         call DSCAL(ARowDim, -beta, ryzpqds(:,2), 1)
         call DAXPY(ARowDim, 1.0d0, ryzpqds(:,5), 1, ryzpqds(:,2), 1)

         rho1 = rho0
         rho0 = DNRM2(ARowDim, ryzpqds(:,2), 1)
         if(ABS(rho0) <= LIMIT) then
            err = FAILURE()
            call WriteErrMessage(err,'PQMR','BREAKDOWN')
            deallocate(ryzpqds)
            nullify(ryzpqds)
            deallocate(RHS)
            nullify(RHS)
            deallocate(PROJ)
            nullify(PROJ)
            return
         endif

! z = At*q - beta*z
! APPLICATION DU PRECONDITIONNEUR A GAUCHE
         if(PIMD%LPRECOND) then
! tmp2 = q
            call DCOPY(ARowDim, ryzpqds(:,6), 1, ryzpqds(:,10), 1)
! tmp2 = LPt*q
            call PrecondVect('T', PIMD%LP, ryzpqds(:,10))
! tmp1  = At*LPt*q
            call DCRSGEMV
     &      (
     &       'T', ARowDim, AVal, ARowPtr, AColInd, ryzpqds(:,10), 
     &       RHS(1:ARowDim)
     &      )

         else
! tmp1  = At*q
            call DCRSGEMV
     &      (
     &       'T', ARowDim, AVal, ARowPtr, AColInd, ryzpqds(:,6),
     &       RHS(1:ARowDim)
     &      )
         endif

! APPLICATION DU PRECONDITIONNEUR A DROITE
         if(PIMD%RPRECOND) then
! tmp1 = RPt*At*q
            call PrecondVect('T', PIMD%RP, RHS(1:ARowDim))
         endif

! APPLICATION DE LA PROJECTION
! tmp1 = PI(At*q)
         call VectorProjection(PIMD%PI, RHS, PROJ)
         call DCOPY(ARowDim, PROJ, 1, ryzpqds(:,10), 1)

! z = At*q - beta*z
         call DSCAL(ARowDim, -beta, ryzpqds(:,3), 1)
         call DAXPY(ARowDim, 1.0d0, ryzpqds(:,10), 1, ryzpqds(:,3), 1)

         xi = DNRM2(ARowDim, ryzpqds(:,3), 1)
         if(ABS(xi) <= LIMIT) then
            err = FAILURE()
            call WriteErrMessage(err,'PQMR','BREAKDOWN')
            deallocate(ryzpqds)
            nullify(ryzpqds)
            deallocate(RHS)
            nullify(RHS)
            deallocate(PROJ)
            nullify(PROJ)
            return
         endif

         gamma1 = gamma0
         theta1 = theta0
         theta0 = rho0/(gamma1*beta)
         gamma0 = 1.0d0/sqrt(1.0d0 + theta0*theta0)

         if(ABS(gamma0) <= LIMIT) then
            err = FAILURE()
            call WriteErrMessage(err,'PQMR','BREAKDOWN')
            deallocate(ryzpqds)
            nullify(ryzpqds)
            deallocate(RHS)
            nullify(RHS)
            deallocate(PROJ)
            nullify(PROJ)
            return
         endif

         eta  = -eta*rho1*gamma0*gamma0/(beta*gamma1*gamma1)
         dtmp = theta1*theta1*gamma0*gamma0

! d = eta*p1 + theta1*theta1*gamma0*gamma0*d
         call DSCAL(ARowDim, dtmp, ryzpqds(:,7), 1)
         call DAXPY(ARowDim, eta, ryzpqds(:,4), 1, ryzpqds(:,7), 1)

! s = eta*p2 + theta1*theta1*gamma0*gamma0*s
         call DSCAL(ARowDim, dtmp, ryzpqds(:,8), 1)
         call DAXPY(ARowDim, eta, ryzpqds(:,5), 1, ryzpqds(:,8), 1)

! r = r - s
         call DAXPY(ARowDim, -1.0d0, ryzpqds(:,8), 1, ryzpqds(:,1), 1)
         nrm2r = DNRM2(ARowDim, ryzpqds(:,1), 1)

! dx = dx + d
         call DAXPY(ARowDim, 1.0d0, ryzpqds(:,7), 1, ryzpqds(:,9),1)

      enddo

      if(PIMD%RPRECOND) then
! dx = RP*dx
         call PrecondVect('N', PIMD%RP, ryzpqds(:,9))
      endif 

! x  = x + dx 
      call DAXPY(ARowDim, 1.0d0, ryzpqds(:,9), 1, x(1:ARowDim), 1)

! CALCUL DE Bt v = f - A(U0+Ub)     
! rhs = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! rhs  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)  
 
 ! Resolution et concatenation  x = [x v] 
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(PIRowDim-ARowDim, PROJ(ARowDim+1:PIRowDim), 1, 
     &           x(ARowDim+1:PIRowDim), 1)  

! DESALLOCATION
      deallocate(ryzpqds)
      nullify(ryzpqds)

      deallocate(RHS)
      nullify(RHS)

      deallocate(PROJ)
      nullify(PROJ)

! VERIFICATION DE LA CONVERGENCE
      if(nrm2r > STOPTOL) then 
         err = FAILURE()
         call WriteErrMessage(err,'PQMR')
      else
         err = OK()
      endif

      return
      end subroutine PQMR
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PTFQMR
     &  (
     &   PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err
     &  )
      implicit none 
! ARGUMENTS
      type(ProjIterMethData), intent(inout)                 :: PIMD
      integer, intent(in)                                   :: ARowDim
      double precision, dimension(:), pointer, intent(in)   :: AVal
      integer, dimension(:), pointer, intent(in)            :: ARowPtr
      integer, dimension(:), pointer, intent(in)            :: AColInd
      double precision, dimension(:), intent(inout)         :: x
      double precision, dimension(:), intent(in)            :: b
      integer, intent(out)                                  :: err

! VARIABLE(S)
      double precision, dimension(:,:), pointer :: uyrdvw      =>NULL()
      double precision, dimension(:), pointer   :: PROJ        =>NULL()
      double precision, dimension(:), pointer   :: RHS         =>NULL()
      double precision                          :: rho0        = 0.0d0
      double precision                          :: rho1        = 0.0d0
      double precision                          :: tau         = 0.0d0
      double precision                          :: theta       = 0.0d0
      double precision                          :: eta         = 0.0d0
      double precision                          :: sigma       = 0.0d0
      double precision                          :: alpha       = 0.0d0
      double precision                          :: c           = 0.0d0
      double precision                          :: beta        = 0.0d0
      double precision                          :: tauSqrt     = 0.0d0
      double precision                          :: STOPTOL     = 0.0d0
      double precision                          :: RTOL        = 0.0d0

      integer                                   :: k           = 0
      integer                                   :: n           = 0
      integer                                   :: j           = 0
      integer                                   :: PIRowDim

! uyrdvw
! u1 u2 y1 y2 r  d  v  w  dx tmp
! 1  2  3  4  5  6  7  8  9  10

! FONCTION(S)
      double precision, external                :: DDOT
      double precision, external                :: DNRM2

! VERIFICATION(S)
      if(.not. PIMD%INITIALIZED) then
         err = FAILURE()
         call WriteErrMessage(err,'PTFQMR')
         return
      endif 

! ALLOCATION(S)
      PIRowDim = getProjectionDim(PIMD%PI)

      allocate(uyrdvw(ARowDim,10), stat = err)
      if(err == 0) allocate(PROJ(PIRowDim), stat = err)
      if(err == 0) allocate(RHS(PIRowDim), stat = err)    
      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'PTFQMR')
         return
      endif

! INITIALISATION
! CALCUL DE B U1 = G DANS L'IMAGE DE B
      call DZEROS(ARowDim, RHS)
      call DCOPY
     &  (
     &  PIRowDim-ARowDim, b(ARowDim+1:PIRowDim), 1, 
     &  RHS(ARowDim+1:PIRowDim), 1
     &  )
      call VectorProjection(PIMD%PI, RHS, x)

      call DZEROS(PIRowDim-ARowDim, x(ARowDim+1:PIRowDim))
      call DZEROS(PIRowDim-ARowDim, RHS(ARowDim+1:PIRowDim))   
      
! CALCUL DE A U0 = F - A U1
! r = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! r  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
      if(PIMD%LPRECOND) then
! r = LP*(b-A*x)
         call PrecondVect('N', PIMD%LP, RHS(1:ARowDim))
      endif

! APPLICATION DE LA PROJECTION
! r = PI(b-A*x)
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(ARowDim, PROJ, 1, uyrdvw(:,5), 1)

      STOPTOL = DNRM2(ARowDim, uyrdvw(:,5), 1)

! y1 = r
      call DCOPY(ARowDim, uyrdvw(:,5), 1, uyrdvw(:,3), 1)

! w  = r
      call DCOPY(ARowDim, uyrdvw(:,5), 1, uyrdvw(:,8), 1)

! APPLICATION DU PRECONDITIONNEUR A DROITE
      if(PIMD%RPRECOND) then
! tmp = RP*y1
         call DCOPY(ARowDim, uyrdvw(:,3), 1, uyrdvw(:,10), 1)
         call PrecondVect('N', PIMD%RP, uyrdvw(:,10))
! v  = A*RP*y1
         call DCRSGEMV
     &   (
     &    'N', ARowDim, AVal, ARowPtr, AColInd, uyrdvw(:,10), 
     &    RHS(1:ARowDim)
     &   )

      else

! v  = A*y1
         call DCRSGEMV
     &   (
     &    'N', ARowDim, AVal, ARowPtr, AColInd, uyrdvw(:,3), 
     &    RHS(1:ARowDim)
     &   )
      endif

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
      if(PIMD%LPRECOND) then
! v = LP*A*y1
         call PrecondVect('N', PIMD%LP, RHS(1:ARowDim))
      endif

! APPLICATION DE LA PROJECTION
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(ARowDim, PROJ, 1, uyrdvw(:,7), 1)

! u1 = v
      call DCOPY(ARowDim, uyrdvw(:,7), 1, uyrdvw(:,1), 1)

! d = 0.0d0
      call DZEROS(ARowDim, uyrdvw(:,6))

! dx = 0.0d0
      call DZEROS(ARowDim, uyrdvw(:,9))

! rho0 = <r,r>
      rho0  = DDOT(ARowDim, uyrdvw(:,5), 1, uyrdvw(:,5), 1)
      tau   = SQRT(rho0)
      theta = 0.0d0
      eta   = 0.0d0
      k     = 0

! TOTERANCE DYNAMIQUE
      RTOL    = MIN(PIMD%MAXTOL, SQRT(STOPTOL))
      STOPTOL = RTOL*STOPTOL
      STOPTOL = STOPTOL + PIMD%ATOL

      tauSqrt = 1.0d0 + STOPTOL

! BOUCLE PRINCIPALE
      do while(k < PIMD%MAXITER .and. tauSqrt > STOPTOL)
         k     = k + 1

! sigma = <r,v>
         sigma = DDOT(ARowDim, uyrdvw(:,5), 1, uyrdvw(:,7), 1)
         alpha = rho0/sigma

! y2 = y1 - alpha*v
         call DCOPY(ARowDim, uyrdvw(:,3), 1, uyrdvw(:,4), 1)
         call DAXPY(ARowDim, -alpha, uyrdvw(:,7), 1, uyrdvw(:,4), 1)

! APPLICATION DU PRECONDITIONNEUR A DROITE
         if(PIMD%RPRECOND) then
! tmp = RP*y2
            call DCOPY(ARowDim, uyrdvw(:,4), 1, uyrdvw(:,10), 1)
            call PrecondVect('N', PIMD%RP, uyrdvw(:,10))
! u2 = A*RP*y2
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, uyrdvw(:,10),
     &       RHS(1:ARowDim)
     &      )

         else

! u2 = A*y2
            call DCRSGEMV
     &      (
     &       'N', ARowDim, AVal, ARowPtr, AColInd, uyrdvw(:,4), 
     &       RHS(1:ARowDim)
     &      )
         endif

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
         if(PIMD%LPRECOND) then
! u2 = LP*A*y2
            call PrecondVect('N',PIMD%LP, RHS(1:ARowDim))
         endif

! APPLICATION DE LA PROJECTION
! u2 = PI(A*y2)
         call VectorProjection(PIMD%PI, RHS, PROJ)
         call DCOPY(ARowDim, PROJ, 1, uyrdvw(:,2), 1)

! BOUCLE SECONDAIRE
         j = 1
         do while ( j <= 2 .and. tauSqrt > STOPTOL) 
            n = 2*k - 2 + j

! w = w - alpha*uj
            call DAXPY(ARowDim, -alpha, uyrdvw(:,j), 1, 
     &                 uyrdvw(:,8), 1)

! d = yj + (theta**2*eta/alpha)*d
            call DSCAL(ARowDim, theta*theta*eta/alpha, uyrdvw(:,6),1)
            call DAXPY(ARowDim,1.0d0, uyrdvw(:,j+2), 1, uyrdvw(:,6), 1)

! theta = sqrt(<w,w>)/tau
            theta = DNRM2(ARowDim, uyrdvw(:,8), 1)/tau
            c     = 1.0d0/SQRT(1.0d0 + theta*theta)
            tau   = tau*theta*c
            eta   = c*c*alpha

! dx = dx + eta*d
            call DAXPY(ARowDim, eta, uyrdvw(:,6), 1, uyrdvw(:,9), 1)

            tausqrt = tau*SQRT(1.0d0*(n+1))
            j = j + 1
         enddo 

         if( tauSqrt > STOPTOL) then
! rho1 = <r,w>
            rho1 = DDOT(ARowDim, uyrdvw(:,5), 1, uyrdvw(:,8), 1)
            beta = rho1/rho0
            rho0 = rho1

! y1 = w + beta*y2
            call DCOPY(ARowDim, uyrdvw(:,8), 1, uyrdvw(:,3), 1)
            call DAXPY(ARowDim, beta, uyrdvw(:,4), 1, uyrdvw(:,3), 1)

! APPLICATION DU PRECONDITIONNEUR A DROITE
            if(PIMD%RPRECOND) then
! tmp = RP*y1
               call DCOPY(ARowDim, uyrdvw(:,3), 1, uyrdvw(:,10), 1)
               call PrecondVect('N', PIMD%RP, uyrdvw(:,10))
! u1 = A*RP*y1
               call DCRSGEMV
     &         (
     &          'N',ARowDim,AVal, ARowPtr, AColInd, uyrdvw(:,10), 
     &          RHS(1:ARowDim)
     &         )

            else
! u1 = A*y1
               call DCRSGEMV
     &         (
     &          'N', ARowDim, AVal, ARowPtr, AColInd, uyrdvw(:,3), 
     &          RHS(1:ARowDim)
     &         )
            endif

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
            if(PIMD%LPRECOND) then
! u1 = LP*A*y1
               call PrecondVect('N', PIMD%LP, RHS(1:ARowDim))
            endif

! APPLICATION DE LA PROJECTION
! u1 = PI(A*y1)
            call VectorProjection(PIMD%PI, RHS, PROJ)
            call DCOPY(ARowDim, PROJ, 1, uyrdvw(:,1), 1)

! v = u1 + beta*u2 + beta**2.0d0*v
            call DSCAL(ARowDim, beta*beta, uyrdvw(:,7),1)
            call DAXPY(ARowDim, beta, uyrdvw(:,2), 1, uyrdvw(:,7), 1)
            call DAXPY(ARowDim, 1.0d0, uyrdvw(:,1), 1, uyrdvw(:,7), 1)
         endif 
      enddo

! CETTE MANIERE DE FAIRE PERMET D'ECONOMISER PLUSIEURS MULTIPLICATIONS
! MATRICE VECTEUR
      if(PIMD%RPRECOND) then
! dx = RP*dx
         call PrecondVect('N', PIMD%RP, uyrdvw(:,9))
      endif

! x = x + dx
      call DAXPY(ARowDim, 1.0d0, uyrdvw(:,9), 1, x(1:ARowDim), 1)

! CALCUL DE Bt v = f - A(U0+Ub)     
! rhs = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! rhs  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)  

! Resolution et concatenation  x = [x v]
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(PIRowDim-ARowDim, PROJ(ARowDim+1:PIRowDim), 1, 
     &           x(ARowDim+1:PIRowDim), 1)  

! DESALLOCATION
      if(associated(uyrdvw)) then
         deallocate(uyrdvw)
      endif 
      nullify(uyrdvw)

      deallocate(RHS)
      nullify(RHS)

      deallocate(PROJ)
      nullify(PROJ)

! VERIFICATION DE LA CONVERGENCE
      if(tauSqrt > STOPTOL) then 
         err = FAILURE()
         call WriteErrMessage(err,'PTFQMR')
      else
         err = OK()
      endif

      return
      end subroutine PTFQMR
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PCGS
     &  (
     &   PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err
     &  )
      implicit none 
! ARGUMENTS
      type(ProjIterMethData), intent(inout)                 :: PIMD
      integer, intent(in)                                   :: ARowDim
      double precision, dimension(:), pointer, intent(in)   :: AVal
      integer, dimension(:), pointer, intent(in)            :: ARowPtr
      integer, dimension(:), pointer, intent(in)            :: AColInd
      double precision, dimension(:), intent(inout)         :: x
      double precision, dimension(:), intent(in)            :: b
      integer, intent(out)                                  :: err 

! VARIABLE(S)
      double precision, dimension(:,:), pointer  :: uprrhvqt    =>NULL()
      double precision, dimension(:), pointer   :: PROJ        =>NULL()
      double precision, dimension(:), pointer   :: RHS         =>NULL()
      double precision                           :: rho0        = 0.0d0
      double precision                           :: rho1        = 0.0d0
      double precision                           :: alpha       = 0.0d0
      double precision                           :: sigma       = 0.0d0
      double precision                           :: beta        = 0.0d0
      double precision                           :: nrm2r       = 0.0d0
      double precision                           :: STOPTOL     = 0.0d0
      double precision                           :: RTOL        = 0.0d0

      integer                                    :: k           = 0
      integer                                    :: PIRowDim

! uprrhv
! u  p  r  rh v  q  t  tmp
! 1  2  3  4  5  6  7  8

! FONCTION(S)
      double precision, external                :: DDOT
      double precision, external                :: DNRM2

! VERIFICATION(S)
      if(.not. PIMD%INITIALIZED) then
         err = FAILURE()
         call WriteErrMessage(err,'PCGS')
         return
      endif  

! ALLOCATION(S)
      PIRowDim = getProjectionDim(PIMD%PI)

      allocate(uprrhvqt(ARowDim,8), stat = err)
      if(err == 0) allocate(PROJ(PIRowDim), stat = err)
      if(err == 0) allocate(RHS(PIRowDim), stat = err)    
      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'PCGS')
         return
      endif

! INITIALISATION
! CALCUL DE B U1 = G DANS L'IMAGE DE B
      call DZEROS(ARowDim, RHS)
      call DCOPY
     &  (
     &  PIRowDim-ARowDim, b(ARowDim+1:PIRowDim), 1, 
     &  RHS(ARowDim+1:PIRowDim), 1
     &  )
      call VectorProjection(PIMD%PI, RHS, x)

      call DZEROS(PIRowDim-ARowDim, x(ARowDim+1:PIRowDim))
      call DZEROS(PIRowDim-ARowDim, RHS(ARowDim+1:PIRowDim))     
      
! CALCUL DE A U0 = F - A U1
! r = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! r  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
      if(PIMD%LPRECOND) then
! r = LP*(b-A*x) 
         call PrecondVect('N', PIMD%LP, RHS(1:ARowDim))
      endif

! APPLICATION DE LA PROJECTION
! r = PI(b-A*x)
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(ARowDim, PROJ, 1,  uprrhvqt(:,3), 1)

      STOPTOL = DNRM2(ARowDim,  uprrhvqt(:,3), 1)

! u  = r
      call DCOPY(ARowDim, uprrhvqt(:,3), 1, uprrhvqt(:,1), 1)

! p  = r
      call DCOPY(ARowDim, uprrhvqt(:,3), 1, uprrhvqt(:,2), 1)

! rh  = r
      call DCOPY(ARowDim, uprrhvqt(:,3), 1, uprrhvqt(:,4), 1)

! APPLICATION DU PRECONDITIONNEUR A DROITE
      if(PIMD%RPRECOND) then
! tmp = RP*r
         call DCOPY(ARowDim, uprrhvqt(:,3), 1, uprrhvqt(:,8), 1)
         call PrecondVect('N', PIMD%RP, uprrhvqt(:,8))
! v  = A*RP*r
         call DCRSGEMV
     &   (
     &    'N',ARowDim,AVal, ARowPtr, AColInd, uprrhvqt(:,8),
     &    RHS(1:ARowDim)
     &   )

      else
! v  = A*r
         call DCRSGEMV
     &   (
     &    'N',ARowDim,AVal, ARowPtr, AColInd, uprrhvqt(:,3),
     &    RHS(1:ARowDim)
     &   )
      endif 

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
      if(PIMD%LPRECOND) then
! v = LP*A*r
         call PrecondVect('N', PIMD%LP, RHS(1:ARowDim))
      endif

! APPLICATION DE LA PROJECTION
! v = PI(A*r)
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(ARowDim, PROJ, 1, uprrhvqt(:,5), 1)

! rho0 = <rh,r>
      rho0  = DDOT(ARowDim, uprrhvqt(:,4), 1, uprrhvqt(:,3), 1)
      k     = 0

      nrm2r = DNRM2(ARowDim, uprrhvqt(:,3), 1)

! TOTERANCE DYNAMIQUE
      RTOL    = MIN(PIMD%MAXTOL, SQRT(STOPTOL))
      STOPTOL = RTOL*STOPTOL
      STOPTOL = STOPTOL + PIMD%ATOL

      nrm2r = nrm2r + STOPTOL

! BOUCLE PRINCIPALE
      do while(k < PIMD%MAXITER .and. nrm2r > STOPTOL)
         k = k + 1
! sigma = <rh,v>
         sigma = DDOT(ARowDim, uprrhvqt(:,4), 1, uprrhvqt(:,5), 1)

         if(abs(rho0) <= LIMIT .or. abs(sigma) <= LIMIT) then
            err = FAILURE()
            call WriteErrMessage(err,'PCGS','BREAKDOWN')
            deallocate(uprrhvqt)
            nullify(uprrhvqt)
            deallocate(RHS)
            nullify(RHS)
            deallocate(PROJ)
            nullify(PROJ)
            return
         endif 

         alpha = rho0/sigma

! q = u - alpha*v
         call DCOPY(ARowDim, uprrhvqt(:,1), 1, uprrhvqt(:,6), 1)
         call DAXPY(ARowDim, -alpha, uprrhvqt(:,5), 1, uprrhvqt(:,6),1)

! t = u + q
         call DCOPY(ARowDim, uprrhvqt(:,1), 1, uprrhvqt(:,7), 1)
         call DAXPY(ARowDim, 1.0d0, uprrhvqt(:,6), 1, uprrhvqt(:,7), 1)


! APPLICATION DU PRECONDITIONNEUR A DROITE (IL EST BIEN PLACE)
         if(PIMD%RPRECOND) then
! tmp = RP*t 
            call DCOPY(ARowDim, uprrhvqt(:,7), 1, uprrhvqt(:,8), 1)
            call PrecondVect('N', PIMD%RP, uprrhvqt(:,8))
! x = x + alpha*RP*t
            call DAXPY(ARowDim, alpha, uprrhvqt(:,8), 1, x(1:ARowDim),1)
! u = A*RP*t
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, uprrhvqt(:,8),
     &       RHS(1:ARowDim)
     &      )

         else
! x = x + alpha*t
            call DAXPY(ARowDim, alpha, uprrhvqt(:,7), 1, x(1:ARowDim),1)
! u = A*t
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, uprrhvqt(:,7), 
     &       RHS(1:ARowDim)
     &      )
         endif

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
         if(PIMD%LPRECOND) then
! u = LP*A*t
            call PrecondVect('N', PIMD%LP, RHS(1:ARowDim))
         endif

! APPLICATION DE LA PROJECTION
! u = PI(A*t)
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(ARowDim, PROJ, 1, uprrhvqt(:,1), 1)

!r = r - alpha*u 
         call DAXPY(ARowDim,-alpha, uprrhvqt(:,1), 1, uprrhvqt(:,3), 1)

! rho1 = <rh,r>
         rho1  = DDOT(ARowDim, uprrhvqt(:,4), 1, uprrhvqt(:,3), 1)
         beta = rho1/rho0
         rho0 = rho1

! u = r + beta*q
         call DCOPY(ARowDim, uprrhvqt(:,3), 1, uprrhvqt(:,1), 1)
         call DAXPY(ARowDim, beta, uprrhvqt(:,6), 1, uprrhvqt(:,1), 1)

! p = u + beta*q + beta**2.0d0*p
         call DSCAL(ARowDim, beta*beta, uprrhvqt(:,2), 1)
         call DAXPY(ARowDim, beta, uprrhvqt(:,6), 1, uprrhvqt(:,2), 1)
         call DAXPY(ARowDim, 1.0d0, uprrhvqt(:,1), 1, uprrhvqt(:,2), 1)

! APPLICATION DU PRECONDITIONNEUR A DROITE
         if(PIMD%RPRECOND) then
! tmp = RP*p
            call DCOPY(ARowDim, uprrhvqt(:,2), 1, uprrhvqt(:,8), 1)
            call PrecondVect('N', PIMD%RP, uprrhvqt(:,8))
! v = A*RP*p
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, uprrhvqt(:,8), 
     &       RHS(1:ARowDim)
     &      )

         else
! v = A*p
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, uprrhvqt(:,2), 
     &       RHS(1:ARowDim)
     &      )
         endif

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
         if(PIMD%LPRECOND) then
! v = LP*A*p
            call PrecondVect('N', PIMD%LP, RHS(1:ARowDim))
         endif

! APPLICATION DE LA PROJECTION
! v = PI(A*p)
         call VectorProjection(PIMD%PI, RHS, PROJ)
         call DCOPY(ARowDim, PROJ, 1, uprrhvqt(:,5), 1)

         nrm2r = DNRM2(ARowDim, uprrhvqt(:,3), 1)

!      write(*,*) k, nrm2r
      enddo

! CALCUL DE Bt v = f - A(U0+Ub)     
! rhs = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! rhs  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)  
 
 ! Resolution et concatenation  x = [x v] 
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(PIRowDim-ARowDim, PROJ(ARowDim+1:PIRowDim), 1, 
     &           x(ARowDim+1:PIRowDim), 1)  

! DESALLOCATION 
      deallocate(uprrhvqt)
      nullify(uprrhvqt)

      deallocate(RHS)
      nullify(RHS)

      deallocate(PROJ)
      nullify(PROJ)

! VERIFICATION DE LA CONVERGENCE
      if(nrm2r > STOPTOL) then 
         err = FAILURE()
         call WriteErrMessage(err,'PCGS')
      else
         err = OK()
      endif

      return
      end subroutine PCGS
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PBICG
     &  (
     &   PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err
     &  )
      implicit none 
! ARGUMENTS
      type(ProjIterMethData), intent(inout)                 :: PIMD
      integer, intent(in)                                   :: ARowDim
      double precision, dimension(:), pointer, intent(in)   :: AVal
      integer, dimension(:), pointer, intent(in)            :: ARowPtr
      integer, dimension(:), pointer, intent(in)            :: AColInd
      double precision, dimension(:), intent(inout)         :: x
      double precision, dimension(:), intent(in)            :: b
      integer, intent(out)                                  :: err

! VARIABLE(S)
      double precision, dimension(:,:), pointer :: rrhpphv     =>NULL()
      double precision, dimension(:), pointer   :: PROJ        =>NULL()
      double precision, dimension(:), pointer   :: RHS         =>NULL()
      double precision                          :: rho0        = 0.0d0
      double precision                          :: rho1        = 0.0d0
      double precision                          :: phAp        = 0.0d0
      double precision                          :: alpha       = 0.0d0
      double precision                          :: beta        = 0.0d0
      double precision                          :: nrm2r       = 0.0d0
      double precision                          :: STOPTOL     = 0.0d0
      double precision                          :: RTOL        = 0.0d0

      integer                                   :: k           = 0
      integer                                   :: PIRowDim

! rrhpph
! r  rh p  ph v  dx tmp
! 1  2  3  4  5  6  7

! FONCTION(S)
      double precision, external                :: DDOT
      double precision, external                :: DNRM2

! VERIFICATION(S)
      if(.not. PIMD%INITIALIZED) then
         err = FAILURE()
         call WriteErrMessage(err,'PBICG')
         return
      endif 

! ALLOCATION(S)
      PIRowDim = getProjectionDim(PIMD%PI)

      allocate(rrhpphv(ARowDim,7), stat = err)
      if(err == 0) allocate(PROJ(PIRowDim), stat = err)
      if(err == 0) allocate(RHS(PIRowDim), stat = err)    
      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'PBICG')
         return
      endif

! INITIALISATION
! CALCUL DE B U1 = G DANS L'IMAGE DE B
      call DZEROS(ARowDim, RHS)
      call DCOPY
     &  (
     &  PIRowDim-ARowDim, b(ARowDim+1:PIRowDim), 1, 
     &  RHS(ARowDim+1:PIRowDim), 1
     &  )
      call VectorProjection(PIMD%PI, RHS, x)

      call DZEROS(PIRowDim-ARowDim, x(ARowDim+1:PIRowDim))
      call DZEROS(PIRowDim-ARowDim, RHS(ARowDim+1:PIRowDim))     
      
! CALCUL DE A U0 = F - A U1
! r = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! r  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
      if(PIMD%LPRECOND) then
! r = LP*(b-A*x)
         call PrecondVect('N', PIMD%LP, RHS(1:ARowDim))
      endif

! APPLICATION DE LA PROJECTION
! r = PI(b-A*x)
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(ARowDim, PROJ, 1, rrhpphv(:,1), 1)

      STOPTOL = DNRM2(ARowDim, rrhpphv(:,1), 1)

! rh  = r
      call DCOPY(ARowDim, rrhpphv(:,1), 1, rrhpphv(:,2), 1)

! p  = 0.0d0
      call DZEROS(ARowDim, rrhpphv(:,3))

! ph  = 0.0d0
      call DZEROS(ARowDim, rrhpphv(:,4))

! dx  = 0.0d0
      call DZEROS(ARowDim, rrhpphv(:,6))

      rho0  = 1.0d0
      k     = 0

      nrm2r = DNRM2(ARowDim, rrhpphv(:,1), 1)

! TOTERANCE DYNAMIQUE
      RTOL    = MIN(PIMD%MAXTOL, SQRT(STOPTOL))
      STOPTOL = RTOL*STOPTOL
      STOPTOL = STOPTOL + PIMD%ATOL

      nrm2r = nrm2r + STOPTOL

! BOUCLE PRINCIPALE
      do while(k < PIMD%MAXITER .and. nrm2r > STOPTOL)
         k     = k + 1

         if(abs(rho0) <= LIMIT) then
            err = FAILURE()
            call WriteErrMessage(err,'PBICG','BREAKDOWN')
            deallocate(rrhpphv)
            nullify(rrhpphv)
            deallocate(RHS)
            nullify(RHS)
            deallocate(PROJ)
            nullify(PROJ)
            return
         endif 

! rho1 = <rh,r>
         rho1 = DDOT(ARowDim, rrhpphv(:,2), 1, rrhpphv(:,1), 1)
         beta = rho1/rho0
         rho0 = rho1

! p = r + beta*p
         call DSCAL(ARowDim, beta, rrhpphv(:,3),1)
         call DAXPY(ARowDim, 1.0d0, rrhpphv(:,1), 1, rrhpphv(:,3),1)

! ph = rh + beta*ph
         call DSCAL(ARowDim, beta, rrhpphv(:,4),1)
         call DAXPY(ARowDim, 1.0d0, rrhpphv(:,2), 1, rrhpphv(:,4), 1)

! APPLICATION DU PRECONDITIONNEUR A DROITE
         if(PIMD%RPRECOND) then
! tmp = RP*p
            call DCOPY(ARowDim, rrhpphv(:,3), 1, rrhpphv(:,7), 1)
            call PrecondVect('N', PIMD%RP, rrhpphv(:,7))

! v = A*RP*p
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, rrhpphv(:,7),
     &       RHS(1:ARowDim)
     &      )

         else
! v = A*p
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, rrhpphv(:,3),
     &       RHS(1:ARowDim)
     &      )
         endif

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
         if(PIMD%LPRECOND) then
! v = LP*A*p
            call PrecondVect('N', PIMD%LP,  RHS(1:ARowDim))
         endif

! APPLICATION DE LA PROJECTION
! V = PI(A*p)
         call VectorProjection(PIMD%PI, RHS, PROJ)
         call DCOPY(ARowDim, PROJ, 1, rrhpphv(:,5), 1)

! ph'*A*p = <ph,v>
         phAp = DDOT(ARowDim, rrhpphv(:,4), 1, rrhpphv(:,5), 1)

         if(abs(phAp) <= LIMIT) then
            err = FAILURE()
            call WriteErrMessage(err,'PBICG','BREAKDOWN')
            deallocate(rrhpphv)
            nullify(rrhpphv)
            deallocate(RHS)
            nullify(RHS)
            deallocate(PROJ)
            nullify(PROJ)
            return
         endif

         alpha = rho1/phAp

! dx = dx + alpha*p
         call DAXPY(ARowDim, alpha, rrhpphv(:,3), 1, rrhpphv(:,6), 1)

! r = r - alpha*v
         call DAXPY(ARowDim, -alpha, rrhpphv(:,5), 1, rrhpphv(:,1), 1)

! APPLICATION DU PRECONDITIONNEUR A GAUCHE (ON EST TRANSPOSE)
         if(PIMD%LPRECOND) then
! tmp = LPt*ph
            call DCOPY(ARowDim, rrhpphv(:,4), 1, rrhpphv(:,7), 1)
            call PrecondVect('T', PIMD%LP, rrhpphv(:,7))

! v = At*LPt*ph
            call DCRSGEMV
     &      (
     &       'T',ARowDim,AVal, ARowPtr, AColInd, rrhpphv(:,7),
     &        RHS(1:ARowDim)
     &      )
         else
! v = At*ph
            call DCRSGEMV
     &      (
     &       'T',ARowDim,AVal, ARowPtr, AColInd, rrhpphv(:,4), 
     &        RHS(1:ARowDim)
     &      )
         endif

! APPLICATION DU PRECONDITIONNEUR A DROITE (ON EST TRANSPOSE)
         if(PIMD%RPRECOND) then
! v = RPt*At*ph 
            call PrecondVect('T', PIMD%RP, RHS(1:ARowDim))
         endif

! APPLICATION DE LA PROJECTION
! v = PI(At*ph)
         call VectorProjection(PIMD%PI, RHS, PROJ)
         call DCOPY(ARowDim, PROJ, 1, rrhpphv(:,5), 1)

! rh = rh - alpha*v
         call DAXPY(ARowDim, -alpha, rrhpphv(:,5), 1, rrhpphv(:,2), 1)

         nrm2r = DNRM2(ARowDim, rrhpphv(:,1), 1)
      enddo
 
! APPLICATION DU PRECONDITIONNEUR A DROITE
      if(PIMD%RPRECOND) then
! dx = RP*dx
         call PrecondVect('N', PIMD%RP, rrhpphv(:,6))
      endif

! x = x + dx
      call DAXPY(ARowDim, 1.0d0, rrhpphv(:,6), 1, x(1:ARowDim), 1)

! CALCUL DE Bt v = f - A(U0+Ub)     
! rhs = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! rhs  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)  
 
 ! Resolution et concatenation  x = [x v] 
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(PIRowDim-ARowDim, PROJ(ARowDim+1:PIRowDim), 1, 
     &           x(ARowDim+1:PIRowDim), 1)  

! DESALLOCATION
      deallocate(rrhpphv)
      nullify(rrhpphv)

      deallocate(RHS)
      nullify(RHS)

      deallocate(PROJ)
      nullify(PROJ)

! VERIFICATION DE LA CONVERGENCE
      if(nrm2r > STOPTOL) then 
         err = FAILURE()
         call WriteErrMessage(err,'PBICG')
      else
         err = OK()
      endif

      return
      end subroutine PBICG
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PCG
     &  (
     &   PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err
     &  )
      implicit none 
! ARGUMENTS
      type(ProjIterMethData), intent(inout)                 :: PIMD
      integer, intent(in)                                   :: ARowDim
      double precision, dimension(:), pointer, intent(in)   :: AVal
      integer, dimension(:), pointer, intent(in)            :: ARowPtr
      integer, dimension(:), pointer, intent(in)            :: AColInd
      double precision, dimension(:), intent(inout)         :: x
      double precision, dimension(:), intent(in)            :: b
      integer, intent(out)                                  :: err

! VARIABLE(S)
      double precision, dimension(:,:), pointer :: rpw         =>NULL()
      double precision, dimension(:), pointer   :: PROJ        =>NULL()
      double precision, dimension(:), pointer   :: RHS         =>NULL()
      double precision                          :: rho0        = 0.0d0
      double precision                          :: rho1        = 0.0d0
      double precision                          :: pAp         = 0.0d0
      double precision                          :: alpha       = 0.0d0
      double precision                          :: beta        = 0.0d0
      double precision                          :: nrm2r       = 0.0d0
      double precision                          :: STOPTOL     = 0.0d0
      double precision                          :: RTOL        = 0.0d0
     
      integer                                   :: k           = 0
      integer                                   :: PIRowDim

! rpw
! r  p  w 
! 1  2  3

! FONCTION(S)
      double precision, external                :: DDOT
      double precision, external                :: DNRM2

! VERIFICATION(S)
      if(.not. PIMD%INITIALIZED) then
         err = FAILURE()
         call WriteErrMessage(err,'PCG')
         return
      endif 

! ALLOCATION(S)
      PIRowDim = getProjectionDim(PIMD%PI)

      allocate(rpw(ARowDim,3), stat = err)
      if(err == 0) allocate(PROJ(PIRowDim), stat = err)
      if(err == 0) allocate(RHS(PIRowDim), stat = err)    
      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'PCG')
         return
      endif

! INITIALISATION
! CALCUL DE B U1 = G DANS L'IMAGE DE B
      call DZEROS(ARowDim, RHS)
      call DCOPY
     &  (
     &  PIRowDim-ARowDim, b(ARowDim+1:PIRowDim), 1, 
     &  RHS(ARowDim+1:PIRowDim), 1
     &  )
      call VectorProjection(PIMD%PI, RHS, x)

      call DZEROS(PIRowDim-ARowDim, x(ARowDim+1:PIRowDim))
      call DZEROS(PIRowDim-ARowDim, RHS(ARowDim+1:PIRowDim))      
      
! CALCUL DE A U0 = F - A U1
! r = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! r  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)

! APPLICATION DE LA PROJECTION
! r = PI(b-A*x)
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(ARowDim, PROJ, 1, rpw(:,1), 1)

! p = r
      call DCOPY(ARowDim, rpw(:,1), 1, rpw(:,2), 1)

! rho1 = <r,r>
      rho0  = DDOT(ARowDim, rpw(:,1), 1, rpw(:,1), 1)

! TOTERANCE DYNAMIQUE
      STOPTOL = SQRT(rho0)
      RTOL    = MIN(PIMD%MAXTOL, SQRT(STOPTOL))
      STOPTOL = RTOL*STOPTOL
      STOPTOL = STOPTOL + PIMD%ATOL

      nrm2r = SQRT(rho0) + STOPTOL

      k = 0
! BOUCLE PRINCIPALE
      do while(k < PIMD%MAXITER .and. nrm2r > STOPTOL)
         k = k + 1

! w =A*p
         call DCRSGEMV
     &   (
     &    'N',ARowDim,AVal, ARowPtr, AColInd, rpw(:,2), RHS
     &   )

! APPLICATION DE LA PROJECTION
! w = PI(A*p)
         call VectorProjection(PIMD%PI, RHS, PROJ)
         call DCOPY(ARowDim, PROJ, 1, rpw(:,3), 1)

! alpha = rho0/pAp
         pAp = DDOT(ARowDim, rpw(:,2), 1, rpw(:,3), 1)

         if(abs(pAp) <= LIMIT) then
            err = FAILURE()
            deallocate(rpw)
            nullify(rpw)
            return
         endif 

         alpha = rho0/pAp

! x = x + alpha*p
         call DAXPY(ARowDim, alpha, rpw(:,2), 1, x(1:ARowDim), 1)

! r = r - alpha*w
         call DAXPY(ARowDim, -alpha, rpw(:,3), 1, rpw(:,1), 1)

         rho1  = DDOT(ARowDim, rpw(:,1), 1, rpw(:,1), 1)
         beta  = rho1/rho0
         rho0  = rho1

! p = r + beta*p
         call DSCAL(ARowDim, beta, rpw(:,2), 1)
         call DAXPY(ARowDim, 1.0d0, rpw(:,1), 1, rpw(:,2), 1)


         nrm2r = SQRT(rho0)

!      write(*,*) k, nrm2r
      enddo

! CALCUL DE Bt v = f - A(U0+Ub)     
! rhs = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! rhs  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)  
 
 ! Resolution et concatenation  x = [x v] 
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(PIRowDim-ARowDim, PROJ(ARowDim+1:PIRowDim), 1, 
     &           x(ARowDim+1:PIRowDim), 1) 

! DESALLOCATION
      deallocate(rpw)
      nullify(rpw)

      deallocate(RHS)
      nullify(RHS)

      deallocate(PROJ)
      nullify(PROJ)

! VERIFICATION DE LA CONVERGENCE
      if(nrm2r > STOPTOL) then 
         err = FAILURE()
         call WriteErrMessage(err,'CG')
      else
         err = OK()
      endif

      return 
      end subroutine PCG
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PSYMMLQ
     &  (
     &   PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err
     &  )
      implicit none 
! ARGUMENTS
      type(ProjIterMethData), intent(inout)                 :: PIMD
      integer, intent(in)                                   :: ARowDim
      double precision, dimension(:), pointer, intent(in)   :: AVal
      integer, dimension(:), pointer, intent(in)            :: ARowPtr
      integer, dimension(:), pointer, intent(in)            :: AColInd
      double precision, dimension(:), intent(inout)         :: x
      double precision, dimension(:), intent(in)            :: b
      integer, intent(out)                                  :: err

! VARIABLE(S)
      double precision, dimension(:,:), pointer :: vwdx        =>NULL()
      double precision, dimension(:), pointer   :: PROJ        =>NULL()
      double precision, dimension(:), pointer   :: RHS         =>NULL()
      double precision                          :: rho         = 0.0d0
      double precision                          :: b0          = 0.0d0
      double precision                          :: b1          = 0.0d0
      double precision                          :: c           = 0.0d0
      double precision                          :: s           = 0.0d0
      double precision                          :: nrm2        = 0.0d0
      double precision                          :: g0          = 0.0d0
      double precision                          :: g1          = 0.0d0
      double precision                          :: g2          = 0.0d0
      double precision                          :: a0          = 0.0d0
      double precision                          :: a1          = 0.0d0
      double precision                          :: l0          = 0.0d0
      double precision                          :: l1          = 0.0d0
      double precision                          :: l2          = 0.0d0
      double precision                          :: nrminfx     = 0.0d0
      double precision                          :: STOPTOL     = 0.0d0
      double precision                          :: RTOL        = 0.0d0
     
      integer                                   :: k           = 0
      integer                                   :: PIRowDim    = 0 

! rpw
! v0 v1 v2 w  dx 
! 1  2  3  4  5  

! FONCTION(S)
      double precision, external                :: DDOT
      double precision, external                :: DNRM2

! VERIFICATION(S)
      if(.not. PIMD%INITIALIZED) then
         err = FAILURE()
         call WriteErrMessage(err,'PSYMMLQ')
         return
      endif 

! ALLOCATION(S)
      PIRowDim = getProjectionDim(PIMD%PI)
      
      allocate(vwdx(ARowDim,5), stat = err)
      if(err == 0) allocate(PROJ(PIRowDim), stat = err)
      if(err == 0) allocate(RHS(PIRowDim), stat = err) 
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'PSYMMLQ')
         return
      endif

! INITIALISATION
! CALCUL DE B U1 = G DANS L'IMAGE DE B
      call DZEROS(ARowDim, RHS)
      call DCOPY
     &  (
     &  PIRowDim-ARowDim, b(ARowDim+1:PIRowDim), 1, 
     &  RHS(ARowDim+1:PIRowDim), 1
     &  )
      call VectorProjection(PIMD%PI, RHS, x)

      call DZEROS(PIRowDim-ARowDim, x(ARowDim+1:PIRowDim))
      call DZEROS(PIRowDim-ARowDim, RHS(ARowDim+1:PIRowDim))      
      
! CALCUL DE A U0 = F - A U1
! r = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! r  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)

! APPLICATION DE LA PROJECTION
! r = PI(b-A*x)
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(ARowDim, PROJ, 1, vwdx(:,2), 1)
      
      rho = DNRM2(ARowDim, vwdx(:,2), 1)
      if(rho <= LIMIT) then
         err = FAILURE()
         call WriteErrMessage(err,'CG','BREAKDOWN')
         deallocate(vwdx)
         nullify(vwdx)
         return
      endif 
      
! v1 = v1/rho
      call DSCAL(ARowDim, 1.0d0/rho, vwdx(:,2), 1)
      
      b0   =  0.0d0
      b1   =  0.0d0
      c    = -1.0d0
      s    =  0.0 
      nrm2 =  rho 
      g0   =  0.0d0
      g1   =  0.0d0
      g2   =  rho 
      a0   =  0.0d0
      a1   =  0.0d0
      l0   =  0.0d0
      l1   =  0.0d0
      l2   =  0.0d0

! v0  = 0;
      call DZEROS(ARowDim, vwdx(:,1))
      
! v2  = 0;
      call DZEROS(ARowDim, vwdx(:,3))
      
! w   = v1;
      call DCOPY(ARowDim, vwdx(:,2), 1, vwdx(:,4), 1)

! dx  = 0;
      call DZEROS(ARowDim, vwdx(:,5))
      
! TOTERANCE DYNAMIQUE
      STOPTOL = nrm2
      RTOL    = MIN(PIMD%MAXTOL, SQRT(STOPTOL))
      STOPTOL = RTOL*STOPTOL
      STOPTOL = STOPTOL + PIMD%ATOL

      nrm2 = nrm2 + STOPTOL

      k = 0
! BOUCLE PRINCIPALE
      do while(k < PIMD%MAXITER .and. nrm2 > STOPTOL)
         k = k + 1

! v2  = A*v1 - b0*v0;
         call DCRSGEMV
     &   (
     &    'N',ARowDim,AVal, ARowPtr, AColInd, vwdx(:,2), RHS
     &   )

! APPLICATION DE LA PROJECTION
         call VectorProjection(PIMD%PI, RHS, PROJ)
         call DCOPY(ARowDim, PROJ, 1, vwdx(:,3), 1)

         call DAXPY(ARowDim, -b0, vwdx(:,1), 1, vwdx(:,3), 1)

! a0  = v1'*v2;
         a0 = DDOT(ARowDim, vwdx(:,2), 1, vwdx(:,3), 1)
         
! v2  = v2 - a0*v1;
         call DAXPY(ARowDim, -a0, vwdx(:,2), 1, vwdx(:,3), 1)
         
! b0 = norm(v2,2);        
         b0  = DNRM2(ARowDim, vwdx(:,3), 1)
         if(b0 <= LIMIT) then
            err = FAILURE()
            call WriteErrMessage(err,'CG','BREAKDOWN')
            deallocate(vwdx)
            nullify(vwdx)
            return
         endif 
         
! v0  = v1;
         call DCOPY(ARowDim, vwdx(:,2), 1, vwdx(:,1), 1)
         
! v1  = v2/b0;
         call DCOPY(ARowDim, vwdx(:,3), 1, vwdx(:,2), 1)
         call DSCAL(ARowDim, 1.0d0/b0, vwdx(:,2), 1)

         l1  = s*a0 - c*b1
         l2  = s*b0
         a1  = -s*b1 - c*a0
         b1  = c*b0
         l0  = DSQRT(a1**2.0d0 + b0**2.0d0)
         if(l0 <= LIMIT) then
            err = FAILURE()
            call WriteErrMessage(err,'CG','BREAKDOWN')
            deallocate(vwdx)
            nullify(vwdx)
            return
         endif 
         
         c   = a1/l0
         s   = b0/l0
         g1  = g2 - l1*g0
         g2  = -l2*g0
         g0  = g1/l0
         
! dx  = dx + g0*c*w + g0*s*v1
         call DAXPY(ARowDim, g0*c, vwdx(:,4), 1, vwdx(:,5), 1)
         call DAXPY(ARowDim, g0*s, vwdx(:,2), 1, vwdx(:,5), 1)
         
! w   = s*w - c*v1
         call DSCAL(ARowDim, s, vwdx(:,4), 1)
         call DAXPY(ARowDim, -1.0d0*c, vwdx(:,2), 1, vwdx(:,4), 1)
         
         nrm2  = DSQRT(g1**2.0d0 + g2**2.0d0) 
      enddo
      
! x = x + dx
      call DAXPY(ARowDim, 1.0d0, vwdx(:,5), 1, x(1:ARowDim), 1)

! CALCUL DE Bt v = f - A(U0+Ub)     
! rhs = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! rhs  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)  
 
 ! Resolution et concatenation  x = [x v] 
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(PIRowDim-ARowDim, PROJ(ARowDim+1:PIRowDim), 1, 
     &           x(ARowDim+1:PIRowDim), 1) 

! DESALLOCATION
      deallocate(vwdx)
      nullify(vwdx)

      deallocate(RHS)
      nullify(RHS)

      deallocate(PROJ)
      nullify(PROJ)

! VERIFICATION DE LA CONVERGENCE
      if(nrm2 > STOPTOL) then 
         err = FAILURE()
         call WriteErrMessage(err,'PSYMMLQ')
      else
         err = OK()
      endif

      return 
      end subroutine PSYMMLQ      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PBICGSTAB
     &  (
     &   PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err
     &  )
      implicit none 
! ARGUMENTS
      type(ProjIterMethData), intent(inout)                 :: PIMD
      integer, intent(in)                                   :: ARowDim
      double precision, dimension(:), pointer, intent(in)   :: AVal
      integer, dimension(:), pointer, intent(in)            :: ARowPtr
      integer, dimension(:), pointer, intent(in)            :: AColInd
      double precision, dimension(:), intent(inout)         :: x
      double precision, dimension(:), intent(in)            :: b
      integer, intent(out)                                  :: err

! VARIABLE(S)
      double precision, dimension(:,:), pointer :: rrhpvst     =>NULL()
      double precision, dimension(:), pointer   :: PROJ        =>NULL()
      double precision, dimension(:), pointer   :: RHS         =>NULL()
      double precision                          :: rho0        = 0.0d0
      double precision                          :: rho1        = 0.0d0
      double precision                          :: rhAp        = 0.0d0
      double precision                          :: alpha       = 0.0d0
      double precision                          :: omega       = 0.0d0
      double precision                          :: beta        = 0.0d0
      double precision                          :: nrm2r       = 0.0d0
      double precision                          :: ts          = 0.0d0
      double precision                          :: tt          = 0.0d0
      double precision                          :: STOPTOL     = 0.0d0
      double precision                          :: RTOL        = 0.0d0

      integer                                   :: k           = 0
      integer                                   :: PIRowDim

! rrhpph
! r  rh p  v  s  t  dx tmp
! 1  2  3  4  5  6  7  8

! FONCTION(S)
      double precision                           :: DDOT
      double precision                           :: DNRM2
      external                                   :: DDOT
      external                                   :: DNRM2

! VERIFICATION(S)
      if(.not. PIMD%INITIALIZED) then
         err = FAILURE()
         call WriteErrMessage(err,'PBICGSTAB')
         return
      endif 

! ALLOCATION(S)
      PIRowDim = getProjectionDim(PIMD%PI)

      allocate(rrhpvst(ARowDim,8), stat = err)
      if(err == 0) allocate(PROJ(PIRowDim), stat = err)
      if(err == 0) allocate(RHS(PIRowDim), stat = err)    
      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'PBICGSTAB')
         return
      endif

! INITIALISATION
! CALCUL DE B U1 = G DANS L'IMAGE DE B
      call DZEROS(ARowDim, RHS)
      call DCOPY
     &  (
     &  PIRowDim-ARowDim, b(ARowDim+1:PIRowDim), 1, 
     &  RHS(ARowDim+1:PIRowDim), 1
     &  )
      call VectorProjection(PIMD%PI, RHS, x)

      call DZEROS(PIRowDim-ARowDim, x(ARowDim+1:PIRowDim))
      call DZEROS(PIRowDim-ARowDim, RHS(ARowDim+1:PIRowDim))  
      
! CALCUL DE A U0 = F - A U1
! r = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! r  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
      if(PIMD%LPRECOND) then
! r = LP*(b-Ax)
         call PrecondVect('N', PIMD%LP,  RHS(1:ARowDim))
      endif

! APPLICATION DE LA PROJECTION
! r = PI(b-A*x)
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(ARowDim, PROJ, 1, rrhpvst(:,1), 1)

      STOPTOL = DNRM2(ARowDim, rrhpvst(:,1), 1)

! rh  = r
      call DCOPY(ARowDim, rrhpvst(:,1), 1, rrhpvst(:,2), 1)

! p  = 0.0d0
      call DZEROS(ARowDim, rrhpvst(:,3))

! v  = 0.0d0
      call DZEROS(ARowDim, rrhpvst(:,4))

! dx = 0.0d0
      call DZEROS(ARowDim, rrhpvst(:,7))

! rho1 = <rh, r>
      rho1 = DDOT(ARowDim, rrhpvst(:,2), 1, rrhpvst(:,1), 1)

      rho0  = 1.0d0
      alpha = 1.0d0
      omega = 1.0d0
      k     = 0

      nrm2r = DNRM2(ARowDim, rrhpvst(:,1), 1)

! TOTERANCE DYNAMIQUE
      RTOL    = MIN(PIMD%MAXTOL, SQRT(STOPTOL))
      STOPTOL = RTOL*STOPTOL
      STOPTOL = STOPTOL + PIMD%ATOL

      nrm2r = nrm2r + STOPTOL

! BOUCLE PRINCIPALE
      do while(k < PIMD%MAXITER .and. nrm2r > STOPTOL)
         k     = k + 1

         if(abs(rho0) <= LIMIT .or. abs(omega) <= LIMIT) then
            err = FAILURE()
            call WriteErrMessage(err,'BICGSTAB','BREAKDOWN')
            deallocate(rrhpvst)
            nullify(rrhpvst)
            deallocate(RHS)
            nullify(RHS)
            deallocate(PROJ)
            nullify(PROJ)
            return
         endif 

         beta = (rho1/rho0)*(alpha/omega)

! p = r + beta*(p - omega*v)
         call DAXPY(ARowDim, -omega, rrhpvst(:,4), 1, rrhpvst(:,3),1)
         call DSCAL(ARowDim, beta, rrhpvst(:,3), 1)
         call DAXPY(ARowDim, 1.0d0, rrhpvst(:,1), 1, rrhpvst(:,3),1)

! APPLICATION DU PRECONDITIONNEUR A DROITE
         if(PIMD%RPRECOND) then
! tmp = RP*p
            call DCOPY(ARowDim, rrhpvst(:,3), 1, rrhpvst(:,8), 1)
            call PrecondVect('N', PIMD%RP, rrhpvst(:,8))
! v = A*RP*p
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, rrhpvst(:,8),
     &       RHS(1:ARowDim)
     &      )

         else
! v = A*p
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, rrhpvst(:,3),
     &       RHS(1:ARowDim)
     &      )
         endif

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
         if(PIMD%LPRECOND) then
! v = LP*A*p
            call PrecondVect('N', PIMD%LP,  RHS(1:ARowDim))
         endif

! APPLICATION DE LA PROJECTION
! V = PI(A*p)
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(ARowDim, PROJ, 1, rrhpvst(:,4), 1)

! rh'*A*p = <rh,v>
         rhAp = DDOT(ARowDim, rrhpvst(:,2), 1, rrhpvst(:,4), 1)

         if(abs(rhAp) <= LIMIT) then
            err = FAILURE()
            call WriteErrMessage(err,'BICGSTAB','BREAKDOWN')
            deallocate(rrhpvst)
            nullify(rrhpvst)
            deallocate(RHS)
            nullify(RHS)
            deallocate(PROJ)
            nullify(PROJ)
            return
         endif 

         alpha = rho1/rhAp

! s = r - alpha*v
         call DCOPY(ARowDim, rrhpvst(:,1), 1, rrhpvst(:,5), 1)
         call DAXPY(ARowDim, -alpha, rrhpvst(:,4), 1, rrhpvst(:,5), 1)

! APPLICATION DU PRECONDITIONNEUR A DROITE
         if(PIMD%RPRECOND) then
! tmp = RP*s
            call DCOPY(ARowDim, rrhpvst(:,5), 1, rrhpvst(:,8), 1)
            call PrecondVect('N', PIMD%RP, rrhpvst(:,8))
! t = A*RP*s
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, rrhpvst(:,8), 
     &       RHS(1:ARowDim)
     &      )

         else
! t = A*s
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, rrhpvst(:,5), 
     &       RHS(1:ARowDim)
     &      )
         endif

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
         if(PIMD%LPRECOND) then
! t = LP*A*s
            call PrecondVect('N', PIMD%LP,  RHS(1:ARowDim))
         endif

! APPLICATION DE LA PROJECTION
! t = PI(A*s)
         call VectorProjection(PIMD%PI, RHS, PROJ)
         call DCOPY(ARowDim, PROJ, 1, rrhpvst(:,6), 1)

! omega = t*s/||s||
         ts    = DDOT(ARowDim, rrhpvst(:,6), 1, rrhpvst(:,5), 1)
         tt    = DDOT(ARowDim, rrhpvst(:,6), 1, rrhpvst(:,6), 1)
         omega = ts/tt

! rho1 = -omega*<rh,t>
         rho0 = rho1
         rho1 = DDOT(ARowDim, rrhpvst(:,2), 1, rrhpvst(:,6), 1)
         rho1 = -omega*rho1

! dx = alpha*p + omega*s
! dx = dx + alpha*p
         call DAXPY(ARowDim, alpha, rrhpvst(:,3), 1, rrhpvst(:,7), 1)

! dx = dx + omega*s
         call DAXPY(ARowDim, omega, rrhpvst(:,5), 1, rrhpvst(:,7), 1)

! r = s - omega*t
         call DCOPY(ARowDim, rrhpvst(:,5), 1, rrhpvst(:,1), 1)
         call DAXPY(ARowDim, -omega, rrhpvst(:,6), 1, rrhpvst(:,1), 1)

         nrm2r = DNRM2(ARowDim, rrhpvst(:,1), 1)
      enddo

! APPLICATION DU PRECONDITIONNEUR A DROITE
      if(PIMD%RPRECOND) then
! dx = RP*dx
         call PrecondVect('N', PIMD%RP, rrhpvst(:,7))
      endif

! x = x + dx
      call DAXPY(ARowDim, 1.0d0, rrhpvst(:,7), 1, x(1:ARowDim), 1)

! CALCUL DE Bt v = f - A(U0+Ub)     
! rhs = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! rhs  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)  
 
 ! Resolution et concatenation  x = [x v] 
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(PIRowDim-ARowDim, PROJ(ARowDim+1:PIRowDim), 1, 
     &           x(ARowDim+1:PIRowDim), 1) 

! DESALLOCATION
      deallocate(rrhpvst)
      nullify(rrhpvst)

      deallocate(RHS)
      nullify(RHS)

      deallocate(PROJ)
      nullify(PROJ)

! VERIFICATION DE LA CONVERGENCE
      if(nrm2r > STOPTOL) then 
         err = FAILURE()
         call WriteErrMessage(err,'BICGSTAB')
      else
         err = OK()
      endif

      return 
      end subroutine PBICGSTAB
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PBICGSTAB2
     &  (
     &  PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err
     &  )
      implicit none 
! ARGUMENTS
      type(ProjIterMethData), intent(inout)                 :: PIMD
      integer, intent(in)                                   :: ARowDim
      double precision, dimension(:), pointer, intent(in)   :: AVal
      integer, dimension(:), pointer, intent(in)            :: ARowPtr
      integer, dimension(:), pointer, intent(in)            :: AColInd
      double precision, dimension(:), intent(inout)         :: x
      double precision, dimension(:), intent(in)            :: b
      integer, intent(out)                                  :: err

! VARIABLE(S)
      double precision, dimension(:,:), pointer :: rstuvwdx    =>NULL()
      double precision, dimension(:), pointer   :: PROJ        =>NULL()
      double precision, dimension(:), pointer   :: RHS         =>NULL()
      double precision                          :: rho0        = 0.0d0
      double precision                          :: rho1        = 0.0d0
      double precision                          :: alpha       = 0.0d0
      double precision                          :: beta        = 0.0d0
      double precision                          :: nu          = 0.0d0
      double precision                          :: mu          = 0.0d0
      double precision                          :: gamma       = 0.0d0
      double precision                          :: tau         = 0.0d0
      double precision                          :: omega1      = 0.0d0
      double precision                          :: omega2      = 0.0d0
      double precision                          :: nrm2r       = 0.0d0
      double precision                          :: STOPTOL     = 0.0d0
      double precision                          :: RTOL        = 0.0d0

      integer                                   :: k           = 0
      integer                                   :: PIRowDim

! rstuvwdx
! r  rh ri s  t  u  v  w  dx dxi tmp
! 1  2  3  4  5  6  7  8  9  10  11

! FONCTION(S)
      double precision                           :: DDOT
      double precision                           :: DNRM2
      external                                   :: DDOT
      external                                   :: DNRM2

! VERIFICATION(S)
      if(.not. PIMD%INITIALIZED) then
         err = FAILURE()
         call WriteErrMessage(err,'BICGSTAB2')
         return
      endif 

! ALLOCATION(S)
      PIRowDim = getProjectionDim(PIMD%PI)

      allocate(rstuvwdx(ARowDim,11), stat = err)
      if(err == 0) allocate(PROJ(PIRowDim), stat = err)
      if(err == 0) allocate(RHS(PIRowDim), stat = err)    
      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'PBICGSTAB2')
         return
      endif

! INITIALISATION
! CALCUL DE B U1 = G DANS L'IMAGE DE B
      call DZEROS(ARowDim, RHS)
      call DCOPY
     &  (
     &  PIRowDim-ARowDim, b(ARowDim+1:PIRowDim), 1, 
     &  RHS(ARowDim+1:PIRowDim), 1
     &  )
      call VectorProjection(PIMD%PI, RHS, x)

      call DZEROS(PIRowDim-ARowDim, x(ARowDim+1:PIRowDim))
      call DZEROS(PIRowDim-ARowDim, RHS(ARowDim+1:PIRowDim))      
      
! CALCUL DE A U0 = F - A U1
! r = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! r  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
      if(PIMD%LPRECOND) then
! ri = LP*(b-Ax)
         call PrecondVect('N', PIMD%LP,  RHS(1:ARowDim))
      endif

! APPLICATION DE LA PROJECTION
! rI = PI(b-A*x)
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(ARowDim, PROJ, 1, rstuvwdx(:,3), 1)

      STOPTOL = DNRM2(ARowDim, rstuvwdx(:,3), 1)

! rh  = ri
      call DCOPY(ARowDim, rstuvwdx(:,3), 1, rstuvwdx(:,2), 1)

! u  = 0.0d0
      call DZEROS(ARowDim, rstuvwdx(:,6))

! dx = 0.0d0
      call DZEROS(ARowDim, rstuvwdx(:,9))

! dxi = 0.0d0
      call DZEROS(ARowDim, rstuvwdx(:,10))

      rho0   = 1.0d0
      alpha  = 0.0d0
      omega2 = 1.0d0
      k     = 0

      nrm2r = DNRM2(ARowDim, rstuvwdx(:,3), 1)

! TOTERANCE DYNAMIQUE
      RTOL    = MIN(PIMD%MAXTOL, SQRT(STOPTOL))
      STOPTOL = RTOL*STOPTOL
      STOPTOL = STOPTOL + PIMD%ATOL

      nrm2r = nrm2r + STOPTOL

! BOUCLE PRINCIPALE
      do while(k < PIMD%MAXITER .and. nrm2r > STOPTOL)
         k     = k + 1
         rho0  = -omega2*rho0

         if(abs(rho0) <= LIMIT) then
            err = FAILURE()
            call WriteErrMessage(err,'PBICGSTAB2','BREAKDOWN')
            deallocate(rstuvwdx)
            nullify(rstuvwdx)
            deallocate(RHS)
            nullify(RHS)
            deallocate(PROJ)
            nullify(PROJ)
            return
         endif 

! PAS IMPAIR EN BICG
! rho1 = <rh,ri>
         rho1 = DDOT(ARowDim,  rstuvwdx(:,2), 1, rstuvwdx(:,3),1)
         beta = alpha*rho1/rho0
         rho0 = rho1

! u = ri - beta*u
         call DSCAL(ARowDim, -beta, rstuvwdx(:,6), 1)
         call DAXPY(ARowDim, 1.0d0, rstuvwdx(:,3), 1, rstuvwdx(:,6),1)

! APPLICATION DU PRECONDITIONNEUR A DROITE
         if(PIMD%RPRECOND) then
! tmp = RP*u
            call DCOPY(ARowDim, rstuvwdx(:,6), 1, rstuvwdx(:,11), 1)
            call PrecondVect('N', PIMD%RP, rstuvwdx(:,11))
! v = A*RP*u
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, rstuvwdx(:,11),
     &       RHS(1:ARowDim)
     &      )

         else
! v = A*u
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, rstuvwdx(:,6),
     &       RHS(1:ARowDim)
     &      )
         endif

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
         if(PIMD%LPRECOND) then
! v = LP*A*u
            call PrecondVect('N', PIMD%LP,  RHS(1:ARowDim))
         endif

! APPLICATION DE LA PROJECTION
! v = PI(A*u)
         call VectorProjection(PIMD%PI, RHS, PROJ)
         call DCOPY(ARowDim, PROJ, 1, rstuvwdx(:,7), 1)

! gamma = <rh,v>
         gamma = DDOT(ARowDim, rstuvwdx(:,2), 1, rstuvwdx(:,7), 1)

         if(abs(gamma) <= LIMIT) then
            err = FAILURE()
            call WriteErrMessage(err,'PBICGSTAB2','BREAKDOWN')
            deallocate(rstuvwdx)
            nullify(rstuvwdx)
            return
         endif 

         alpha = rho0/gamma

! r = ri - alpha*v
         call DCOPY(ARowDim, rstuvwdx(:,3), 1, rstuvwdx(:,1), 1)
         call DAXPY(ARowDim, -alpha, rstuvwdx(:,7), 1, rstuvwdx(:,1), 1)

! APPLICATION DU PRECONDITIONNEUR A DROITE
         if(PIMD%RPRECOND) then
! tmp = RP*r
            call DCOPY(ARowDim, rstuvwdx(:,1), 1, rstuvwdx(:,11), 1)
            call PrecondVect('N', PIMD%RP, rstuvwdx(:,11))
! s = A*RP*r
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, rstuvwdx(:,11), 
     &       RHS(1:ARowDim)
     &      )

         else
! s = A*r
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, rstuvwdx(:,1), 
     &       RHS(1:ARowDim)
     &      )
         endif

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
         if(PIMD%LPRECOND) then
! s = LP*A*r
            call PrecondVect('N', PIMD%LP,  RHS(1:ARowDim))
         endif

! APPLICATION DE LA PROJECTION
! s = PI(A*r)
         call VectorProjection(PIMD%PI, RHS, PROJ)
         call DCOPY(ARowDim, PROJ, 1, rstuvwdx(:,4), 1)

! dx = dxi + alpha*u
         call DCOPY(ARowDim, rstuvwdx(:,10), 1, rstuvwdx(:,9), 1)
         call DAXPY(ARowDim, alpha, rstuvwdx(:,6), 1, rstuvwdx(:,9), 1)

! IMPAIR EN BICG
! rho1 = <rh,s>
         rho1 = DDOT(ARowDim,  rstuvwdx(:,2), 1, rstuvwdx(:,4),1)
         beta = alpha*rho1/rho0
         rho0 = rho1

! v = s - beta*v
         call DSCAL(ARowDim, -beta, rstuvwdx(:,7), 1)
         call DAXPY(ARowDim, 1.0d0, rstuvwdx(:,4), 1, rstuvwdx(:,7),1)

! APPLICATION DU PRECONDITIONNEUR A DROITE
         if(PIMD%RPRECOND) then
! tmp = RP*v
            call DCOPY(ARowDim, rstuvwdx(:,7), 1, rstuvwdx(:,11), 1)
            call PrecondVect('N', PIMD%RP, rstuvwdx(:,11))
! w = A*RP*v
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, rstuvwdx(:,11),
     &       RHS(1:ARowDim)
     &      )

         else
! w = A*v
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, rstuvwdx(:,7),
     &       RHS(1:ARowDim)
     &      )
         endif

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
         if(PIMD%LPRECOND) then
! w = LP*A*v
            call PrecondVect('N', PIMD%LP,  RHS(1:ARowDim))
         endif

! APPLICATION DE LA PROJECTION
! w = PI(A*v)
         call VectorProjection(PIMD%PI, RHS, PROJ)
         call DCOPY(ARowDim, PROJ, 1, rstuvwdx(:,8), 1)

! gamma = <rh,w>
         gamma = DDOT(ARowDim, rstuvwdx(:,2), 1, rstuvwdx(:,8), 1)

         if(abs(gamma) <= LIMIT) then
            err = FAILURE()
            call WriteErrMessage(err,'PBICGSTAB2','BREAKDOWN')
            deallocate(rstuvwdx)
            nullify(rstuvwdx)
            deallocate(RHS)
            nullify(RHS)
            deallocate(PROJ)
            nullify(PROJ)
            return
         endif 

         alpha = rho0/gamma

! u = r - beta*u
         call DSCAL(ARowDim, -beta, rstuvwdx(:,6), 1)
         call DAXPY(ARowDim, 1.0d0, rstuvwdx(:,1), 1, rstuvwdx(:,6), 1)

! r = r - alpha*v
         call DAXPY(ARowDim, -alpha, rstuvwdx(:,7), 1, rstuvwdx(:,1), 1)

! s = s - alpha*w
         call DAXPY(ARowDim, -alpha, rstuvwdx(:,8), 1, rstuvwdx(:,4), 1)

! APPLICATION DU PRECONDITIONNEUR A DROITE
         if(PIMD%RPRECOND) then
! tmp = RP*s
            call DCOPY(ARowDim, rstuvwdx(:,4), 1, rstuvwdx(:,11), 1)
            call PrecondVect('N', PIMD%RP, rstuvwdx(:,11))
! t = A*RP*s
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, rstuvwdx(:,11), 
     &       RHS(1:ARowDim)
     &      )

         else
! t = A*s
            call DCRSGEMV
     &      (
     &       'N',ARowDim,AVal, ARowPtr, AColInd, rstuvwdx(:,4), 
     &       RHS(1:ARowDim)
     &      )
         endif

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
         if(PIMD%LPRECOND) then
! t = LP*A*s
            call PrecondVect('N', PIMD%LP,  RHS(1:ARowDim))
         endif

! APPLICATION DE LA PROJECTION
! t = PI(A*s)
         call VectorProjection(PIMD%PI, RHS, PROJ)
         call DCOPY(ARowDim, PROJ, 1, rstuvwdx(:,5), 1)

! PARTIE GCR2
! omega1 = <r,s>
         omega1 = DDOT(ARowDim, rstuvwdx(:,1), 1, rstuvwdx(:,4), 1)
! omega2 = <r,t>
         omega2 = DDOT(ARowDim, rstuvwdx(:,1), 1, rstuvwdx(:,5), 1)
! mu = <s,s>
         mu     = DDOT(ARowDim, rstuvwdx(:,4), 1, rstuvwdx(:,4), 1)
! nu = <s,t>
         nu     = DDOT(ARowDim, rstuvwdx(:,4), 1, rstuvwdx(:,5), 1)
! tau = <t,t>  
         tau    = DDOT(ARowDim, rstuvwdx(:,5), 1, rstuvwdx(:,5), 1)

         tau    = tau - nu*nu/mu
         omega2 = (omega2 - nu*omega1/mu)/tau
         omega1 = (omega1 - nu*omega2)/mu

! dxi = dx + omega1*r + omega2*s + alpha*u
         call DCOPY(ARowDim, rstuvwdx(:,9), 1, rstuvwdx(:,10), 1)
         call DAXPY(ARowDim, omega1, rstuvwdx(:,1), 1,rstuvwdx(:,10), 1)
         call DAXPY(ARowDim, omega2, rstuvwdx(:,4), 1,rstuvwdx(:,10), 1)
         call DAXPY(ARowDim, alpha, rstuvwdx(:,6), 1, rstuvwdx(:,10), 1)

! ri = r - omega1*s - omega2*t
         call DCOPY(ARowDim, rstuvwdx(:,1), 1, rstuvwdx(:,3), 1)
         call DAXPY(ARowDim, -omega1, rstuvwdx(:,4), 1, rstuvwdx(:,3),1)
         call DAXPY(ARowDim, -omega2, rstuvwdx(:,5), 1, rstuvwdx(:,3),1)
         nrm2r = DNRM2(ARowDim, rstuvwdx(:,3), 1)
      
         if(nrm2r > STOPTOL) then
! u = u - omega1*v - omega2*w
            call DAXPY(ARowDim,-omega1,rstuvwdx(:,7), 1,rstuvwdx(:,6),1)
            call DAXPY(ARowDim,-omega2,rstuvwdx(:,8), 1,rstuvwdx(:,6),1)
         endif
      enddo

! APPLICATION DU PRECONDITIONNEUR A DROITE
      if(PIMD%RPRECOND) then
! dxi = RP*dxi
         call PrecondVect('N', PIMD%RP, rstuvwdx(:,10))
      endif

! x = x + dxi
      call DAXPY(ARowDim, 1.0d0, rstuvwdx(:,10), 1, x(1:ARowDim), 1)

! CALCUL DE Bt v = f - A(U0+Ub)     
! rhs = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! rhs  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)  
 
 ! Resolution et concatenation  x = [x v] 
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(PIRowDim-ARowDim, PROJ(ARowDim+1:PIRowDim), 1, 
     &           x(ARowDim+1:PIRowDim), 1) 

! DESALLOCATION
      deallocate(rstuvwdx)
      nullify(rstuvwdx)

      deallocate(RHS)
      nullify(RHS)

      deallocate(PROJ)
      nullify(PROJ)

! VERIFICATION DE LA CONVERGENCE
      if(k >= PIMD%MAXITER .and. nrm2r > STOPTOL) then 
         err = FAILURE()
         call WriteErrMessage(err,'PBICGSTAB2')
      else
         err = OK()
      endif

      return 
      end subroutine PBICGSTAB2
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PMINRES
     &  (
     &  PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err
     &  )
      implicit none 
! ARGUMENTS
      type(ProjIterMethData), intent(inout)                 :: PIMD
      integer, intent(in)                                   :: ARowDim
      double precision, dimension(:), pointer, intent(in)   :: AVal
      integer, dimension(:), pointer, intent(in)            :: ARowPtr
      integer, dimension(:), pointer, intent(in)            :: AColInd
      double precision, dimension(:), intent(inout)         :: x
      double precision, dimension(:), intent(in)            :: b
      integer, intent(out)                                  :: err   
      
! VARIABLE(S)
      double precision, dimension(:,:), pointer :: vwdx        =>NULL()
      double precision, dimension(:), pointer   :: PROJ        =>NULL()
      double precision, dimension(:), pointer   :: RHS         =>NULL()
      double precision                          :: alpha       = 0.0d0
      double precision                          :: beta1       = 0.0d0
      double precision                          :: beta2       = 0.0d0
      double precision                          :: delta       = 0.0d0
      double precision                          :: eta         = 0.0d0
      double precision                          :: gamma0      = 0.0d0
      double precision                          :: gamma1      = 0.0d0
      double precision                          :: sigma0      = 0.0d0
      double precision                          :: sigma1      = 0.0d0
      double precision                          :: rho1        = 0.0d0
      double precision                          :: rho2        = 0.0d0
      double precision                          :: rho3        = 0.0d0
      double precision                          :: nrm2r       = 0.0d0
      double precision                          :: nrminfx     = 0.0d0
      double precision                          :: STOPTOL     = 0.0d0
      double precision                          :: RTOL        = 0.0d0

      integer                                   :: k           = 0
      integer                                   :: PIRowDim
      
! vwdx
! v0 v1 w0 w1 dx tmp1 tmp2
! 1  2  3  4  5  6    7

! FONCTION(S)
      double precision                           :: DDOT
      double precision                           :: DNRM2
      external                                   :: DDOT
      external                                   :: DNRM2
      
! VERIFICATION(S)
      if(.not. PIMD%INITIALIZED) then
         err = FAILURE()
         call WriteErrMessage(err,'PMINRES')
         return
      endif 

! ALLOCATION(S)
      PIRowDim = getProjectionDim(PIMD%PI)
      
      allocate(vwdx(ARowDim,7), stat = err)
      if(err == 0) allocate(PROJ(PIRowDim), stat = err)
      if(err == 0) allocate(RHS(PIRowDim), stat = err)        
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'PMINRES')
         return
      endif
      
! INITIALISATION
! CALCUL DE B U1 = G DANS L'IMAGE DE B
      call DZEROS(ARowDim, RHS)
      call DCOPY
     &  (
     &  PIRowDim-ARowDim, b(ARowDim+1:PIRowDim), 1, 
     &  RHS(ARowDim+1:PIRowDim), 1
     &  )
      call VectorProjection(PIMD%PI, RHS, x)

      call DZEROS(PIRowDim-ARowDim, x(ARowDim+1:PIRowDim))
      call DZEROS(PIRowDim-ARowDim, RHS(ARowDim+1:PIRowDim))
      
! CALCUL DE A U0 = F - A U1
! r = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! r  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)

! APPLICATION DE LA PROJECTION
! r = PI(b-A*x)
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(ARowDim, PROJ, 1, vwdx(:,2), 1)      
      
! v0 = 0 
      call DZEROS(ARowDim,vwdx(:,1))
      
! w0 = 0 
      call DZEROS(ARowDim,vwdx(:,3))
      
! w1 = 0 
      call DZEROS(ARowDim,vwdx(:,4))
      
! dx = 0 
      call DZEROS(ARowDim,vwdx(:,5))     
      
      alpha  = 0.0d0
      beta1  = DNRM2(ARowDim, vwdx(:,2), 1)
      beta2  = 0.0d0
      delta  = 0.0d0
      eta    = beta1
      gamma0 = 1.0d0
      gamma1 = 1.0d0
      sigma0 = 0.0d0
      sigma1 = 0.0d0
      
! TOTERANCE DYNAMIQUE
      STOPTOL = eta
      RTOL    = MIN(PIMD%MAXTOL, SQRT(STOPTOL))
      STOPTOL = RTOL*STOPTOL
      STOPTOL = STOPTOL + PIMD%ATOL 
      nrm2r   = eta + STOPTOL
      
    ! BOUCLE PRINCIPALE
      do while(k < PIMD%MAXITER .and. nrm2r > STOPTOL)
         k = k + 1  
         
! v1 = v1/beta1;
         if(ABS(beta1) <= LIMIT) then
            err = FAILURE()
            call WriteErrMessage(err,'PMINRES','BREAKDOWN')
            deallocate(vwdx)
            nullify(vwdx)
            deallocate(RHS)
            nullify(RHS)
            deallocate(PROJ)
            nullify(PROJ)
            return
         endif
         call DSCAL( ARowDim, 1.0d0/beta1, vwdx(:,2), 1)
         
! tmp1 = A*v1
         call DCRSGEMV
     &   (
     &   'N',ARowDim, AVal, ARowPtr, AColInd, vwdx(:,2), RHS
     &   )

! APPLICATION DE LA PROJECTION
! tmp1 = PI(A*v1)
         call VectorProjection(PIMD%PI, RHS, PROJ)
         call DCOPY(ARowDim, PROJ, 1, vwdx(:,6), 1)     

! tmp2 = v1
         call DCOPY(ARowDim, vwdx(:,2), 1, vwdx(:,7), 1)
         
! alpha = v1'*A*v1;
         alpha = DDOT(ARowDim, vwdx(:,6), 1, vwdx(:,7), 1)
         
! v1       = A*v1 - alpha*v1 - beta1*v0;
         call DAXPY(ARowDim, -beta1, vwdx(:,1), 1, vwdx(:,6), 1)
         call DSCAL( ARowDim, -alpha, vwdx(:,2), 1)
         call DAXPY(ARowDim, 1.0d0, vwdx(:,6), 1, vwdx(:,2), 1)

! v0 = tmp2;
         call DCOPY(ARowDim, vwdx(:,7), 1, vwdx(:,1), 1)
         
         beta2 = DNRM2(ARowDim, vwdx(:,2), 1)
         delta = gamma1*alpha - gamma0*sigma1*beta1
         rho1  = DSQRT(delta**2 + beta2**2)
         rho2  = sigma1*alpha + gamma0*gamma1*beta1
         rho3  = sigma0*beta1;

! MISE A JOURS  
         if(ABS(rho1) <= LIMIT) then
            err = FAILURE()
            call WriteErrMessage(err,'PMINRES','BREAKDOWN')
            deallocate(vwdx)
            nullify(vwdx)
            deallocate(RHS)
            nullify(RHS)
            deallocate(PROJ)
            nullify(PROJ)
            return
         endif
         
         gamma0 = gamma1
         gamma1 = delta/rho1
         sigma0 = sigma1
         sigma1 = beta2/rho1
         beta1  = beta2

! tmp2 = w1;
         call DCOPY(ARowDim, vwdx(:,4), 1, vwdx(:,7), 1)
         
! w1 = (v0 - rho3*w0 - rho2*w1)/rho1;
         call DSCAL(ARowDim, -rho2/rho1, vwdx(:,4), 1)
         call DAXPY(ARowDim, -rho3/rho1, vwdx(:,3), 1, vwdx(:,4), 1)
         call DAXPY(ARowDim, 1.0d0/rho1, vwdx(:,1), 1, vwdx(:,4), 1)
         
! w0 = tmp2;
         call DCOPY(ARowDim, vwdx(:,7), 1, vwdx(:,3), 1)
         
! dx = dx + gamma1*eta*w1;
         call DAXPY(ARowDim, gamma1*eta, vwdx(:,4), 1, vwdx(:,5), 1)
!  
         eta = -sigma1*eta;
         nrm2r = ABS(eta)
!          nrm2r = MAX(ABS(gamma1*eta)*DNRM2(ARowDim, vwdx(:,4), 1),nrm2r)
      enddo
      
! x = x + dx
      call DAXPY(ARowDim, 1.0d0, vwdx(:,5), 1, x(1:ARowDim), 1)       
       
! CALCUL DE Bt v = f - A(U0+Ub)     
! rhs = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! rhs  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)  
 
 ! Resolution et concatenation  x = [x v] 
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(PIRowDim-ARowDim, PROJ(ARowDim+1:PIRowDim), 1, 
     &           x(ARowDim+1:PIRowDim), 1)     
        
! DESALLOCATION 
      deallocate(vwdx)
      nullify(vwdx)
      
      deallocate(RHS)
      nullify(RHS)

      deallocate(PROJ)
      nullify(PROJ)
      
      err = OK()
      return
      end subroutine PMINRES     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PGMRES
     &  (
     &   PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err
     &  )
      implicit none 
! ARGUMENTS
      type(ProjIterMethData), intent(inout)                 :: PIMD
      integer, intent(in)                                   :: ARowDim
      double precision, dimension(:), pointer, intent(in)   :: AVal
      integer, dimension(:), pointer, intent(in)            :: ARowPtr
      integer, dimension(:), pointer, intent(in)            :: AColInd
      double precision, dimension(:), intent(inout)         :: x
      double precision, dimension(:), intent(in)            :: b
      integer, intent(out)                                  :: err

! VARIABLE(S)
      double precision, dimension(:), pointer   :: Hval        =>NULL()
      integer, dimension(:), pointer            :: Hptr        =>NULL()
      double precision, dimension(:,:), pointer :: v           =>NULL()
      double precision, dimension(:,:), pointer :: rtmp        =>NULL()
      double precision, dimension(:,:), pointer :: cgsy        =>NULL()
      double precision, dimension(:), pointer   :: PROJ        =>NULL()
      double precision, dimension(:), pointer   :: RHS         =>NULL()

      double precision, dimension(2)            :: h           = 0.0d0
      double precision                          :: nu          = 0.0d0
      double precision                          :: rho         = 0.0d0
      double precision                          :: vtv         = 0.0d0
      double precision                          :: STOPTOL     = 0.0d0
      double precision                          :: RTOL        = 0.0d0

      integer                                   :: k           = 0
      integer                                   :: i           = 0
      integer                                   :: j           = 0
      integer                                   :: n           = 0
      integer                                   :: MAXITER     = 0
      integer                                   :: Hnnz
      integer                                   :: PIRowDim

! v  rtmp
! v  r  tmp  
! 1  1  2  

! cgsy
! c  g  s  y
! 1  2  3  4


! FONCTION(S)
      double precision, external                :: DDOT
      double precision, external                :: DNRM2

! VERIFICATION(S)
      if(.not. PIMD%INITIALIZED) then
         err = FAILURE()
         call WriteErrMessage(err,'GMRES')
         return
      endif 

      MAXITER = CEILING((1.0d0*PIMD%MAXITER)/(1.0d0*PIMD%RESTART))
      Hnnz    = PIMD%RESTART*(PIMD%RESTART+1)/2 + PIMD%RESTART

! ALLOCATION(S)
      PIRowDim = getProjectionDim(PIMD%PI)
      allocate(v(ARowDim,PIMD%RESTART+1), stat = err)
      if(err == 0) allocate(rtmp(ARowDim,2), stat = err)
      if(err == 0) allocate(cgsy(PIMD%RESTART+1,4), stat = err)
      if(err == 0) allocate(Hval(Hnnz), stat = err)
      if(err == 0) allocate(Hptr(PIMD%RESTART+1), stat = err)
      if(err == 0) allocate(PROJ(PIRowDim), stat = err)
      if(err == 0) allocate(RHS(PIRowDim), stat = err) 
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'PGMRES')
         return
      endif

! INITIALISATION
! CONSTRUCTION DE LA STRUCTURE DE LA MATRICE DE HESSENBERG
      Hptr(1) = 1
      do i = 2, PIMD%RESTART
         Hptr(i) = Hptr(i-1) + i
      enddo 
      Hptr(PIMD%RESTART+1) = Hnnz

! INITIALISATION
! CALCUL DE B U1 = G DANS L'IMAGE DE B
      call DZEROS(ARowDim, RHS)
      call DCOPY
     &  (
     &  PIRowDim-ARowDim, b(ARowDim+1:PIRowDim), 1, 
     &  RHS(ARowDim+1:PIRowDim), 1
     &  )
      call VectorProjection(PIMD%PI, RHS, x)

      call DZEROS(PIRowDim-ARowDim, x(ARowDim+1:PIRowDim))
      call DZEROS(PIRowDim-ARowDim, RHS(ARowDim+1:PIRowDim))  
     
! CALCUL DE A U0 = F - A U1
! r = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! r  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
      if(PIMD%LPRECOND) then
! r = LP*(b-Ax)
         call PrecondVect('N', PIMD%LP, RHS(1:ARowDim))
      endif 

! APPLICATION DE LA PROJECTION
! r = PI(b-A*x)
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(ARowDim, PROJ, 1, rtmp(:,1), 1)

! TOTERANCE DYNAMIQUE
      STOPTOL = DNRM2(ARowDim, rtmp(:,1), 1)
      RTOL    = MIN(PIMD%MAXTOL, SQRT(STOPTOL))
      STOPTOL = RTOL*STOPTOL
      STOPTOL = STOPTOL + PIMD%ATOL

      rho =  STOPTOL + 1.0d0
      n   = 0

! BOUCLE PRINCIPALE (REDEMARRAGE)
      do while(rho > STOPTOL .and. n <= MAXITER)
         n = n + 1         

! H = 0.0d0
         call DZEROS(Hnnz, Hval)

! r  = b-A*x
         if(n > 1) then 
! r = -A*x
            call DCRSGEMV
     &      (
     &      'N', ARowDim, AVal, ARowPtr, AColInd, x, RHS(1:ARowDim)
     &      )
            call DSCAL( ARowDim, -1.0d0, RHS(1:ARowDim), 1)
! r  = b -A*x 
            call DAXPY(ARowDim, 1.0d0,b ,1, RHS(1:ARowDim),1)

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
            if(PIMD%LPRECOND) then
! r = LP*(b-Ax)
               call PrecondVect('N', PIMD%LP, RHS(1:ARowDim))
            endif 

! APPLICATION DE LA PROJECTION
! r = PI(b-A*x)
            call VectorProjection(PIMD%PI, RHS, PROJ)
            call DCOPY(ARowDim, PROJ, 1, rtmp(:,1), 1)
         endif

! rho = norm(r)
         rho = DNRM2(ARowDim, rtmp(:,1), 1)
         if(rho > epsilon(STOPTOL)) then

! v(:,1) = r/rho
            call DCOPY
     &      (
     &       ARowDim, rtmp(:,1), 1, v(:,1), 1
     &      )
            call DSCAL(ARowDim, 1.0d0/rho, v(:,1), 1)

! g = rho*e1
            call DZEROS(PIMD%RESTART+1, cgsy(:,2))
            cgsy(1,2) = rho

            rho = rho + STOPTOL
         endif

         k = 0

! BOUCLE SECONDAIRE (CONSTRUCTION PARTIELLE DE LA BASE DE KRYLOV)
         do while(rho > STOPTOL .and. k < PIMD%RESTART)
            k = k + 1

! APPLICATION DU PRECONDITIONNEUR A DROITE
            if(PIMD%RPRECOND) then
               call DCOPY
     &         (
     &          ARowDim, v(:,k), 1, rtmp(:,2),1
     &         )
               call PrecondVect('N', PIMD%RP, rtmp(:,2))

! v(:,k+1) = A*v(:,k)
               call DCRSGEMV
     &         (
     &          'N', ARowDim, AVal, ARowPtr, AColInd,rtmp(:,2), 
     &          RHS(1:ARowDim)
     &         )

            else
! v(:,k+1) = A*v(:,k)
               call DCRSGEMV
     &         (
     &          'N', ARowDim, AVal, ARowPtr, AColInd, v(:,k), 
     &          RHS(1:ARowDim)
     &         )
            endif

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
            if(PIMD%LPRECOND) then
! v(:,k+1) = LP*A*v(:,k)
               call PrecondVect('N', PIMD%LP, RHS(1:ARowDim))
            endif 

! APPLICATION DE LA PROJECTION
! v(:,k+1) = PI(A*v(:,k))
            call VectorProjection(PIMD%PI, RHS, PROJ)
            call DCOPY(ARowDim, PROJ, 1, v(:,k+1), 1)

! GRAM-SCHMIDT MODIFIE
            do i = 1, k
               Hval(Hptr(k)+i-1) = 
     &         DDOT(ARowDim, v(:,i), 1, v(:,k+1), 1)

               call DAXPY
     &         (
     &          ARowDim, -Hval(Hptr(k)+i-1), v(:,i), 1, v(:,k+1), 1
     &         )
            enddo

            Hval(Hptr(k)+k) = DNRM2(ARowDim, v(:,k+1), 1)

! REORTHOGONALISATION SI NECESSAIRE
            if(1.0d-2*Hval(Hptr(k)+k) <= epsilon(1.0d0))then
               do i = 1, k
                  vtv = DDOT(ARowDim, v(:,i), 1, v(:,k+1), 1)
                  Hval(Hptr(k)+i-1) = Hval(Hptr(k)+i-1) + vtv
                  call DAXPY
     &            (
     &             ARowDim, -vtv, v(:,i), 1, v(:,k+1), 1
     &            )
               enddo  
               Hval(Hptr(k)+k) = DNRM2(ARowDim, v(:,k+1), 1)
            endif 

            if(Hval(Hptr(k)+k) /= 0.0d0) then
               call DSCAL
     &         (
     &          ARowDim, 1.0d0/Hval(Hptr(k)+k), v(:,k+1), 1
     &         )
            endif

! ELINIMATION DE LA SOUS-DIAGONALE PRINCIPALE 
! BREF ON REND H TRIANGULAIRE SUPERIEURE
            if( k > 1) then
               do i = 1, k-1
                  h(1) = 
     &            cgsy(i,1)*Hval(Hptr(k)+i-1) - 
     &            cgsy(i,3)*Hval(Hptr(k)+i)

                  h(2) = 
     &            cgsy(i,3)*Hval(Hptr(k)+i-1) + 
     &            cgsy(i,1)*Hval(Hptr(k)+i)

                  Hval(Hptr(k)+i-1) = h(1)
                  Hval(Hptr(k)+i)   = h(2)
               enddo 
            endif
            nu = DSQRT(Hval(Hptr(k)+k-1)**2.0d0+Hval(Hptr(k)+k)**2.0d0)

            if(nu /= 0.0d0)then
               cgsy(k,1) = Hval(Hptr(k)+k-1)/nu
               cgsy(k,3) = -Hval(Hptr(k)+k)/nu

               Hval(Hptr(k)+k-1) = 
     &         cgsy(k,1)*Hval(Hptr(k)+k-1) -
     &         cgsy(k,3)*Hval(Hptr(k)+k)

               Hval(Hptr(k)+k) = 0.0d0

               h(1) = 
     &         cgsy(k,1)*cgsy(k,2)- 
     &         cgsy(K,3)*cgsy(k+1,2)

               h(2) = 
     &         cgsy(k,3)*cgsy(k,2)+
     &         cgsy(K,1)*cgsy(k+1,2)
            
               cgsy(k,2)   = h(1)
               cgsy(k+1,2) = h(2)
            endif 

            rho = ABS(cgsy(k+1,2))
         enddo 

         if( k > 0) then 
! RESOLUTION DU SYSTEME DE HESSENBERG
            if(Hval(Hptr(k)+k-1) /= 0.0d0)then
               cgsy(k,4) = cgsy(k,2)/Hval(Hptr(k)+k-1)
            else
               cgsy(k,4) = 0.0d0
            endif         

! C'EST UN BACKSOLVE A LA MITAINE DE Hy = g
            do i = k-1, 1, -1
               if(Hval(Hptr(i)+i-1) /= 0.0d0)then
                  cgsy(i,4) = cgsy(i,2)
                  do j = i+1, k
                     cgsy(i,4) = 
     &               cgsy(i,4) -
     &               Hval(Hptr(j)+i-1)*cgsy(j,4)
                  enddo 
                  cgsy(i,4) = cgsy(i,4)/Hval(Hptr(i)+i-1)
               else
                  cgsy(i,4) = 0.0d0
               endif
            enddo 

! MISE A JOUR
            call DZEROS(ARowDim, rtmp(:,2))
! tmp = V*y
            do i = 1, k
               call DAXPY
     &         (
     &          ARowDim, cgsy(i,4), v(:,i), 1, rtmp(:,2), 1 
     &         )
            enddo

! APPLICATION DU PRECONDITIONNEUR A DROITE
            if(PIMD%RPRECOND) then
! tmp = RP*V*y
               call PrecondVect('N', PIMD%RP, rtmp(:,2))
            endif 

! x = x + V*y
            call DAXPY(ARowDim, 1.0d0, rtmp(:,2), 1, x, 1)
         endif
      enddo 

! CALCUL DE Bt v = f - A(U0+Ub)     
! rhs = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! rhs  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)  
 
 ! Resolution et concatenation  x = [x v] 
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(PIRowDim-ARowDim, PROJ(ARowDim+1:PIRowDim), 1, 
     &           x(ARowDim+1:PIRowDim), 1) 

! DESALLOCATION
      deallocate(cgsy)
      nullify(cgsy)

      deallocate(v)
      nullify(v)

      deallocate(rtmp)
      nullify(rtmp)

      deallocate(Hval)
      nullify(Hval)

      deallocate(Hptr)
      nullify(Hptr)

      deallocate(RHS)
      nullify(RHS)

      deallocate(PROJ)
      nullify(PROJ)

! VERIFICATION DE LA CONVERGENCE
      if(n >= MAXITER .and. rho > STOPTOL) then 
         err = FAILURE()
         call WriteErrMessage(err,'PGMRES')
      else
         err = OK()
      endif

      return
      end subroutine PGMRES
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PGCR
     &  (
     &   PIMD, ARowDim, AVal, ARowPtr, AColInd, x, b, err
     &  )
      implicit none 
! ARGUMENTS
      type(ProjIterMethData), intent(inout)                 :: PIMD
      integer, intent(in)                                   :: ARowDim
      double precision, dimension(:), pointer, intent(in)   :: AVal
      integer, dimension(:), pointer, intent(in)            :: ARowPtr
      integer, dimension(:), pointer, intent(in)            :: AColInd
      double precision, dimension(:), intent(inout)         :: x
      double precision, dimension(:), intent(in)            :: b
      integer, intent(out)                                  :: err

! VARIABLE(S)
      double precision, dimension(:,:), pointer :: p           =>NULL()
      double precision, dimension(:,:), pointer :: Ap          =>NULL()
      double precision, dimension(:,:), pointer :: rArdx       =>NULL()
      double precision, dimension(:), pointer   :: ApAp        =>NULL()
      double precision, dimension(:), pointer   :: PROJ        =>NULL()
      double precision, dimension(:), pointer   :: RHS         =>NULL()

      double precision                          :: alpha       = 0.0d0
      double precision                          :: beta        = 0.0d0
      double precision                          :: nrm2r       = 0.0d0
      double precision                          :: nrminfx     = 0.0d0
      double precision                          :: STOPTOL     = 0.0d0
      double precision                          :: RTOL        = 0.0d0

      integer                                   :: k           = 0
      integer                                   :: i           = 0
      integer                                   :: n           = 0
      integer                                   :: MAXITER     = 0
      integer                                   :: PIRowDim

! rArdx
! r  Ar dx tmp 
! 1  2  3  4  


! FONCTION(S)
      double precision, external                :: DDOT
      double precision, external                :: DNRM2

! VERIFICATION(S)
      if(.not. PIMD%INITIALIZED) then
         err = FAILURE()
         call WriteErrMessage(err,'GCR')
         return
      endif 

      MAXITER = CEILING((1.0d0*PIMD%MAXITER)/(1.0d0*PIMD%RESTART))

! ALLOCATION(S)
      PIRowDim = getProjectionDim(PIMD%PI)

      allocate(rArdx(ARowDim,4), stat = err)
      if(err == 0) allocate(p(ARowDim,PIMD%RESTART+1), stat = err)
      if(err == 0) allocate(Ap(ARowDim,PIMD%RESTART+1), stat = err)
      if(err == 0) allocate(ApAp(PIMD%RESTART+1), stat = err)
      if(err == 0) allocate(PROJ(PIRowDim), stat = err)
      if(err == 0) allocate(RHS(PIRowDim), stat = err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'PGCR')
         return
      endif

! INITIALISATION
! CALCUL DE B U1 = G DANS L'IMAGE DE B
      call DZEROS(ARowDim, RHS)
      call DCOPY
     &  (
     &  PIRowDim-ARowDim, b(ARowDim+1:PIRowDim), 1, 
     &  RHS(ARowDim+1:PIRowDim), 1
     &  )
      call VectorProjection(PIMD%PI, RHS, x)

      call DZEROS(PIRowDim-ARowDim, x(ARowDim+1:PIRowDim))
      call DZEROS(PIRowDim-ARowDim, RHS(ARowDim+1:PIRowDim))     
      
! CALCUL DE A U0 = F - A U1
! r = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! r  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
      if(PIMD%LPRECOND) then
! r = LP*(b-Ax)
         call PrecondVect('N', PIMD%LP, RHS(1:ARowDim))
      endif 

! APPLICATION DE LA PROJECTION
! r = PI(b-A*x)
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(ARowDim, PROJ, 1, rArdx(:,1), 1)

! TOTERANCE DYNAMIQUE
      STOPTOL = DNRM2(ARowDim, rArdx(:,1), 1)
      RTOL    = MIN(PIMD%MAXTOL, SQRT(STOPTOL))
      STOPTOL = RTOL*STOPTOL
      STOPTOL = STOPTOL + PIMD%ATOL

      nrm2r =  STOPTOL + 1.0d0
      n   = 0

! BOUCLE PRINCIPALE (REDEMARRAGE)
      do while(nrm2r > STOPTOL .and. n <= MAXITER)
         n = n + 1 

! r  = b-A*x
         if(n > 1) then 
            nrminfx = DNRMINF(ARowDim, x)
! r = -A*x
            call DCRSGEMV
     &      (
     &      'N', ARowDim, AVal, ARowPtr, AColInd, x, RHS(1:ARowDim)
     &      )
            call DSCAL( ARowDim, -1.0d0, RHS(1:ARowDim), 1)
! r  = b -A*x 
            call DAXPY(ARowDim, 1.0d0, b, 1, RHS(1:ARowDim), 1)

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
            if(PIMD%LPRECOND) then
! r = LP*(b-Ax)
               call PrecondVect('N', PIMD%LP, RHS(1:ARowDim))
            endif 

! APPLICATION DE LA PROJECTION
! r = PI(b-A*x)
            call VectorProjection(PIMD%PI, RHS, PROJ)
            call DCOPY(ARowDim, PROJ, 1, rArdx(:,1), 1)
         endif

         nrm2r = DNRM2(ARowDim, rArdx(:,1), 1)

         if(nrm2r > epsilon(STOPTOL)) then
! p(:,1) = r
            call DCOPY(ARowDim, rArdx(:,1), 1, p(:,1), 1)

! APPLICATION DU PRECONDITIONNEUR A DROITE
            if(PIMD%RPRECOND) then
! Ap(:,1) = A*RP*p(:,1)
               call DCOPY(ARowDim, p(:,1), 1, rArdx(:,4),1)
               call PrecondVect('N', PIMD%RP, rArdx(:,4))
               call DCRSGEMV
     &         (
     &         'N', ARowDim, AVal, ARowPtr, AColInd, rArdx(:,4), 
     &         RHS(1:ARowDim)
     &         )

            else
! Ap(:,1) = A*p(:,1)
               call DCRSGEMV
     &         (
     &         'N', ARowDim, AVal, ARowPtr, AColInd, p(:,1), 
     &         RHS(1:ARowDim)
     &         )
            endif

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
            if(PIMD%LPRECOND)then
! Ap(:,1) = LP*A*p(:,1)
               call PrecondVect('N', PIMD%LP, RHS(1:ARowDim))
            endif

! APPLICATION DE LA PROJECTION
! Ap(:,1) = PI(A*p(:,1))
            call VectorProjection(PIMD%PI, RHS, PROJ)
            call DCOPY(ARowDim, PROJ, 1, Ap(:,1), 1)

! ON FORCE AU MOINS UNE ITERATION
            nrm2r = nrm2r + STOPTOL
         endif

         k = 0
         call DZEROS(ARowDim, rArdx(:,3))

! BOUCLE SECONDAIRE (CONSTRUCTION PARTIELLE DE LA BASE DE KRYLOV)
         do while(nrm2r > STOPTOL .and. k < PIMD%RESTART)
            k = k + 1
! alpha = <r, Ap(:,k)>/<Ap(:,k), Ap(:,k)>
            ApAp(k) = DDOT(ARowDim, Ap(:,k), 1, Ap(:,k), 1)
            alpha   = DDOT(ARowDim, rArdx(:,1), 1, Ap(:,k), 1)
            alpha   = alpha/ApAp(k)

! dx = dx + alpha*p(:,k)
            call DAXPY(ARowDim, alpha, p(:,k), 1, rArdx(:,3), 1)

! r = r - alpha*Ap(:,k)
            call DAXPY(ARowDim, -alpha, Ap(:,k), 1, rArdx(:,1), 1)
            nrm2r = DNRM2(ARowDim, rArdx(:,1), 1)

            if(nrm2r > STOPTOL) then
! APPLICATION DU PRECONDITIONNEUR A DROITE
               if(PIMD%RPRECOND) then
! Ar = A*RP*r
                  call DCOPY(ARowDim, rArdx(:,1), 1, rArdx(:,4),1)
                  call PrecondVect('N', PIMD%RP, rArdx(:,4))
                  call DCRSGEMV
     &            (
     &            'N', ARowDim, AVal, ARowPtr, AColInd, rArdx(:,4), 
     &            RHS(1:ARowDim)
     &            )

               else
! Ar = A*r
                  call DCRSGEMV
     &            (
     &            'N', ARowDim, AVal, ARowPtr, AColInd, rArdx(:,1), 
     &            RHS(1:ARowDim)
     &            )
               endif

! APPLICATION DU PRECONDITIONNEUR A GAUCHE
               if(PIMD%LPRECOND)then
! Ar = LP*A*r
                  call PrecondVect('N', PIMD%LP, RHS(1:ARowDim))
               endif

! APPLICATION DE LA PROJECTION
! Ar = PI(A*r)
               call VectorProjection(PIMD%PI, RHS, PROJ)
               call DCOPY(ARowDim, PROJ, 1, rArdx(:,2), 1)

! p(:,k+1)  = r
               call DCOPY(ARowDim, rArdx(:,1), 1, p(:,k+1),1)

! Ap(:,k+1) = Ar
               call DCOPY(ARowDim, rArdx(:,2), 1, Ap(:,k+1),1)

! ORTHOGONALISATION
               do i = 1, k
! beta = <Ar,Ap(:,i)>/<Ap(:,i),Ap(:,i)>
                  beta = DDOT(ARowDim, rArdx(:,2), 1, Ap(:,i), 1)
                  beta = -beta/ApAp(i)

! p(:,k+1) = p(:,k+1) + beta*p(:,i)
                  call DAXPY(ARowDim, beta, p(:,i), 1, p(:,k+1), 1)

! Ap(:,k+1) = Ap(:,k+1) + beta*Ap(:,i)
                  call DAXPY(ARowDim, beta, Ap(:,i), 1, Ap(:,k+1), 1)
               enddo 
            endif 
         enddo

! APPLICATION DU PRECONDITIONNEUR A DROITE
         if(PIMD%RPRECOND) then
! dx = RP*dx
            call PrecondVect('N', PIMD%RP, rArdx(:,3))
         endif

! x = x + dx
         call DAXPY(ARowDim, 1.0d0, rArdx(:,3), 1, x, 1)
      enddo 

! CALCUL DE Bt v = f - A(U0+Ub)     
! rhs = -A*x
      call DCRSGEMV
     &(
     &'N', ARowDim, AVal, ARowPtr, AColInd, x(1:ARowDim),RHS(1:ARowDim)
     &)
      call DSCAL(ARowDim, -1.0d0, RHS, 1)

! rhs  = b-A*x 
      call DAXPY(ARowDim, 1.0d0, b(1:ARowDim), 1, RHS(1:ARowDim), 1)  
 
 ! Resolution et concatenation  x = [x v] 
      call VectorProjection(PIMD%PI, RHS, PROJ)
      call DCOPY(PIRowDim-ARowDim, PROJ(ARowDim+1:PIRowDim), 1, 
     &           x(ARowDim+1:PIRowDim), 1) 

! DESALLOCATION
      deallocate(p)
      nullify(p)

      deallocate(Ap)
      nullify(Ap)

      deallocate(ApAp)
      nullify(ApAp)

      deallocate(rArdx)
      nullify(rArdx)

      deallocate(RHS)
      nullify(RHS)

      deallocate(PROJ)
      nullify(PROJ)

! VERIFICATION DE LA CONVERGENCE
      if(n >= MAXITER .and. nrm2r > STOPTOL) then 
         err = FAILURE()
         call WriteErrMessage(err,'PGCR')
      else
         err = OK()
      endif

      return
      end subroutine PGCR
!======================================================================!
!                                                                      !
!======================================================================!
      end module ProjectedKrylovMethodMod