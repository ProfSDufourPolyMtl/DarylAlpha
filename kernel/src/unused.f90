!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MeshCtrlPtInitialize(MD,err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLES
      integer                                   :: D
      logical                                   :: ldum

! INITIALISATION
      MD%CNbDOF = NbControlPoint()
      MD%isCtrlPt = (MD%CNbDOF > 0)

      if(.not. MD%isCtrlPt)then 
         MD%CNbDOF = 0
         err = OK()
         return
      endif

! ALLOCATION
      allocate(MD%CtrlPtEl(MD%CNbDOF), stat=err)
      if(err == 0) allocate(MD%CtrlPtOn(MD%CNbDOF), stat=err)
      if(err == 0) allocate(MD%CtrlPtHull(MD%nbGeoNode), stat=err)
      if(err == 0) allocate(MD%CtrlPtCoord(3,MD%CNbDOF), stat=err)
      if(err == 0) allocate(MD%CtrlPtVel(3,MD%CNbDOF), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'MeshCtrlPtInitialize')
         return
      endif

! INITIALISATION
      ldum = ControlPointUpdate(0.0d0, MD%CtrlPtCoord, MD%CtrlPtVel)

! LOCALISATION DES POINTS
      call MeshCtrlPtLocalize(MD,err)
      if(err /= OK()) return

      err = OK()
      return
      end subroutine MeshCtrlPtInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function MeshCtrlPtUpdate(MD, t, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(inout)                   :: MD
      double precision, intent(in)                    :: t
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: CnbUnknown

! VERIFICATION
      if(.not. MD%isCtrlPt)then 
        err    = OK()
        return
      endif

! MISE-A-JOURS DE LA POSITION DES POINTS DE CONTROL
      MeshCtrlPtUpdate = 
     &   ControlPointUpdate(t,MD%CtrlPtCoord,MD%CtrlPtVel)
      if(.not. MeshCtrlPtUpdate)then
         err = OK()
         return
      endif

! LOCALISATION DES POINTS
      call MeshCtrlPtLocalize(MD,err)
      if(err /= OK()) return

      err = OK()
      return
      end function MeshCtrlPtUpdate
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MeshCtrlPtLocalize(MD,err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLES
      integer                                   :: idum
      integer                                   :: i
      integer                                   :: j
      integer                                   :: e
      double precision, dimension(3)            :: x
      integer                                   :: nbElVert
      integer, dimension(:), pointer            :: nbCtrlPtEL   =>NULL()
      integer                                   :: nbCtrlPt
      integer                                   :: MaxCtrlPtEl

! ALLOCALION
      allocate(nbCtrlPtEL(MD%nbElement), stat=err)
      if(err/= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'MeshCtrlPtLocalize')
         return
      endif 

! INITIALISATION DE CtrlPtEl
! ON FAIT APPEL A ANN POUR LOCALISER LES POINTS LES PLUS PRES
      call neighbor_list
     &   (
     &   MD%CNbDOF, MD%CtrlPtCoord, MD%nbGeoNode, MD%coord, 
     &   MD%CtrlPtEl, err
     &   )

! IDENTIFICATION DE L'ELEMENT DE DEPART
      do i = 1, MD%CNbDOF
         j              = MD%nodePtr(MD%CtrlPtEl(i))
         MD%CtrlPtEl(i) = MD%elementList(j)
      enddo 

! RECCUPERATION DU NOMBRE DE SOMMETS D'UN ELEMENT
      nbElVert = getElNbVert(MD%ED, err)

! INITIALISATION 
      MaxCtrlPtEl = 1 ! CA SEMBLE ETRE LE MEILLEUR CHOIX

      call IZEROS(MD%nbElement, nbCtrlPtEL)
      MD%CtrlPtOn   = .true.
      MD%CtrlPtHull = .false.

! DEBUT DE LA LOCALISATION
! INITIALISATION DU GENERATEUR DE NOMBRES ALEATOIRES
      nbCtrlPt = 0

      do i = 1, MD%CNbDOF
! LECTURE DU POINT A LOCALISER
         x = MD%CtrlPtCoord(1:3,i)

! RECHERCHE D'UN ELEMENT CONTENANT x
         e = MeshPointLocalize(MD, x, MD%CtrlPtEl(i), err)

! VERIFICATION QU'ON EN A BIEN TROUVE UN 
         if(e /= 0) then 
            MD%CtrlPtEl(i) = e
            nbCtrlPtEL(e) = nbCtrlPtEL(e) + 1

! AJOUT DES SOMMETS A L'ENVELOPPE DES POINTS DE CONTROLE
            do j = 1, nbElVert
               MD%CtrlPtHull(MD%connect(j,e)) = .true.
            enddo 
         else
            err = DOMAIN_ERR()
            call WriteErrMessage(err, 'MeshCtrlPtLocalize')
            stop
         endif

! CONTROLE DU NOMBRE DE POINTS DE CONTROLE A L'INTERIEUR D'UN ELEMENT.
         if(nbCtrlPtEL(e) > MaxCtrlPtEl) then
            MD%CtrlPtOn(i) = .false.
         else
            nbCtrlPt = nbCtrlPt + 1
         endif
      enddo

      deallocate(nbCtrlPtEL)
      nullify(nbCtrlPtEL)

      err = OK()
      return
      end subroutine MeshCtrlPtLocalize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isCtrlPt(MD)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD

      isCtrlPt = MD%isCtrlPt
      return
      end function isCtrlPt
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isCtrlPtOn(MD,i)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(in)                       :: i

      isCtrlPtOn = MD%CtrlPtOn(i)
      return
      end function isCtrlPtOn
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshCtrlPtEl(MD, CtrlPtEl, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                      :: MD
      integer, dimension(:), pointer, intent(out)     :: CtrlPtEl
      integer, intent(out)                            :: err 

!VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(CtrlPtEl)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshCtrlPtEl')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      CtrlPtEl => MD%CtrlPtEl

      err = OK()
      return
      end subroutine getMeshCtrlPtEl
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshCtrlPtOn(MD, CtrlPtOn, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                      :: MD
      logical, dimension(:), pointer, intent(out)     :: CtrlPtOn
      integer, intent(out)                            :: err 

!VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(CtrlPtOn)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshCtrlPtOn')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      CtrlPtOn => MD%CtrlPtOn

      err = OK()
      return
      end subroutine getMeshCtrlPtOn
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshCtrlPtCoord(MD, CtrlPtCoord, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                         :: MD
      double precision,dimension(:,:),pointer,intent(out):: CtrlPtCoord
      integer, intent(out)                               :: err 

!VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(CtrlPtCoord)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshCtrlPtCoord')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      CtrlPtCoord => MD%CtrlPtCoord

      err = OK()
      return
      end subroutine getMeshCtrlPtCoord
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshCtrlPtVel(MD, CtrlPtVel, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                         :: MD
      double precision,dimension(:,:),pointer,intent(out):: CtrlPtVel
      integer, intent(out)                               :: err 

!VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(CtrlPtVel)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshCtrlPtVel')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      CtrlPtVel => MD%CtrlPtVel

      err = OK()
      return
      end subroutine getMeshCtrlPtVel
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshCtrlPtHull(MD, CtrlPtHull, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                      :: MD
      logical, dimension(:), pointer, intent(out)     :: CtrlPtHull
      integer, intent(out)                            :: err 

!VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(CtrlPtHull)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshCtrlPtHull')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      CtrlPtHull => MD%CtrlPtHull

      err = OK()
      return
      end subroutine getMeshCtrlPtHull
