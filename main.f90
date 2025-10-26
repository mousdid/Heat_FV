program chaleur

    use mod_maillage
    use mod_sortie
    use mod_precision
    use mod_solexacte

    
    implicit none

    !--- entree
    character(len=30) :: fichier_maillage
    character(10) :: chi

    !--- sorties
    integer :: nb_mailles, nb_aretes
    real(pr), dimension(:), allocatable :: aire_maille, d_arete, l_arete
    real(pr), dimension(:,:), allocatable :: coord_noeud, milieu_arete
    integer, dimension(:,:), allocatable :: arete_maille, noeud_maille, maille_arete
    !-- format msh    character(len=50), dimension(:), allocatable, intent(out) :: cl_arete
    !-- format medit
    integer, dimension(:), allocatable :: cl_arete

    !cas test 1 : parametre du pb

    real(pr) :: T_max
    real(pr) :: D 
    real(pr) :: cfl
    real(pr) :: T_G
    real(pr) :: T_D
    real(pr) :: T_init
    real(pr) :: T_b,T_b_ext,T_b_int,R_disque,R_ext,R_int
    real(pr) :: T_cint1, T_cint2
    real(pr) :: Fe_bord

    integer  :: Nbr_iter,nombre_maillage,affichage
    integer  :: n

    !allocation et initialisation des tableaux T et Tnp1
    real(pr), dimension(:), allocatable :: T, Tnp1


    !pas de temps 
    real(pr) :: dt
    !variable temporaire dans le calcul de dt
    real(pr) :: temp
    integer :: i,k,case
    integer :: j
    real(pr) :: Fe
    real(pr) :: x,y,r
    real(pr) :: s,ordre,erreurL2

    real(pr),dimension(:), allocatable :: erreur




    !Initialisation des parametres de l'équation et du schema non spécifiques à la géométrie
    open(unit=11,file='parameter_schema_equation.dat',status='unknown')
    read(11,*) D
    read(11,*) T_max
    read(11,*) cfl
    read(11,*) T_init
    read(11,*) nombre_maillage
    read(11,*) affichage
    close(11)

   
   
    print*, 'Approximation volumes finis de lequation de la chaleur'
    print*,'cas test 1: domaine carré'
    print*,'cas test 2:disque '
    print*,'cas test 3: couronne'
    print*,'cas test 4: domaine elliptique '
    print*, 'Choisissez un cas test :'
    read(*,*) case 

    if((case<1).AND.(case>4))then
        print*,'Mauvais choix ! '
    endif


    allocate(erreur(3))

   select case(case)
    !cas du carré
   case(1)
    !initialisation des parametres de la géometrie

    open(unit=11,file='carre/parameter_carre.dat',status='unknown')
    read(11,*) T_D
    read(11,*) T_G
    read(11,*) Fe_bord
    close(11)
    
    do k=1,nombre_maillage !nombre de fichier.mesh en rafinnant
            s=0
            erreurL2=0
            write(chi,'(1I1)') k
            fichier_maillage='carre/carre'// trim(adjustl(chi))// '.mesh'
            ! erreur en fonction du nombre de maille 
            open(unit=11,file='carre/erreur_maillage_cas_test1.txt',status='unknown')

            call maillage(fichier_maillage, nb_mailles, nb_aretes                    &
                &         , coord_noeud, noeud_maille, aire_maille, l_arete, d_arete &
                &         , milieu_arete, arete_maille, maille_arete, cl_arete)

            ! Fermeture du fichier
            close(10)


            ! initialisation de T
            allocate(T(nb_mailles),Tnp1(nb_mailles))

            do i=1,nb_mailles
                T(i)=T_init
            end do
            

            !calcul du pas de temps delta_t
            dt=0
            do i=1,3
                if ((d_arete((arete_maille(1,i)))).NE.0) then
                    dt=dt+(l_arete(arete_maille(1,i))*D)/d_arete(arete_maille(1,i))
                end if
            end do
            dt=aire_maille(1)/dt

            do i=2,nb_mailles
                temp=0
                do j=1,3
                    if ((d_arete((arete_maille(i,j)))).NE.0)then
                        temp=temp+(l_arete(arete_maille(i,j))*D)/d_arete(arete_maille(i,j))
                    end if
                end do
                temp=aire_maille(i)/temp
                if(temp < dt) then
                    dt=temp
                end if
            end do
            dt=cfl*dt

            print*,'delta=',dt

            Nbr_iter= INT(T_max/dt)

            print*,'Nombre d_iteration en temps', Nbr_iter

        

            Tnp1=T
            ! construction du schema 

            do n=1,Nbr_iter
                do i=1,nb_aretes
                
                if (d_arete(i) .NE. 0 )then
                    ! maille interieur
                    if((maille_arete(i,2) .NE. 0)) then
                        Fe = (T(maille_arete(i,1))-T(maille_arete(i,2)))/d_arete(i)
                        if(aire_maille(maille_arete(i,1)).NE.0)then
                            Tnp1(maille_arete(i,1))=Tnp1(maille_arete(i,1))-dt*(l_arete(i)*D*Fe)/aire_maille(maille_arete(i,1))
                        end if 
                        if(aire_maille(maille_arete(i,2)).NE.0)then
                            Tnp1(maille_arete(i,2))=Tnp1(maille_arete(i,2))+dt*(l_arete(i)*D*Fe)/aire_maille(maille_arete(i,2))
                        endif 

                    ! Bord de Dirichlet 
                    elseif((cl_arete(i)==10))then 
                        Fe=(T_G-T(maille_arete(i,1)))/d_arete(i)
                        Tnp1(maille_arete(i,1))=Tnp1(maille_arete(i,1))+dt*(l_arete(i)*D*Fe)/aire_maille(maille_arete(i,1))
                    elseif((cl_arete(i)==11)) then 
                        Fe=(T_D-T(maille_arete(i,1)))/d_arete(i)
                        Tnp1(maille_arete(i,1))=Tnp1(maille_arete(i,1))+dt*(l_arete(i)*D*Fe)/aire_maille(maille_arete(i,1))

                    !Bord de Newmann
                    elseif((cl_arete(i)==20))then 
                        Tnp1(maille_arete(i,1))=Tnp1(maille_arete(i,1))+dt*(l_arete(i)*D*Fe_bord)/aire_maille(maille_arete(i,1))
                    end if
                end if
                end do
                T=Tnp1
                if((((MOD(n,Nbr_iter/100)) == 0 ).or. (n==1)) .and. ((k==affichage)) )then 
                    call sortie(n,T, coord_noeud, noeud_maille)
                end if 
            end do


            !calcul de l'erreur relative L2
            
            do i=1,nb_mailles
                x=(1.0/3.0)*(coord_noeud(noeud_maille(i,1),1)+coord_noeud(noeud_maille(i,2),1)+coord_noeud(noeud_maille(i,3),1))
                erreurL2=erreurL2+(abs(T(i)-T_exacte(T_G,T_D,x,(Nbr_iter+1)*dt,D))**2)*aire_maille(i)  
                s=s+abs(T_exacte(T_G,T_D,x,Nbr_iter*dt,D)**2)*aire_maille(i)
            end do

            erreurL2=sqrt(erreurL2)/sqrt(s)
            erreur(k)=erreurL2
            print*,"erreurL2=",erreurL2
            write(11,*) nb_mailles,dt,erreurL2

            deallocate(T,Tnp1)
            print*,''
        end do

        !verification de l'ordre
        ordre =log(erreur(1)/erreur(2))/log(2.)
        print*,'ordre= ',ordre


        

    !cas du disque test 2
    case (2)
    !initialisation des parametres de la géometrie

        open(unit=11,file='disque/parameter_disque.dat',status='unknown')
        read(11,*) T_b
        read(11,*) R_disque
        close(11)
        
        do k=1,nombre_maillage 
 
            s=0
            erreurL2=0


            write(chi,'(1I1)') k
            fichier_maillage='disque/disque'// trim(adjustl(chi))//'.mesh'
            open(unit=12,file='disque/erreur_maillage_cas_test2.txt',status='unknown')

            call maillage(fichier_maillage, nb_mailles, nb_aretes                    &
                &         , coord_noeud, noeud_maille, aire_maille, l_arete, d_arete &
                &         , milieu_arete, arete_maille, maille_arete, cl_arete)




            ! initialisation de T
            allocate(T(nb_mailles),Tnp1(nb_mailles))

            do i=1,nb_mailles
                T(i)=T_init
            end do
            

            !calcul du pas de temps delta_t
            dt=0
            do i=1,3
                if ((d_arete((arete_maille(1,i)))).NE.0) then
                    dt=dt+(l_arete(arete_maille(1,i))*D)/d_arete(arete_maille(1,i))
                end if
            end do
            dt=aire_maille(1)/dt

            do i=2,nb_mailles
                temp=0
                do j=1,3
                    if ((d_arete((arete_maille(i,j)))).NE.0)then
                        temp=temp+(l_arete(arete_maille(i,j))*D)/d_arete(arete_maille(i,j))
                    end if
                end do
                temp=aire_maille(i)/temp
                if(temp < dt) then
                    dt=temp
                end if
            end do

            dt=cfl*dt

            print*,'delta=',dt

            Nbr_iter= INT(T_max/dt)

            print*,'Nombre d_iteration en temps', Nbr_iter

        

            Tnp1=T
            ! construction du schema 

            do n=1,Nbr_iter
                do i=1,nb_aretes
                
                if (d_arete(i) .ne. 0 ) then
                    if((maille_arete(i,2) .NE. 0)) then
                        Fe = (T(maille_arete(i,1))-T(maille_arete(i,2)))/d_arete(i)
                        Tnp1(maille_arete(i,1))=Tnp1(maille_arete(i,1))-dt*(l_arete(i)*D*Fe)/aire_maille(maille_arete(i,1))
                        Tnp1(maille_arete(i,2))=Tnp1(maille_arete(i,2))+dt*(l_arete(i)*D*Fe)/aire_maille(maille_arete(i,2))
                    elseif((cl_arete(i)==10))then 
                        Fe=(T_b-T(maille_arete(i,1)))/d_arete(i)
                        Tnp1(maille_arete(i,1))=Tnp1(maille_arete(i,1))+dt*(l_arete(i)*D*Fe)/aire_maille(maille_arete(i,1))
                    
                    end if
                end if
                end do
                T=Tnp1
                if((((MOD(n,Nbr_iter/100)) == 0 ).or. (n==1)) .and. ((k==affichage)) )then 
                    call sortie(n,T, coord_noeud, noeud_maille)
                end if 
            end do


            !calcul de l'erreur relative L2
            
            do i=1,nb_mailles
                x=(1.0/3.0)*(coord_noeud(noeud_maille(i,1),1)+coord_noeud(noeud_maille(i,2),1)+coord_noeud(noeud_maille(i,3),1))
                y=(1.0/3.0)*(coord_noeud(noeud_maille(i,1),2)+coord_noeud(noeud_maille(i,2),2)+coord_noeud(noeud_maille(i,3),2))
                r=sqrt(x**2+y**2)
                erreurL2=erreurL2+(abs(T(i)-T1d_axi(Nbr_iter*dt,r,t_init,T_b,R_disque,D))**2)*aire_maille(i)  
                s=s+abs(T1d_axi(Nbr_iter*dt,r,T_init,T_b,R_disque,D)**2)*aire_maille(i)
            end do

            erreurL2=sqrt(erreurL2)/sqrt(s)
            print*,"erreurL2=",erreurL2
            erreur(k)=erreurL2
            write(11,*) nb_mailles,erreurL2
            deallocate(T,Tnp1)
            
            print*,''
        end do 
    print*,'ordre=',log(erreur(2)/(erreur(3)))/log(2.)
        



    !cas test 3 couronne
    case(3)
       


!initialisation des parametres de la géometrie

        open(unit=11,file='couronne/parameter_couronne.dat',status='unknown')
        read(11,*) T_b_ext
        read(11,*) T_b_int
        read(11,*) R_ext
        read(11,*) R_int
        close(11)
     
        do k=1,nombre_maillage   
            s=0
            erreurL2=0


            write(chi,'(1I1)') k
            fichier_maillage='couronne/couronne'// trim(adjustl(chi))//'.mesh'
            open(unit=12,file='couronne/erreur_maillage_cas_test3.txt',status='unknown')

            call maillage(fichier_maillage, nb_mailles, nb_aretes                    &
                &         , coord_noeud, noeud_maille, aire_maille, l_arete, d_arete &
                &         , milieu_arete, arete_maille, maille_arete, cl_arete)




                   ! initialisation de T
        allocate(T(nb_mailles),Tnp1(nb_mailles))

        do i=1,nb_mailles
            T(i)=T_init
        end do


        !calcul du pas de temps delta_t
        dt=0
        do i=1,3
            if ((d_arete((arete_maille(1,i)))).NE.0) then
                dt=dt+(l_arete(arete_maille(1,i))*D)/d_arete(arete_maille(1,i))
            end if
        end do
        dt=aire_maille(1)/dt

        do i=2,nb_mailles
            temp=0
            do j=1,3
                if ((d_arete((arete_maille(i,j)))).NE.0)then
                    temp=temp+(l_arete(arete_maille(i,j))*D)/d_arete(arete_maille(i,j))
                end if
            end do
            temp=aire_maille(i)/temp
            if(temp < dt) then
                dt=temp
            end if
        end do

        print*,'delta=',dt

        Nbr_iter= INT(T_max/dt)

        print*,'Nombre d_iteration en temps', Nbr_iter



        Tnp1=T
        ! construction du schema 

        do n=1,Nbr_iter
            do i=1,nb_aretes
            
            if (d_arete(i) .NE. 0 ) then
                if((maille_arete(i,2) .NE. 0)) then
                    Fe = (T(maille_arete(i,1))-T(maille_arete(i,2)))/d_arete(i)
                    Tnp1(maille_arete(i,1))=Tnp1(maille_arete(i,1))-dt*(l_arete(i)*D*Fe)/aire_maille(maille_arete(i,1))
                    Tnp1(maille_arete(i,2))=Tnp1(maille_arete(i,2))+dt*(l_arete(i)*D*Fe)/aire_maille(maille_arete(i,2))
                elseif((cl_arete(i)==10))then 
                    Fe=(T_b_int-T(maille_arete(i,1)))/d_arete(i)
                    Tnp1(maille_arete(i,1))=Tnp1(maille_arete(i,1))+dt*(l_arete(i)*D*Fe)/aire_maille(maille_arete(i,1))
                elseif((cl_arete(i)==11))then 
                        Fe=(T_b_ext-T(maille_arete(i,1)))/d_arete(i)
                        Tnp1(maille_arete(i,1))=Tnp1(maille_arete(i,1))+dt*(l_arete(i)*D*Fe)/aire_maille(maille_arete(i,1))
                
                end if
            end if
            end do
                if (n.ne.Nbr_iter) then
                    T=Tnp1
                end if

                if( ((k==affichage)) .and. (((MOD(n,Nbr_iter/1000)) == 0 ).or. (n==1)) )then 
                    call sortie(n,T, coord_noeud, noeud_maille)
                end if 
            end do

            do i=1,nb_mailles
                erreurL2=erreurL2+((abs(Tnp1(i)-T(i)))**2)*aire_maille(i)
                s=s+((abs(T(i)))**2)*aire_maille(i)
    
            end do
    

        !ecart relatif entre Tnp1 et T
            erreurL2=sqrt(erreurL2)
            s=sqrt(s)
        erreurL2=erreurL2/s
        print*,'ecart relatif',erreurL2

        !erreur L2 en régime stationnaire avec la solution exacte
        do i=1,nb_mailles
            x=(1.0/3.0)*(coord_noeud(noeud_maille(i,1),1)+coord_noeud(noeud_maille(i,2),1)+coord_noeud(noeud_maille(i,3),1))
            y=(1.0/3.0)*(coord_noeud(noeud_maille(i,1),2)+coord_noeud(noeud_maille(i,2),2)+coord_noeud(noeud_maille(i,3),2))
            r=sqrt(x**2+y**2)
            erreurL2=erreurL2+(abs(Tnp1(i)-T_exacte_couronne(r,T_b_ext,T_b_int,R_ext,R_int))**2)*aire_maille(i)  
            s=s+abs(T_exacte_couronne(r,T_b_ext,T_b_int,R_ext,R_int)**2)*aire_maille(i)
        end do

        erreurL2=sqrt(erreurL2)/sqrt(s)
        print*,"erreurL2=",erreurL2
        erreur(k)=erreurL2
        write(12,*) nb_mailles,erreurL2
        deallocate(T,Tnp1)
        
        print*,''
    end do

    print*,'pente 1_2=',log((erreur(1))/(erreur(2)))/log(2.)
    print*,'pente 2_3 =',log((erreur(2))/(erreur(3)))/log(2.)






    case(4)
  !initialisation des parametres de la géometrie

        open(unit=11,file='ellipse/parameter_ellipse.dat',status='unknown')
        read(11,*) T_cint1  ! le petit cercle 
        read(11,*) T_cint2  ! le grand cercle 
        read(11,*) Fe_bord  ! bord extérieur 
        close(11)

        


            s=0
            erreurL2=0



        fichier_maillage='ellipse/elliptique.mesh'


        call maillage(fichier_maillage, nb_mailles, nb_aretes                    &
            &         , coord_noeud, noeud_maille, aire_maille, l_arete, d_arete &
            &         , milieu_arete, arete_maille, maille_arete, cl_arete)



        ! initialisation de T
        allocate(T(nb_mailles),Tnp1(nb_mailles))

        do i=1,nb_mailles
            T(i)=T_init
        end do
        

        !calcul du pas de temps delta_t
        dt=0
        do i=1,3
            if ((d_arete((arete_maille(1,i)))).NE.0) then
                dt=dt+(l_arete(arete_maille(1,i))*D)/d_arete(arete_maille(1,i))
            end if
        end do
        dt=aire_maille(1)/dt

        do i=2,nb_mailles
            temp=0
            do j=1,3
                if ((d_arete((arete_maille(i,j)))).NE.0)then
                    temp=temp+(l_arete(arete_maille(i,j))*D)/d_arete(arete_maille(i,j))
                end if
            end do
            temp=aire_maille(i)/temp
            if(temp < dt) then
                dt=temp
            end if
        end do

        dt=cfl*dt

        print*,'delta=',dt

        Nbr_iter= INT(T_max/dt)

        print*,'Nombre d_iteration en temps', Nbr_iter



        Tnp1=T
        ! construction du schema 

        do n=1,Nbr_iter
            do i=1,nb_aretes
            
            if (d_arete(i) .ne. 0 ) then
                if((maille_arete(i,2) .NE. 0)) then
                    Fe = (T(maille_arete(i,1))-T(maille_arete(i,2)))/d_arete(i)
                    Tnp1(maille_arete(i,1))=Tnp1(maille_arete(i,1))-dt*(l_arete(i)*D*Fe)/aire_maille(maille_arete(i,1))
                    Tnp1(maille_arete(i,2))=Tnp1(maille_arete(i,2))+dt*(l_arete(i)*D*Fe)/aire_maille(maille_arete(i,2))
                elseif((cl_arete(i)==10))then 
                    Fe=(T_cint1-T(maille_arete(i,1)))/d_arete(i)
                    Tnp1(maille_arete(i,1))=Tnp1(maille_arete(i,1))+dt*(l_arete(i)*D*Fe)/aire_maille(maille_arete(i,1))
                elseif((cl_arete(i)==11)) then 
                    Fe=(T_cint2-T(maille_arete(i,1)))/d_arete(i)
                    Tnp1(maille_arete(i,1))=Tnp1(maille_arete(i,1))+dt*(l_arete(i)*D*Fe)/aire_maille(maille_arete(i,1))
                elseif((cl_arete(i)==20))then 
                    !Newmann sur le bord du domaine elliptique 

                    Tnp1(maille_arete(i,1))=Tnp1(maille_arete(i,1))+dt*(l_arete(i)*D*Fe_bord)/aire_maille(maille_arete(i,1))
                end if
            end if
            end do
            T=Tnp1
            if((((MOD(n,1000)) == 0 ).or. (n==1)) ) then
                call sortie(n,T, coord_noeud, noeud_maille)
            end if 
        end do


      
        deallocate(T,Tnp1)

end select
end program chaleur