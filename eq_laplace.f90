    program eq_laplace
!   limpando pre formatação 
    implicit none 

!   Parâmetrosd do problema 
    integer, parameter :: Nx =801, Ny = 26 ! numero de pontos na malha em x e y
    real(8), parameter :: vl = 1.0d0, vh = 1.0d0 ! tamanho do domínio em x e y
    real(8), parameter :: tol = 1.0d-8, Bi = 5.0d0 ! tolerancia do solver linear e Biot
    real(8), parameter :: omega = 1.98d0 !sobrerelaxacão 
    real(8), parameter :: pi = 3.1415926535897932384626433832795d0 ! peguei no mathematica com 32 digitos 
    character(len=64) :: arquivo

!   Variáveis  e funçoes 
    ! indices 
    integer :: i, j, iter
    ! real/double
    real(8) :: dx, dy, rr ! espaçamento em x e y  e "fator de forma"
    ! vetores e matrizes
    real(8), dimension(Nx) :: posX ! posição em x - controlada pelo indice i
    real(8), dimension(Ny) :: posY ! posição em y - controlada pelo indice j
    real(8), dimension(Nx,Ny) :: Temp ! temperatura 


!   gerando malha em x e y 
    call malha(dx, dy, posX, posY, Nx, Ny, vL, vH)
!   "fator de forma"
    rr = (dx**2)/(dy**2)

!   chute inicial; Idea: colocar a condição de contorno em y=0 
!   replicada em toda os y
    do j = 1, Ny
        do i = 1, Nx
            Temp(i,j) = 0.5d0 + 0.5d0*dsin(2.0d0*pi*posX(i) - 0.5d0*pi)
        end do
    end do

!   resolvendo o sistema linear com o método iteratívo 
!   Gauss-Seidel (+ SOR)
    call gauss_seidel_2nd(Temp, posX, posY, Bi, rr, dx, dy, Nx, Ny, tol, omega, pi,iter)

!   salvando solucão 
!    arquivo = 'sol.dat'
    write(arquivo,'(A,I0,A,I0,A)') 'sol_Nx', Nx, '_Ny', Ny, '.dat'
    open (unit=1, file=trim(arquivo), status='replace')
    write(1,*) '# Nx     Ny      tol   omega    iter'
    write(1,*) Nx, Ny, tol, omega, iter
    do i=1, Nx
        do j=1, Ny
            write(1,*) posX(i),posY(j), Temp(i,j)
        end do 
    end do 
    close(1)
    end program eq_laplace

!     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!     FUNÇÕES e SUBROTINAS
!     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

!   Esta função cria uma malha espacial uniforme em x e y 
!   com Nx pontos no intervalo [0,vl]
!   e Ny pontos no intervalo [0,vh]
subroutine malha(dx, dy, posX, posY, Nx, Ny, vl, vh)

!   Limpando pre formatação
    implicit none 

!   declarando variáveis externas
    integer, intent(in) :: Nx, Ny
    real(8), intent(in) :: vl, vh
    real(8), intent(out):: dx, dy
    real(8), intent(out), dimension(Nx) :: posX
    real(8), intent(out), dimension(Ny) :: posY

!   declarando variáveis internas
    integer :: i, j 
    
    dx = vl/dfloat(Nx-1) ! espaçamento em x
    dy = vh/dfloat(Ny-1) ! espaçamento em y 

!   malha em x
    do i = 1, Nx
        posX(i) = dfloat(i-1)*dx
    end do
!   malha em y 
    do j=1, Ny
        posY(j) = dfloat(j-1)*dy
    end do 

end subroutine malha

!   Função para calcular o resíduo
real(8) function residuo(i,j,Temp,Nx,Ny,rr)

!   limpando formatação 
    implicit none

!   variáveis externas 
    integer, intent(in) :: i, j, Nx, Ny
    real(8), intent(in) :: rr
    real(8), dimension(Nx,Ny), intent(in) :: Temp
!   Calcula o resíduo 
    residuo = (Temp(i+1,j) + Temp(i-1,j)) &
            - 2.0d0*(1.0d0 + rr)*Temp(i,j) &
            + rr*(Temp(i,j+1) + Temp(i,j-1))

end function 


!!! CC de primeira ordem 
subroutine gauss_seidel(Temp,posX, posY, Bi, rr, dx, dy, Nx, Ny, tol, omega, pi,iter)

!   limpando pre formatação 
    implicit none

!   variáveis externas
    integer, intent(in) :: Nx, Ny
    integer, intent(out):: iter
    real(8), intent(in) :: dx,dy
    real(8), intent(in) :: Bi, rr, omega, tol, pi
    real(8), dimension(Nx), intent(in) :: posX
    real(8), dimension(Ny), intent(in) :: posY
    real(8), dimension(Nx,Ny), intent(inout) :: Temp


!   variáveis internas 
    integer :: i, j
    real(8) :: res, dTemp ! residuo e incremento
    real(8) :: resMax, dTempMax ! residuo maximo e incremento maximo
    real(8) :: residuo

!   inicializando o processo iterativo 
    iter = 0 
    do 
        iter = iter + 1     ! atualiza a iteração
        dTempMax = 0.0d0       ! zera o incremento maximo 
        resMax = 0.0d0      ! zera o resíduo maximo 

        ! loop no domínio interno 
        do i = 2,Nx-1
            do j = 2, Ny-1

                res = residuo(i,j,Temp,Nx,Ny,rr)    ! calcula resíduo 
                dTemp = -(res/(-2.0d0*(1.0d0 + rr)))    ! calcula o incremento 

                Temp(i,j) = Temp(i,j) + omega*dTemp ! atualiza a solução

                dTempMax = max(dTempmax,dabs(dTemp))
                resMax = max(resMax,dabs(res))
            end do
        end do
        
        ! atualizando condições de contorno 
            ! paredes verticais
        do j = 2, Ny-1

            ! x = 0 -> i = 1 : isolado
            i = 1 
            Temp(i,j) = Temp(i+1,j)

            ! x = vl -> i = Nx : convectivo
            i = Nx 
            Temp(i,j) = Temp(i-1,j)/(1.0d0 + dx*Bi) 
        end do  

            ! paredes horizontais
        do i = 1, Nx    

            ! y = 0 -> j = 0: prescrito 
            j=1
            Temp(i,j) = 0.5d0 + 0.5d0*dsin(2.0d0*pi*posX(i) - 0.50d0*pi)

            ! y = vh -> j = Ny : isolado
            j = ny
            Temp(i,j) = Temp(i,j-1)
        end do 

    ! critétio de parada res -> 0 e incremento -> 0
    print *, iter, dTempMax,resMax
    if ((dTempMax .lt. tol) .and. (resMax .lt. tol)) exit 

    end do
end subroutine 

!!! cc de segunda ordem
subroutine gauss_seidel_2nd(Temp,posX, posY, Bi, rr, dx, dy, Nx, Ny, tol, omega, pi,iter)

!   limpando pre formatação 
    implicit none

!   variáveis externas
    integer, intent(in) :: Nx, Ny
    integer, intent(out):: iter
    real(8), intent(in) :: dx,dy
    real(8), intent(in) :: Bi, rr, omega, tol, pi
    real(8), dimension(Nx), intent(in) :: posX
    real(8), dimension(Ny), intent(in) :: posY
    real(8), dimension(Nx,Ny), intent(inout) :: Temp


!   variáveis internas 
    integer :: i, j
    real(8) :: res, dTemp ! residuo e incremento
    real(8) :: resMax, dTempMax ! residuo maximo e incremento maximo
    real(8) :: residuo

!   inicializando o processo iterativo 
    iter = 0 
    do 
        iter = iter + 1     ! atualiza a iteração
        dTempMax = 0.0d0       ! zera o incremento maximo 
        resMax = 0.0d0      ! zera o resíduo maximo 

        ! loop no domínio interno 
        do i = 2,Nx-1
            do j = 2, Ny-1

                res = residuo(i,j,Temp,Nx,Ny,rr)    ! calcula resíduo 
                dTemp = -(res/(-2.0d0*(1.0d0 + rr)))    ! calcula o incremento 

                Temp(i,j) = Temp(i,j) + omega*dTemp ! atualiza a solução

                dTempMax = max(dTempmax,dabs(dTemp))
                resMax = max(resMax,dabs(res))
            end do
        end do
        
        ! atualizando condições de contorno 
            ! paredes verticais
        do j = 2, Ny-1

            ! x = 0 -> i = 1 : isolado
            i = 1 
            Temp(i,j) = (4.0d0*Temp(i+1,j) - Temp(i+2,j))/3.0d0

            ! x = vl -> i = Nx : convectivo
            i = Nx 
            Temp(i,j) = (4.0d0*Temp(i-1,j) - Temp(i-2,j))/(3.0d0 + 2.0d0*dx*Bi) 
        end do  

            ! paredes horizontais
        do i = 1, Nx    

            ! y = 0 -> j = 0: prescrito 
            j=1
            Temp(i,j) = 0.5d0 + 0.5d0*dsin(2.0d0*pi*posX(i) - 0.50d0*pi)

            ! y = vh -> j = Ny : isolado
            j = ny
            Temp(i,j) = (4.0d0*Temp(i,j-1) - Temp(i,j-2))/3.0d0
        end do 

    ! critétio de parada res -> 0 e incremento -> 0
    print *, iter, dTempMax,resMax
    if ((dTempMax .lt. tol) .and. (resMax .lt. tol)) exit 

    end do
end subroutine 
