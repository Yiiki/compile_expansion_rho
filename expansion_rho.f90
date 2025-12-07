program expansion
implicit none
! ./expansion.x OUT.RHO 9 9 9
! OUT.RHO
! 9,9,9
! 0.5, 0.5, 0.5  ! the original point is going to be put in that fractional coo in new config
integer*4 :: new_unit
character*256 :: frho,fout
integer*4 :: nx,ny,nz, n1,n2,n3, m1,m2,m3
real*8 :: c1,c2,c3, AL(3,3)
logical :: iqst
type rho_data
  integer*4 :: n1,n2,n3,nnodes_tmp
  real*8 :: AL(3,3)
  real*8,allocatable,dimension(:,:,:) :: rho
end type rho_data
type config
  integer*4 :: natom
  real*8 :: AL(3,3)
  integer*4,allocatable :: tatom(:),matom(:,:)
  real*8,allocatable :: xatom(:,:)
end type config
type(rho_data) :: rho_in, rho_ou

inquire(file="expansion_rho.input",exist=iqst)
if(.not.iqst) then
  write(6,*) "input file missing, stop"
  stop
end if

call read_input("expansion_rho.input")

inquire(file=trim(frho),exist=iqst)
if(.not.iqst) then
  write(6,*) "rho input file missing, stop"
  write(6,*) trim(frho)
  stop
end if

call read_rho(frho,rho_in)

call expansion_rho()

call write_rho(fout,rho_ou)

write(6,*) "finish"

contains
subroutine expansion_rho()
implicit none
integer*4 :: i,j,k,u,v,w
m1=rho_in%n1*nx
m2=rho_in%n2*ny
m3=rho_in%n3*nz
AL=0.d0
AL(1,1)=rho_in%AL(1,1)*nx
AL(2,2)=rho_in%AL(2,2)*ny
AL(3,3)=rho_in%AL(3,3)*nz
allocate(rho_ou%rho(m1,m2,m3))
rho_ou%rho=0.d0
do k=1,m3
w=mod(k-1-nint(c3*m3)+5*m3, rho_in%n3)+1
do j=1,m2
v=mod(j-1-nint(c2*m2)+5*m2, rho_in%n2)+1
do i=1,m1
u=mod(i-1-nint(c1*m1)+5*m1, rho_in%n1)+1
rho_ou%rho(i,j,k)=rho_in%rho(u,v,w)
end do
end do
end do
rho_ou%n1=m1
rho_ou%n2=m2
rho_ou%n3=m3
rho_ou%nnodes_tmp=1
rho_ou%AL=AL
end subroutine expansion_rho

subroutine read_input(file)
implicit none
character(len=*) :: file
open(newunit=new_unit,file=trim(file))
rewind(new_unit)
read(new_unit,*) frho
read(new_unit,*) nx,ny,nz
read(new_unit,*) c1,c2,c3
close(new_unit)
write(fout,141) trim(frho),nx,ny,nz
141 format(A,".",I0,"x",I0,"x",I0)
! report what read in
write(6,*) "input: ", trim(frho)
write(6,*) "output:", trim(fout)
write(6,*) "with origin of input shift to "
write(6,*) c1,c2,c3
write(6,*) "of the output config"
end subroutine read_input
subroutine write_rho(file,p)
implicit none
character(len=*) :: file
type(rho_data) :: p
integer*4 :: n1,n2,n3,nnodes_tmp,nr_n,iread,i,j,k,ii,jj
real*8 :: AL(3,3)
real*8,allocatable :: vr0(:,:,:),vr_tmp(:)
nnodes_tmp=p%nnodes_tmp
n1=p%n1
n2=p%n2
n3=p%n3
AL=p%AL     
allocate(vr0(n1,n2,n3))
vr0=p%rho
open(13,file=trim(adjustl(file)),form="unformatted")
rewind(13)
write(13) n1,n2,n3,nnodes_tmp
write(13) AL
nr_n=(n1*n2*n3)/nnodes_tmp
allocate(vr_tmp(nr_n))
do iread=1,nnodes_tmp
   do ii=1,nr_n
      jj=ii+(iread-1)*nr_n
      i=(jj-1)/(n2*n3)+1
      j=(jj-1-(i-1)*n2*n3)/n3+1
      k=jj-(i-1)*n2*n3-(j-1)*n3
      vr_tmp(ii)=vr0(i,j,k)
   enddo
   if(iread.eq.1) then
   write(6,*) "vr_tmp first 9 "
   write(6,'(3(E14.7,1x))') vr_tmp(1:3)
   write(6,'(3(E14.7,1x))') vr_tmp(4:6)
   write(6,'(3(E14.7,1x))') vr_tmp(7:9)
   endif
   write(13) vr_tmp
enddo
close(13)
deallocate(vr0)
deallocate(vr_tmp)
end subroutine write_rho

subroutine read_rho(file,p)
implicit none
character(len=*) :: file
type(rho_data) :: p
integer*4 :: n1,n2,n3,nnodes_tmp,nr_n,iread,i,j,k,ii,jj
real*8 :: AL(3,3)
real*8,allocatable :: vr0(:,:,:),vr_tmp(:)
open(11,file=trim(adjustl(file)),form="unformatted")
rewind(11)
read(11) n1,n2,n3,nnodes_tmp
read(11) AL
nr_n=(n1*n2*n3)/nnodes_tmp
allocate(vr0(n1,n2,n3))
allocate(vr_tmp(nr_n))
do iread=1,nnodes_tmp
   read(11) vr_tmp
   if(iread.eq.1) then
   write(6,*) "read file1 ..."
   write(6,*) "vr_tmp first 9 "
   write(6,'(3(E14.7,1x))') vr_tmp(1:3)
   write(6,'(3(E14.7,1x))') vr_tmp(4:6)
   write(6,'(3(E14.7,1x))') vr_tmp(7:9)
  endif
  do ii=1,nr_n
      jj=ii+(iread-1)*nr_n
      i=(jj-1)/(n2*n3)+1
      j=(jj-1-(i-1)*n2*n3)/n3+1
      k=jj-(i-1)*n2*n3-(j-1)*n3
      vr0(i,j,k)=vr_tmp(ii)
   enddo
enddo
close(11)
deallocate(vr_tmp)
p%n1=n1
p%n2=n2
p%n3=n3
p%nnodes_tmp=nnodes_tmp
p%AL=AL
allocate(p%rho(n1,n2,n3))
p%rho=vr0
deallocate(vr0)
end subroutine read_rho

subroutine read_config(file,cfg)
implicit none
integer*4 :: new_unit,iatom
character(len=*) :: file
type(config) :: cfg
open(newunit=new_unit,file=trim(file))
rewind(new_unit)
read(new_unit,*) cfg%natom
read(new_unit,*) ! "LATTICE"
read(new_unit,*) cfg%AL(:,1)
read(new_unit,*) cfg%AL(:,2)
read(new_unit,*) cfg%AL(:,3)
read(new_unit,*) ! "POSITION"
allocate(cfg%tatom(cfg%natom))
allocate(cfg%matom(3,cfg%natom))
allocate(cfg%xatom(3,cfg%natom))
do iatom=1,cfg%natom
read(new_unit,*) cfg%tatom(iatom),cfg%xatom(1:3,iatom),cfg%matom(1:3,iatom)
end do
close(new_unit)
end subroutine read_config



end program expansion
