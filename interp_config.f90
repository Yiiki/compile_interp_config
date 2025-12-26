program main
implicit none
character*256 :: filename1,filename2,fout,fmt
real*8 :: AL(3,3),AL0(3,3),dx(3),dr,dist,xatom(3)
integer*4 :: i,natom,natom0,j,itype,imov(3),ncond,icond,iex
real*8,allocatable,dimension(:,:) :: xyz,xyz1
integer*4,allocatable,dimension(:,:) :: mov,acond
integer*4,allocatable,dimension(:) :: tatom,pickj,idx

!call getarg(1,filename1)
!call getarg(2,filename2)
!call getarg(3,fout)
open(11,file="interp.input")
rewind(11)
read(11,*) filename1
read(11,*) filename2
read(11,*) fout ! filename2 to be changed and output
read(11,*) ! "exclude i-j pair" in file1 and file2
read(11,*) ncond
allocate(acond(2,ncond))
do i=1,ncond
read(11,*) acond(1:2,i)
enddo
close(11)
! match atom in 2 with atom in 1
! by the shortest link

!call getarg(1,filename)
open(11,file=trim(adjustl(filename2)))
rewind(11)
read(11,*) natom
read(11,*)
read(11,*) AL(:,1)
read(11,*) AL(:,2)
read(11,*) AL(:,3)
read(11,*)
allocate(tatom(natom))
allocate(xyz(3,natom))
allocate(mov(3,natom))
do i=1,natom
read(11,*) tatom(i),xyz(:,i),mov(:,i)
enddo
close(11)


open(11,file=trim(adjustl(filename1)))
rewind(11)
read(11,*) natom0
if(natom.ne.natom0) then
write(6,*) "wrong natom, stop"
write(6,*) natom,natom0
stop
endif
read(11,*)
read(11,*) AL0(:,1)
read(11,*) AL0(:,2)
read(11,*) AL0(:,3)
if(maxval(abs(AL-AL0)).GT.1d-6) then
write(6,*) "wrong AL, STOP"
write(6,*) AL
write(6,*) AL0
STOP
ENDIF
read(11,*)
!allocate(tatom0(natom))
allocate(xyz1(3,natom))
!allocate(mov0(3,natom))
allocate(idx(natom))
allocate(pickj(natom))
! idx(Y)=X, means X-th atom in filename2 is linked to Y-th atom in filename1
pickj(1:natom)=1
do i=1,natom
   read(11,*) itype,xatom,imov
   ! find the closest atom in filename1
   dist=1.d8
   do j=1,natom
      iex=0
      do icond=1,ncond
      if(i.eq.acond(1,icond).and.j.eq.acond(2,icond)) iex=1
      enddo
      if(iex.eq.1) cycle          ! this i-j pair is disabled
      if(pickj(j).eq.0) cycle     ! this j is disabled due to has been picked before
      if(tatom(j).ne.itype) cycle ! at least, only two same type atoms allowed be linked
      dx=dist_min3(xyz(1:3,j)-xatom)
      dr=get_dist(dx,AL)
      if(dr.lt.dist) then
      idx(i)=j
      dist=dr
      xyz1(1:3,j)=dx+xatom
      endif
   enddo
   ! mark the picked j, and disable its right
   pickj(idx(i))=0 ! this j will never be accessed
enddo
close(11)


! write
!call getarg(2,filename)
open(11,file=trim(adjustl(fout)))
rewind(11)
write(11,*) natom
write(11,*) "LATTICE"
fmt='(3(1x,E18.10E2))'
write(11,fmt) AL(:,1)
write(11,fmt) AL(:,2)
write(11,fmt) AL(:,3)
write(11,*) "POSITION"
do j=1,natom
!xyz(3,i)=mod(1.d0-xyz(3,i)+100.d0,1.d0)
i=idx(j)
write(11,"(I4,3(1x,F16.9),3x,3(I3))") tatom(i),xyz1(:,i),mov(:,i)
enddo
close(11)

    contains
            ! dist_min get the minimum distance vector
            ! within lattice algebra
            !
            !             y
            !         o   ^   o y = 0.5
            !        /    |  /
            !       /     | /
            !      /      |/     ...
            !   --+---+---+---+---+-> x
            !  ...  -0.5 /|  0.5 /
            !           / |     /
            !          /  |    /
            !         +   |   +  y = -0.5
            !             |
            !
        function dist_min(x) result(y)
                implicit none
                real*8,intent(in) :: x
                real*8 :: y
                y=mod(mod(x,1.d0)+1.5d0,1.d0)-0.5d0
        end
        function dist_min3(x) result(y)
                implicit none
                real*8,intent(in) :: x(3)
                real*8 :: y(3)
                y=mod(mod(x,1.d0)+1.5d0,1.d0)-0.5d0
        end
        function get_dist(x,AL) result(y)
                implicit none
                real*8,intent(in) :: x(3),AL(3,3)
                real*8 :: xtmp(3)
                real*8 :: y
                xtmp=matmul(AL,x)
                y=dsqrt(sum(xtmp*xtmp))
        end
        subroutine find_nnrst(dist,mbcn,idn,num)
                integer*4 :: num
                real*8 dist(num)
                integer*4 mbcn,idn(mbcn),tmp(1)
                integer*4 :: i
                do i=1,mbcn
                tmp=minloc(dist,dist.gt.1.d-8)
                idn(i)=tmp(1)
                dist(idn(i))=0.d0
                enddo
                return
        end

 !      stop
        end

!end
