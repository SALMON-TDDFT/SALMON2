program check_nonorthogonal_stencil
  use stencil_sub, only: zstencil_nonorthogonal
#ifdef STENCIL_BENCHMARK
  use stencil_reference, only: old_stencil => zstencil_nonorthogonal
#endif
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer :: n,is(3),ie(3),lo(3),hi(3),ix,iy,iz,a,b,d,j,trial,repeat,mode
  integer,allocatable :: idx(:),idy(:),idz(:)
  complex(8),allocatable :: x(:,:,:),y(:,:,:),expected(:,:,:),work(:,:,:,:)
  real(8),allocatable :: v(:,:,:)
  real(8) :: lap(4,3),nab(4,3),bk(3),f(6),lap0,pi,theta(3),symbol,sn(3),cs(3),err,scale
  real(8) :: times(9,2),checksum
  integer(8) :: first_tick,last_tick,rate
  complex(8),parameter :: zi=(0d0,1d0)
  character(64) :: arg
  logical :: benchmark
  benchmark=.false.
  call get_command_argument(1,arg)
  benchmark=trim(arg)=='benchmark'
  pi=acos(-1d0);bk=[.21d0,-.17d0,.08d0];f=[1.3d0,.9d0,1.1d0,-.4d0,.3d0,-.2d0];lap0=.7d0
  do d=1,3
    lap(:,d)=[8d0/5d0,-1d0/5d0,8d0/315d0,-1d0/560d0]*(1d0+.1d0*d)
    nab(:,d)=[4d0/5d0,-1d0/5d0,4d0/105d0,-1d0/280d0]*(1d0+.05d0*d)
  enddo
  do trial=1,3
    n=merge(12,7,trial==1)
    if(trial==3)n=4
    is=[-2,3,0];ie=is+[n,n-1,n+1]-1;lo=is-[1,2,1];hi=ie+[2,1,1]
    call prepare()
    theta=2d0*pi*[2d0/n,-1d0/(n-1),1d0/(n+1)]
    v=.4d0
    do iz=lo(3),hi(3)
      do iy=lo(2),hi(2)
        do ix=lo(1),hi(1)
          x(ix,iy,iz)=exp(zi*sum(theta*([ix,iy,iz]-is)))
        enddo
      enddo
    enddo
    do d=1,3
      sn(d)=0d0;cs(d)=0d0
      do j=1,4
        sn(d)=sn(d)+2d0*nab(j,d)*sin(j*theta(d))
        cs(d)=cs(d)+2d0*lap(j,d)*cos(j*theta(d))
      enddo
    enddo
    symbol=.4d0+lap0-.5d0*sum(f(:3)*cs)+sum(bk*sn) &
      +.5d0*(f(4)*sn(2)*sn(3)+f(5)*sn(1)*sn(3)+f(6)*sn(1)*sn(2))
    call zstencil_nonorthogonal(lo,hi,is,ie,idx,idy,idz,x,y,v,lap0,lap,nab,bk,f)
    err=maxval(abs(y(is(1):ie(1),is(2):ie(2),is(3):ie(3))- &
      symbol*x(is(1):ie(1),is(2):ie(2),is(3):ie(3))))
    if(err>2d-12*max(1d0,abs(symbol)))error stop 'Fourier symbol mismatch'
    do iz=lo(3),hi(3)
      do iy=lo(2),hi(2)
        do ix=lo(1),hi(1)
          x(ix,iy,iz)=cmplx(sin(.17d0*ix+.23d0*iy-.31d0*iz),cos(.37d0*ix-.19d0*iy+.13d0*iz),8)
        enddo
      enddo
    enddo
    do iz=is(3),ie(3)
      do iy=is(2),ie(2)
        do ix=is(1),ie(1)
          v(ix,iy,iz)=.4d0+.03d0*sin(dble(ix+iy+iz))
        enddo
      enddo
    enddo
    call reference()
    call zstencil_nonorthogonal(lo,hi,is,ie,idx,idy,idz,x,y,v,lap0,lap,nab,bk,f)
    call compare(y)
#ifdef STENCIL_BENCHMARK
    call old_stencil(lo,hi,is,ie,idx,idy,idz,x,work(:,:,:,1),v,lap0,lap,nab,bk,f)
    call compare(work(:,:,:,1))
    err=maxval(abs(y(is(1):ie(1),is(2):ie(2),is(3):ie(3))- &
      work(is(1):ie(1),is(2):ie(2),is(3):ie(3),1)))
    if(err>2d-13*scale)error stop 'archived stencil mismatch'
    write(*,'(a,i4,es14.5)')'NONORTHOGONAL_ARCHIVE_MATCH grid/error ',n,err
#endif
    !$omp parallel do private(j)
    do j=1,8
      call zstencil_nonorthogonal(lo,hi,is,ie,idx,idy,idz,x,work(:,:,:,j),v,lap0,lap,nab,bk,f)
    enddo
    !$omp end parallel do
    do j=1,8
      call compare(work(:,:,:,j))
    enddo
    write(*,'(a,i4,es14.5)')'NONORTHOGONAL_NUMERIC_PASS grid/error ',n,err
    call clear()
  enddo
#ifdef STENCIL_BENCHMARK
  if(benchmark)then
    call system_clock(count_rate=rate)
    checksum=0d0
    do trial=1,3
      n=12
      if(trial==2)n=24
      if(trial==3)n=40
      is=1;ie=n;lo=is;hi=ie
      call prepare()
      do iz=1,n
        do iy=1,n
          do ix=1,n
            x(ix,iy,iz)=cmplx(sin(.17d0*ix+.23d0*iy-.31d0*iz),cos(.37d0*ix-.19d0*iy+.13d0*iz),8)
          enddo
        enddo
      enddo
      v=.4d0
      repeat=max(8,2000000/n**3)
      do a=1,9
        do b=1,2
          mode=1+mod(a+b,2)
          call system_clock(first_tick)
          do j=1,repeat
            if(mode==1)then
              call old_stencil(lo,hi,is,ie,idx,idy,idz,x,y,v,lap0,lap,nab,bk,f)
            else
              call zstencil_nonorthogonal(lo,hi,is,ie,idx,idy,idz,x,y,v,lap0,lap,nab,bk,f)
            endif
          enddo
          call system_clock(last_tick)
          times(a,mode)=dble(last_tick-first_tick)/rate/repeat
          checksum=checksum+real(y(is(1),is(2),is(3)),8)
        enddo
      enddo
      do mode=1,2
        call sort(times(:,mode))
      enddo
      write(*,'(a,i5,i7,7es17.8)')'NONORTHOGONAL_BENCH ',n,repeat,times(5,:),times(5,1)/times(5,2), &
        times(1,:),times(9,:)
      call clear()
    enddo
    write(*,'(a,es24.15)')'BENCH_CHECKSUM ',checksum
  endif
#endif
contains
  subroutine prepare()
    implicit none
    integer :: i
    allocate(idx(is(1)-4:ie(1)+4),idy(is(2)-4:ie(2)+4),idz(is(3)-4:ie(3)+4))
    do i=lbound(idx,1),ubound(idx,1)
      idx(i)=is(1)+modulo(i-is(1),ie(1)-is(1)+1)
    enddo
    do i=lbound(idy,1),ubound(idy,1)
      idy(i)=is(2)+modulo(i-is(2),ie(2)-is(2)+1)
    enddo
    do i=lbound(idz,1),ubound(idz,1)
      idz(i)=is(3)+modulo(i-is(3),ie(3)-is(3)+1)
    enddo
    allocate(x(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3)),y(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3)))
    allocate(expected(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3)))
    allocate(work(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3),8))
    allocate(v(is(1):ie(1),is(2):ie(2),is(3):ie(3)))
  end subroutine
  subroutine clear()
    implicit none
    deallocate(idx,idy,idz,x,y,expected,work,v)
  end subroutine
  function value(offset) result(z)
    implicit none
    integer,intent(in) :: offset(3)
    complex(8) :: z
    z=x(idx(ix+offset(1)),idy(iy+offset(2)),idz(iz+offset(3)))
  end function
  subroutine reference()
    implicit none
    integer :: p(3),step,other,e1,e2,u1,u2,sg1,sg2
    complex(8) :: z
    do iz=is(3),ie(3)
      do iy=is(2),ie(2)
        do ix=is(1),ie(1)
          z=(v(ix,iy,iz)+lap0)*x(ix,iy,iz)
          do step=1,4
            do other=1,3
              p=0;p(other)=step
              z=z-.5d0*f(other)*lap(step,other)*(value(p)+value(-p)) &
                -zi*bk(other)*nab(step,other)*(value(p)-value(-p))
            enddo
          enddo
          do other=4,6
            e1=2;e2=3
            if(other==5)e1=1
            if(other==6)then
              e1=1;e2=2
            endif
            do u1=1,4
              do u2=1,4
                do sg1=-1,1,2
                  do sg2=-1,1,2
                    p=0;p(e1)=sg1*u1;p(e2)=sg2*u2
                    z=z-.5d0*f(other)*nab(u1,e1)*nab(u2,e2)*sg1*sg2*value(p)
                  enddo
                enddo
              enddo
            enddo
          enddo
          expected(ix,iy,iz)=z
        enddo
      enddo
    enddo
  end subroutine
  subroutine compare(actual)
    implicit none
    complex(8),intent(in) :: actual(lo(1):,lo(2):,lo(3):)
    integer :: i,j,k
    err=0d0;scale=1d0
    do k=is(3),ie(3)
      do j=is(2),ie(2)
        do i=is(1),ie(1)
          if(.not.ieee_is_finite(real(actual(i,j,k),8)))error stop 'nonfinite stencil real output'
          if(.not.ieee_is_finite(aimag(actual(i,j,k))))error stop 'nonfinite stencil imaginary output'
          err=max(err,abs(actual(i,j,k)-expected(i,j,k)))
          scale=max(scale,abs(expected(i,j,k)))
        enddo
      enddo
    enddo
    if(err>2d-12*scale)error stop 'independent mixed-derivative convolution mismatch'
  end subroutine
  subroutine sort(a)
    implicit none
    real(8),intent(inout) :: a(:)
    real(8) :: t
    integer :: i,j
    do i=2,size(a)
      t=a(i);j=i-1
      do while(j>=1)
        if(a(j)<=t)exit
        a(j+1)=a(j);j=j-1
      enddo
      a(j+1)=t
    enddo
  end subroutine
end program
