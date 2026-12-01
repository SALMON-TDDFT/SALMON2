! Periodic point-pair gauge links. Equal-distance images share equal weight.
module hsex_peierls
  implicit none
  private
  public :: s_peierls_images,s_peierls_table,peierls_build,peierls_prepare,peierls_moments
  public :: peierls_phase
  type :: s_peierls_images
    private
    integer(8),allocatable :: first(:)
    integer,allocatable :: image(:)
    real(8),allocatable :: shift(:,:)
  end type
  type :: s_peierls_table
    private
    complex(8),allocatable :: phase(:),gradient(:,:),hessian(:,:,:)
  end type
contains
  subroutine nearest_images(cell,inverse,d,count,status,images)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    real(8),intent(in) :: cell(3,3),inverse(3,3),d(3)
    integer,intent(out) :: count,status
    integer,optional,intent(out) :: images(:,:)
    real(8) :: s(3),v(3),radius,best,value,tol,extent(3)
    integer :: lo(3),hi(3),n(3),i,j,k,pass
    integer(8) :: nodes,span
    count=0;status=1
    do i=1,3
      if(.not.ieee_is_finite(d(i)))return
    enddo
    s=matmul(inverse,d)
    do i=1,3
      if(.not.ieee_is_finite(s(i)))return
    enddo
    if(maxval(abs(s))>real(huge(1)-100,8))return
    n=-nint(s);v=d+matmul(cell,real(n,8));best=sum(v*v)
    if(.not.ieee_is_finite(best))return
    tol=128*epsilon(1d0)*max(1d0,sum(cell*cell),best)
    radius=sqrt(best+tol)
    do i=1,3
      extent(i)=sqrt(sum(inverse(i,:)**2))*radius+1d-10
      if(.not.ieee_is_finite(extent(i)))return
      if(abs(s(i))+extent(i)>real(huge(1)-100,8))return
    enddo
    lo=ceiling(-s-extent);hi=floor(-s+extent)
    nodes=1
    do i=1,3
      span=int(hi(i),8)-lo(i)+1
      if(span<1.or.span>1000000_8)return
      if(nodes>1000000_8/span)return
      nodes=nodes*span
    enddo
    do pass=1,2
      do k=lo(3),hi(3)
        do j=lo(2),hi(2)
          do i=lo(1),hi(1)
            n=[i,j,k];v=d+matmul(cell,real(n,8));value=sum(v*v)
            if(.not.ieee_is_finite(value))return
            if(pass==1)then
              best=min(best,value)
            else if(abs(value-best)<=tol)then
              count=count+1
              if(present(images))then
                if(size(images,1)/=3.or.size(images,2)<count)return
                images(:,count)=n
              endif
            endif
          enddo
        enddo
      enddo
    enddo
    if(count<1)return
    status=0
  end subroutine nearest_images

  subroutine peierls_build(cell,mesh,position,translation,first,nlocal,cache,status)
    use hsex_screen_math, only: screen_geometry
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    real(8),intent(in) :: cell(3,3),position(:,:),translation(:,:)
    integer,intent(in) :: mesh(3),first,nlocal
    type(s_peierls_images),intent(out) :: cache
    integer,intent(out) :: status
    real(8) :: super(3,3),rec(3,3),inverse(3,3),volume,d(3)
    integer,allocatable :: work(:,:),bank(:,:),larger(:,:)
    integer :: p,l,a,b,na,i,j,n,count,code,nbank,capacity
    integer(8) :: index,offset,entries,pair
    status=1
    if(any(mesh<1).or.nlocal<0.or.first<1)return
    if(size(position,1)/=3.or.size(translation,1)/=3)return
    na=size(position,2)
    if(na<1.or.size(translation,2)/=product(mesh))return
    if(nlocal>0.and.int(first,8)+nlocal-1>int(na,8)*na)return
    do j=1,na
      do i=1,3
        if(.not.ieee_is_finite(position(i,j)))return
      enddo
    enddo
    do j=1,size(translation,2)
      do i=1,3
        if(.not.ieee_is_finite(translation(i,j)))return
      enddo
    enddo
    do i=1,3
      super(:,i)=cell(:,i)*mesh(i)
    enddo
    call screen_geometry(super,rec,volume,code)
    if(code/=0)return
    inverse=transpose(rec)/(2*acos(-1d0))
    entries=int(nlocal,8)*size(translation,2)
    allocate(cache%first(entries+1),stat=code)
    if(code/=0)return
    cache%first(1)=1;index=0
    do l=1,size(translation,2)
      do p=1,nlocal
        pair=int(first,8)+p-2;a=int(mod(pair,int(na,8)))+1;b=int(pair/na)+1
        d=translation(:,l)-position(:,a)+position(:,b)
        call nearest_images(super,inverse,d,count,code)
        if(code/=0)return
        index=index+1;cache%first(index+1)=cache%first(index)+count
      enddo
    enddo
    allocate(cache%image(cache%first(entries+1)-1),bank(3,64),work(3,1),stat=code)
    if(code/=0)return
    capacity=64;nbank=0;index=0
    do l=1,size(translation,2)
      do p=1,nlocal
        index=index+1;count=int(cache%first(index+1)-cache%first(index))
        if(size(work,2)<count)then
          deallocate(work);allocate(work(3,count),stat=code)
          if(code/=0)return
        endif
        pair=int(first,8)+p-2;a=int(mod(pair,int(na,8)))+1;b=int(pair/na)+1
        d=translation(:,l)-position(:,a)+position(:,b)
        call nearest_images(super,inverse,d,count,code,work)
        if(code/=0)return
        offset=cache%first(index)
        do j=1,count
          n=0
          do i=1,nbank
            if(all(bank(:,i)==work(:,j)))then
              n=i;exit
            endif
          enddo
          if(n==0)then
            if(nbank==capacity)then
              allocate(larger(3,2*capacity),stat=code)
              if(code/=0)return
              larger(:,:capacity)=bank;call move_alloc(larger,bank);capacity=2*capacity
            endif
            nbank=nbank+1;n=nbank;bank(:,n)=work(:,j)
          endif
          cache%image(offset+j-1)=n
        enddo
      enddo
    enddo
    allocate(cache%shift(3,nbank),stat=code)
    if(code/=0)return
    cache%shift=matmul(super,real(bank(:,:nbank),8));status=0
  end subroutine peierls_build

  subroutine peierls_prepare(cache,ac,table,status)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    type(s_peierls_images),intent(in) :: cache
    real(8),intent(in) :: ac(3)
    type(s_peierls_table),intent(out) :: table
    integer,intent(out) :: status
    integer :: i,j,k,n
    real(8) :: angle
    status=1
    if(.not.allocated(cache%shift))return
    do i=1,3
      if(.not.ieee_is_finite(ac(i)))return
    enddo
    n=size(cache%shift,2)
    allocate(table%phase(n),table%gradient(3,n),table%hessian(3,3,n),stat=i)
    if(i/=0)return
    do k=1,n
      angle=dot_product(ac,cache%shift(:,k))
      if(.not.ieee_is_finite(angle))return
      table%phase(k)=exp(cmplx(0d0,angle,8))
      do i=1,3
        table%gradient(i,k)=cmplx(0d0,cache%shift(i,k),8)*table%phase(k)
        if(.not.ieee_is_finite(real(table%gradient(i,k),8)))return
        if(.not.ieee_is_finite(aimag(table%gradient(i,k))))return
        do j=1,3
          table%hessian(i,j,k)=-cache%shift(i,k)*cache%shift(j,k)*table%phase(k)
          if(.not.ieee_is_finite(real(table%hessian(i,j,k),8)))return
          if(.not.ieee_is_finite(aimag(table%hessian(i,j,k))))return
        enddo
      enddo
    enddo
    status=0
  end subroutine peierls_prepare

  subroutine peierls_moments(cache,table,index,f,df,d2f,multiplicity)
    implicit none
    type(s_peierls_images),intent(in) :: cache
    type(s_peierls_table),intent(in) :: table
    integer(8),intent(in) :: index
    complex(8),intent(out) :: f,df(3),d2f(3,3)
    integer,optional,intent(out) :: multiplicity
    integer(8) :: j,count
    integer :: k
    f=0d0;df=0d0;d2f=0d0
    count=cache%first(index+1)-cache%first(index)
    do j=cache%first(index),cache%first(index+1)-1
      k=cache%image(j)
      f=f+table%phase(k);df=df+table%gradient(:,k);d2f=d2f+table%hessian(:,:,k)
    enddo
    f=f/count;df=df/count;d2f=d2f/count
    if(present(multiplicity))multiplicity=int(count)
  end subroutine peierls_moments

  ! Image-averaged phase and, optionally, its first A derivative. Cheaper than
  ! peierls_moments on the per-stage pair loop, which never needs the Hessian.
  subroutine peierls_phase(cache,table,index,f,multiplicity,df)
    implicit none
    type(s_peierls_images),intent(in) :: cache
    type(s_peierls_table),intent(in) :: table
    integer(8),intent(in) :: index
    complex(8),intent(out) :: f
    integer,intent(out) :: multiplicity
    complex(8),optional,intent(out) :: df(3)
    integer(8) :: j,first,last
    first=cache%first(index);last=cache%first(index+1)-1
    multiplicity=int(last-first+1)
    if(multiplicity==1)then
      f=table%phase(cache%image(first))
      if(present(df))df=table%gradient(:,cache%image(first))
      return
    endif
    f=0d0
    do j=first,last
      f=f+table%phase(cache%image(j))
    enddo
    f=f/multiplicity
    if(present(df))then
      df=0d0
      do j=first,last
        df=df+table%gradient(:,cache%image(j))
      enddo
      df=df/multiplicity
    endif
  end subroutine peierls_phase
end module hsex_peierls
