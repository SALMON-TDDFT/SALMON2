! Exact periodic-image lookup on a regular box grid, without a pair/R-sized map.
module hsex_peierls_grid
  use hsex_peierls, only: s_peierls_images,s_peierls_table
  implicit none
  private
  public :: s_peierls_grid,s_peierls_grid_table,peierls_grid_build,peierls_grid_prepare,peierls_grid_phase
  public :: s_peierls_grid_values,peierls_grid_expand,peierls_grid_offsets,peierls_grid_batch
  type :: s_peierls_grid_values
    private
    integer :: lower(3)=0,stride(3)=0
    integer,allocatable :: translation(:),multiplicity(:)
    complex(8),allocatable :: phase(:),gradient(:,:)
  end type
  type :: s_peierls_grid
    private
    type(s_peierls_images) :: images
    integer :: boxes=0,mesh(3)=0
    integer,allocatable :: lattice(:,:)
    real(8) :: super(3,3)=0d0
  end type
  type :: s_peierls_grid_table
    private
    type(s_peierls_table) :: images
    complex(8) :: wrap_phase(-1:1,-1:1,-1:1)
    real(8) :: wrap_shift(3,-1:1,-1:1,-1:1)
  end type
contains
  subroutine peierls_grid_build(cell,mesh,boxes,translation,cache,status)
    use hsex_peierls, only: peierls_build
    use hsex_screen_math, only: screen_geometry,screen_sites,screen_finite
    implicit none
    real(8),intent(in) :: cell(3,3),translation(:,:)
    integer,intent(in) :: mesh(3),boxes
    type(s_peierls_grid),intent(out) :: cache
    integer,intent(out) :: status
    real(8),allocatable :: displacements(:,:)
    integer,allocatable :: sites(:,:)
    real(8) :: rec(3,3),volume,frac(3),position(3,1)
    integer :: i,d,count,code
    status=1
    if(boxes<1.or.any(mesh<1))return
    if(size(translation,1)/=3.or.size(translation,2)/=product(mesh))return
    if(.not.screen_finite(translation))return
    call screen_geometry(cell,rec,volume,code)
    if(code/=0)return
    cache%boxes=boxes;cache%mesh=mesh*boxes
    allocate(cache%lattice(3,size(translation,2)),stat=code)
    if(code/=0)return
    do i=1,size(translation,2)
      frac=matmul(transpose(rec),translation(:,i))/(2*acos(-1d0))
      if(maxval(abs(frac-nint(frac)))>1d-9)return
      cache%lattice(:,i)=nint(frac)
    enddo
    do d=1,3
      cache%super(:,d)=cell(:,d)*mesh(d)
    enddo
    count=product(cache%mesh)
    allocate(sites(3,count),displacements(3,count),stat=code)
    if(code/=0)return
    call screen_sites(cache%mesh,sites)
    displacements=matmul(cell,real(sites,8)/boxes);position=0d0
    ! A fictitious finer primitive cell gives the same physical supercell.
    ! With one point per cell, PEIERLS_BUILD stores each unique displacement once.
    call peierls_build(cell/boxes,cache%mesh,position,displacements,1,1,cache%images,status)
  end subroutine

  subroutine peierls_grid_prepare(cache,ac,table,status)
    use hsex_peierls, only: peierls_prepare
    implicit none
    type(s_peierls_grid),intent(in) :: cache
    real(8),intent(in) :: ac(3)
    type(s_peierls_grid_table),intent(out) :: table
    integer,intent(out) :: status
    block
      integer :: i,j,k
      real(8) :: shift(3)
      call peierls_prepare(cache%images,ac,table%images,status)
      if(status/=0)return
      do k=-1,1
        do j=-1,1
          do i=-1,1
            shift=matmul(cache%super,real([i,j,k],8))
            table%wrap_shift(:,i,j,k)=shift
            table%wrap_phase(i,j,k)=exp(cmplx(0d0,-dot_product(ac,shift),8))
          enddo
        enddo
      enddo
    end block
  end subroutine

  subroutine peierls_grid_phase(cache,table,ac,pair,r,f,multiplicity,df)
    implicit none
    type(s_peierls_grid),intent(in) :: cache
    type(s_peierls_grid_table),intent(in) :: table
    real(8),intent(in) :: ac(3)
    integer,intent(in) :: pair,r
    complex(8),intent(out) :: f
    integer,intent(out) :: multiplicity
    complex(8),optional,intent(out) :: df(3)
    integer :: a,b,n,ia(3),ib(3),delta(3)
    n=cache%boxes;a=mod(pair-1,n**3);b=(pair-1)/n**3
    ia=[mod(a,n),mod(a/n,n),a/n**2];ib=[mod(b,n),mod(b/n,n),b/n**2]
    delta=cache%lattice(:,r)*n-ia+ib
    call displacement_phase(cache,table,ac,delta,f,multiplicity,df)
  end subroutine

  subroutine displacement_phase(cache,table,ac,delta,f,multiplicity,df)
    use hsex_peierls, only: peierls_phase
    implicit none
    type(s_peierls_grid),intent(in) :: cache
    type(s_peierls_grid_table),intent(in) :: table
    real(8),intent(in) :: ac(3)
    integer,intent(in) :: delta(3)
    complex(8),intent(out) :: f
    integer,intent(out) :: multiplicity
    complex(8),optional,intent(out) :: df(3)
    integer :: site(3),wrap(3)
    integer(8) :: index
    complex(8) :: phase,g(3)
    real(8) :: shift(3)
    site=modulo(delta,cache%mesh)
    where(2*site>=cache%mesh)site=site-cache%mesh
    wrap=(delta-site)/cache%mesh
    site=modulo(site,cache%mesh)
    index=1_8+site(1)+int(cache%mesh(1),8)*(site(2)+int(cache%mesh(2),8)*site(3))
    if(all(abs(wrap)<=1))then
      shift=table%wrap_shift(:,wrap(1),wrap(2),wrap(3))
      phase=table%wrap_phase(wrap(1),wrap(2),wrap(3))
    else
      shift=matmul(cache%super,real(wrap,8))
      phase=exp(cmplx(0d0,-dot_product(ac,shift),8))
    endif
    if(present(df))then
      call peierls_phase(cache%images,table%images,index,f,multiplicity,g)
      df=phase*(g-cmplx(0d0,1d0,8)*shift*f)
    else
      call peierls_phase(cache%images,table%images,index,f,multiplicity)
    endif
    f=phase*f
  end subroutine

  ! Tabulate every possible regular-grid displacement, not every pair/R.
  ! Its extent is only (mesh+1)*boxes-1 per axis. Equal-image averaging and
  ! wrap derivatives are evaluated by the same scalar routine as the reference.
  subroutine peierls_grid_expand(cache,ac,values,status,max_bytes)
    use hsex_screen_math, only: screen_finite
    implicit none
    type(s_peierls_grid),intent(in) :: cache
    real(8),intent(in) :: ac(3)
    type(s_peierls_grid_values),intent(out) :: values
    integer,intent(out) :: status
    type(s_peierls_grid_table) :: table
    integer(8),optional,intent(in) :: max_bytes
    integer :: extent(3),i,j,k,index,delta(3),l
    integer(8) :: total
    values%lower=minval(cache%lattice,dim=2)*cache%boxes-cache%boxes+1
    extent=(maxval(cache%lattice,dim=2)-minval(cache%lattice,dim=2))*cache%boxes+2*cache%boxes-1
    total=product(int(extent,8))
    status=2 ! Exact scalar fallback: the expanded cache exceeds its budget/index range.
    if(total<1.or.total>huge(index))return
    if(present(max_bytes))then
      if(68_8*total+4_8*size(cache%lattice,2)>max_bytes)return
    endif
    call peierls_grid_prepare(cache,ac,table,status)
    if(status/=0)then
      status=1;return
    endif
    values%stride=[1,extent(1),extent(1)*extent(2)]
    allocate(values%phase(total),values%gradient(3,total),values%multiplicity(total), &
      values%translation(size(cache%lattice,2)),stat=status)
    if(status/=0)then
      status=1;return
    endif
    do l=1,size(cache%lattice,2)
      values%translation(l)=sum(cache%lattice(:,l)*cache%boxes*values%stride)
    enddo
    !$omp parallel do collapse(2) schedule(static) private(i,index,delta)
    do k=0,extent(3)-1
      do j=0,extent(2)-1
        do i=0,extent(1)-1
          delta=[i,j,k]+values%lower
          index=1+i+extent(1)*(j+extent(2)*k)
          call displacement_phase(cache,table,ac,delta,values%phase(index), &
            values%multiplicity(index),values%gradient(:,index))
        enddo
      enddo
    enddo
    !$omp end parallel do
    status=1
    if(.not.screen_finite(values%phase).or..not.screen_finite(values%gradient))return
    status=0
  end subroutine

  subroutine peierls_grid_offsets(cache,values,first,offsets)
    implicit none
    type(s_peierls_grid),intent(in) :: cache
    type(s_peierls_grid_values),intent(in) :: values
    integer,intent(in) :: first
    integer,intent(out) :: offsets(:)
    integer :: i,a,b,n,ia(3),ib(3)
    n=cache%boxes
    do i=1,size(offsets)
      a=mod(first+i-2,n**3);b=(first+i-2)/n**3
      ia=[mod(a,n),mod(a/n,n),a/n**2];ib=[mod(b,n),mod(b/n,n),b/n**2]
      offsets(i)=1+sum((ib-ia-values%lower)*values%stride)
    enddo
  end subroutine

  subroutine peierls_grid_batch(values,offsets,r,f,multiplicity,df)
    implicit none
    type(s_peierls_grid_values),intent(in) :: values
    integer,intent(in) :: offsets(:),r
    complex(8),intent(out) :: f(:)
    integer,intent(out) :: multiplicity(:)
    complex(8),optional,intent(out) :: df(:,:)
    integer :: i,index
    do i=1,size(offsets)
      index=offsets(i)+values%translation(r)
      f(i)=values%phase(index);multiplicity(i)=values%multiplicity(index)
    enddo
    if(present(df))then
      do i=1,size(offsets)
        index=offsets(i)+values%translation(r)
        df(:,i)=values%gradient(:,index)
      enddo
    endif
  end subroutine
end module
