! Scalar isotropic RSH model fitted to local-field-corrected dielectric heads.
module rsh_parameters
  implicit none
  private
  public :: s_rsh_parameters,rsh_model,rsh_fit,rsh_kernel,rsh_write,rsh_read
  type s_rsh_parameters
    character(160) :: source='LDA/LSDA static RPA W'
    real(8) :: alpha=0d0,mu=0d0,rms=0d0,qmin=0d0,qmax=0d0,epsilon=0d0
    real(8) :: epsilon_tensor(3,3)=0d0
    logical :: trace=.false.
    integer :: samples=0
  end type
contains
  pure real(8) function rsh_model(q2,alpha,mu) result(value)
    implicit none
    real(8),intent(in) :: q2,alpha,mu
    value=1d0-(1d0-alpha)*exp(-q2/(4d0*mu**2))
  end function

  ! Unit-beta kernel: the native caller still multiplies by beta=0.25.
  ! Retain the existing spherical cutoff for the full-range contribution.
  pure real(8) function rsh_kernel(q2,radius,alpha,mu) result(value)
    implicit none
    real(8),intent(in) :: q2,radius,alpha,mu
    real(8) :: full,short,pi
    pi=acos(-1d0)
    if(q2<1d-24)then
      full=2d0*pi*radius**2
      short=pi/mu**2
    else
      full=8d0*pi*sin(.5d0*sqrt(q2)*radius)**2/q2
      short=4d0*pi*(1d0-exp(-q2/(4d0*mu**2)))/q2
    endif
    value=full
    if(alpha==.25d0)return
    value=(alpha*full+(.25d0-alpha)*short)/.25d0
  end function

  subroutine rsh_fit(q2,heads,epsilon,p,status,trace)
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    real(8),intent(in) :: q2(:),heads(:),epsilon(3,3)
    logical,optional,intent(in) :: trace
    type(s_rsh_parameters),intent(out) :: p
    integer,intent(out) :: status
    real(8) :: mean,defect,shell,upper,a,b,left,right,fl,fr,ratio,lower_bound,upper_bound
    integer :: i,j,iteration
    p=s_rsh_parameters();status=1
    if(present(trace))p%trace=trace
    if(size(q2)/=size(heads).or.size(q2)<3)return
    mean=0d0
    do j=1,3
      do i=1,3
        if(.not.ieee_is_finite(epsilon(i,j)))return
      enddo
      mean=mean+epsilon(j,j)/3d0
    enddo
    status=11
    if(mean<=1d0+1d-6)return
    defect=0d0
    do j=1,3
      do i=1,3
        defect=max(defect,abs(epsilon(i,j)-merge(mean,0d0,i==j)))
      enddo
    enddo
    ! Initial scalar implementation is deliberately restricted to isotropic W.
    status=12
    if(defect>1d-3*mean.and..not.p%trace)return
    p%epsilon_tensor=epsilon
    status=20
    shell=huge(1d0)
    do i=1,size(q2)
      if(.not.ieee_is_finite(q2(i)).or..not.ieee_is_finite(heads(i)))return
      if(q2(i)<0d0)return
      if(q2(i)==0d0)cycle
      if(heads(i)<=0d0.or.heads(i)>1d0+1d-8)return
      shell=min(shell,q2(i))
    enddo
    if(shell==huge(1d0))return
    upper=3d0*shell*(1d0+1d-8)
    p%alpha=1d0/mean;p%epsilon=mean;p%qmin=sqrt(shell)
    do i=1,size(q2)
      if(q2(i)<=0d0.or.q2(i)>upper)cycle
      p%samples=p%samples+1;p%qmax=max(p%qmax,sqrt(q2(i)))
    enddo
    status=22
    if(p%samples<2.or.p%qmax<=p%qmin*(1d0+1d-6))return
    lower_bound=log(p%qmin*.01d0);upper_bound=log(p%qmax*100d0)
    a=lower_bound;b=upper_bound;ratio=(sqrt(5d0)-1d0)/2d0
    left=b-ratio*(b-a);right=a+ratio*(b-a)
    fl=objective(left);fr=objective(right)
    do iteration=1,120
      if(fl<fr)then
        b=right;right=left;fr=fl;left=b-ratio*(b-a);fl=objective(left)
      else
        a=left;left=right;fl=fr;right=a+ratio*(b-a);fr=objective(right)
      endif
    enddo
    p%mu=exp((a+b)/2d0);p%rms=sqrt(objective(log(p%mu)))
    if(.not.ieee_is_finite(p%mu).or..not.ieee_is_finite(p%rms))return
    status=30
    if(a-lower_bound<1d-3.or.upper_bound-b<1d-3)return
    status=0
  contains
    real(8) function objective(log_mu) result(value)
      implicit none
      real(8),intent(in) :: log_mu
      integer :: iq
      value=0d0
      do iq=1,size(q2)
        if(q2(iq)<=0d0.or.q2(iq)>upper)cycle
        value=value+(heads(iq)-rsh_model(q2(iq),p%alpha,exp(log_mu)))**2
      enddo
      value=value/p%samples
    end function
  end subroutine

  logical function valid(p) result(ok)
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    type(s_rsh_parameters),intent(in) :: p
    real(8) :: mean,defect
    integer :: i,j
    ok=.false.
    if(.not.ieee_is_finite(p%alpha).or..not.ieee_is_finite(p%mu).or..not.ieee_is_finite(p%rms))return
    if(.not.ieee_is_finite(p%qmin).or..not.ieee_is_finite(p%qmax).or..not.ieee_is_finite(p%epsilon))return
    if(p%alpha<=0d0.or.p%alpha>=1d0.or.p%mu<=0d0.or.p%rms<0d0.or.p%epsilon<=1d0)return
    if(p%qmin<=0d0.or.p%qmax<=p%qmin.or.p%samples<2)return
    if(abs(p%alpha*p%epsilon-1d0)>1d-12)return
    mean=0d0
    do j=1,3
      do i=1,3
        if(.not.ieee_is_finite(p%epsilon_tensor(i,j)))return
      enddo
      mean=mean+p%epsilon_tensor(j,j)/3d0
    enddo
    if(abs(mean-p%epsilon)>1d-12*max(1d0,p%epsilon))return
    defect=0d0
    do j=1,3
      do i=1,3
        defect=max(defect,abs(p%epsilon_tensor(i,j)-merge(mean,0d0,i==j)))
      enddo
    enddo
    if(defect>1d-3*mean.and..not.p%trace)return
    ok=.true.
  end function

  subroutine rsh_write(path,p,source,cell,kmesh,qmesh,cutoff,status)
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    character(*),intent(in) :: path,source
    type(s_rsh_parameters),intent(in) :: p
    real(8),intent(in) :: cell(3,3),cutoff
    integer,intent(in) :: kmesh(3),qmesh(3)
    integer,intent(out) :: status
    integer :: unit,ios,i,j
    status=1
    if(.not.valid(p).or.source/='pz')return
    if(any(kmesh<1).or.any(qmesh<1))return
    if(.not.ieee_is_finite(cutoff).or.cutoff<=0d0)return
    do j=1,3
      do i=1,3
        if(.not.ieee_is_finite(cell(i,j)))return
      enddo
    enddo
    open(newunit=unit,file=path,status='new',action='write',iostat=status)
    if(status/=0)return
    write(unit,'(a)',iostat=status)'SALMON_RSH_PARAMETERS_V1','pz'
    if(status==0)write(unit,'(5es26.17,i10,es26.17)',iostat=status) &
      p%alpha,p%mu,p%rms,p%qmin,p%qmax,p%samples,p%epsilon
    if(status==0)write(unit,'(9es26.17)',iostat=status)cell
    if(status==0)write(unit,'(9es26.17,l3)',iostat=status)p%epsilon_tensor,p%trace
    if(status==0)write(unit,'(6i10,es26.17)',iostat=status)kmesh,qmesh,cutoff
    if(status==0)write(unit,'(a)',iostat=status)'LDA_LSDA_RPA_OPTICAL_HEAD_FIT_BOHR_HARTREE','END_RSH_PARAMETERS'
    if(status/=0)then
      close(unit,status='delete',iostat=ios)
    else
      close(unit,iostat=ios)
      status=ios
    endif
  end subroutine

  subroutine rsh_read(path,p,status)
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    character(*),intent(in) :: path
    type(s_rsh_parameters),intent(out) :: p
    integer,intent(out) :: status
    integer :: unit,ios,i,j,kmesh(3),qmesh(3)
    character(96) :: magic,source,method,ending
    real(8) :: cell(3,3),cutoff
    p=s_rsh_parameters()
    open(newunit=unit,file=path,status='old',action='read',iostat=status)
    if(status/=0)return
    read(unit,'(a)',iostat=status)magic
    if(status==0)then
      if(magic=='SALMON_RSH_LITERATURE_V1')then
        call read_literature(unit,p,status)
        close(unit,iostat=ios)
        if(status==0.and.ios/=0)status=ios
        return
      endif
    endif
    if(status==0)read(unit,'(a)',iostat=status)source
    if(status==0)read(unit,*,iostat=status)p%alpha,p%mu,p%rms,p%qmin,p%qmax,p%samples,p%epsilon
    if(status==0)read(unit,*,iostat=status)cell
    if(status==0)read(unit,*,iostat=status)p%epsilon_tensor,p%trace
    if(status==0)read(unit,*,iostat=status)kmesh,qmesh,cutoff
    if(status==0)read(unit,'(a)',iostat=status)method
    if(status==0)read(unit,'(a)',iostat=status)ending
    close(unit,iostat=ios)
    if(status/=0)return
    status=1
    if(ios/=0.or..not.valid(p))return
    if(magic/='SALMON_RSH_PARAMETERS_V1'.or.source/='pz'.or.ending/='END_RSH_PARAMETERS')return
    if(method/='LDA_LSDA_RPA_OPTICAL_HEAD_FIT_BOHR_HARTREE')return
    if(any(kmesh<1).or.any(qmesh<1))return
    if(.not.ieee_is_finite(cutoff).or.cutoff<=0d0)return
    do j=1,3
      do i=1,3
        if(.not.ieee_is_finite(cell(i,j)))return
      enddo
    enddo
    status=0
  end subroutine

  ! Explicit material and mu column; absent fitted entries are not substituted.
  subroutine read_literature(unit,p,status)
    implicit none
    integer,intent(in) :: unit
    type(s_rsh_parameters),intent(out) :: p
    integer,intent(out) :: status
    character(96) :: citation,material,column,ending
    integer :: i
    character(8),parameter :: names(23)=[character(8) :: &
      'si','alp','sic','tio2','nio','c','coo','gan' , &
      'zns','mno','wo3','bn','hfo2','aln','zno','al2o3' , &
      'mgo','licl','nacl','lif','h2o','ar','ne']
    real(8),parameter :: eps(23)=[ &
      11.76d0,7.23d0,6.50d0,6.56d0,5.49d0,5.61d0,4.92d0,5.14d0, &
      4.95d0,4.45d0,4.72d0,4.40d0,3.97d0,4.16d0,3.46d0,3.01d0, &
      2.81d0,2.77d0,2.29d0,1.86d0,1.68d0,1.66d0,1.21d0]
    real(8),parameter :: ws(23)=[ &
      0.50d0,0.50d0,0.62d0,0.68d0,0.82d0,0.76d0,0.78d0,0.60d0, &
      0.65d0,0.72d0,0.66d0,0.75d0,0.66d0,0.49d0,0.78d0,0.71d0, &
      0.64d0,0.53d0,0.49d0,0.68d0,0.55d0,0.52d0,0.61d0]
    real(8),parameter :: tf(23)=[ &
      0.55d0,0.55d0,0.62d0,0.65d0,0.71d0,0.68d0,0.69d0,0.61d0, &
      0.63d0,0.66d0,0.63d0,0.68d0,0.63d0,0.55d0,0.69d0,0.66d0, &
      0.63d0,0.57d0,0.54d0,0.64d0,0.58d0,0.56d0,0.61d0]
    real(8),parameter :: erfc_fit(23)=[ &
      0.64d0,0.65d0,0.77d0,0d0,0d0,0.93d0,0d0,0d0, &
      0d0,0d0,0d0,0.91d0,0d0,0d0,0d0,0d0, &
      0.75d0,0d0,0.63d0,0.80d0,0.52d0,0.72d0,0.83d0]
    real(8),parameter :: tf_fit(23)=[ &
      0.64d0,0.64d0,0.77d0,0d0,0d0,0.97d0,0d0,0d0, &
      0d0,0d0,0d0,0.95d0,0d0,0d0,0d0,0d0, &
      0.72d0,0d0,0.64d0,0.83d0,0.53d0,0.73d0,0.89d0]
    p=s_rsh_parameters()
    read(unit,'(a)',iostat=status)citation
    if(status==0)read(unit,'(a)',iostat=status)material
    if(status==0)read(unit,'(a)',iostat=status)column
    if(status==0)read(unit,'(a)',iostat=status)ending
    if(status/=0)return
    status=1
    if(citation/='Skone-Govoni-Galli-PRB93-235106-2016-TableI'.or.ending/='END_RSH_PARAMETERS')return
    material=lower(material);column=lower(column)
    do i=1,size(names)
      if(material/=names(i))cycle
      select case(trim(column))
      case('ws')
        p%mu=ws(i)
      case('tf')
        p%mu=tf(i)
      case('erfc-fit')
        p%mu=erfc_fit(i)
      case('tf-fit')
        p%mu=tf_fit(i)
      case default
        return
      end select
      if(p%mu<=0d0)return
      p%epsilon=eps(i);p%alpha=1d0/eps(i)
      p%source=trim(citation)//':'//trim(material)//':'//trim(column)
      status=0
      return
    enddo
  contains
    pure function lower(value) result(converted)
      implicit none
      character(*),intent(in) :: value
      character(len(value)) :: converted
      integer :: position,code
      converted=value
      do position=1,len(value)
        code=iachar(value(position:position))
        if(code>=iachar('A').and.code<=iachar('Z'))converted(position:position)=achar(code+32)
      enddo
    end function
  end subroutine
end module
