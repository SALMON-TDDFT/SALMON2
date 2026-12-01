! Insulating long-wavelength response. Optical vertices are R_c (dH/dk) u_v,
! where R_c=Q(H-e_v)^(-1)Q. No conduction eigenstates enter these solves.
module hsex_longwave
  implicit none
  private
  public :: longwave_band, longwave_cell,longwave_lowrank_cell
  abstract interface
    subroutine action(x,y,status)
      implicit none
      complex(8),intent(in) :: x(:)
      complex(8),intent(out) :: y(:)
      integer,intent(out) :: status
    end subroutine
  end interface
contains
  subroutine longwave_band(apply,occupied,energy,velocity,body,response,status)
    use hsex_screen_math, only: screen_finite
    implicit none
    procedure(action) :: apply
    complex(8),intent(in) :: occupied(:,:),velocity(:,:),body(:,:)
    real(8),intent(in) :: energy
    complex(8),intent(out) :: response(:,:)
    integer,intent(out) :: status
    complex(8) :: vertices(size(occupied,1),3+size(body,2)),solution(size(occupied,1))
    integer :: axis,j
    status=1
    response=0d0
    if(size(velocity,2)/=3.or.size(velocity,1)/=size(occupied,1))return
    if(.not.screen_finite(velocity).or..not.screen_finite(body))return
    do axis=1,3
      call solve(velocity(:,axis),vertices(:,axis))
      if(status/=0)return
    enddo
    vertices(:,4:)=body
    do j=1,size(vertices,2)
      call solve(vertices(:,j),solution)
      if(status/=0)return
      response(:,j)=matmul(conjg(transpose(vertices)),solution)
    enddo
    if(.not.screen_finite(response))status=1
  contains
    subroutine solve(rhs,x)
      implicit none
      complex(8),intent(in) :: rhs(:)
      complex(8),intent(out) :: x(:)
      complex(8) :: b(size(rhs)),r(size(rhs)),p(size(rhs)),ap(size(rhs))
      real(8) :: rr,next_rr,curvature,tol
      integer :: iteration,ierr
      b=rhs-matmul(occupied,matmul(conjg(transpose(occupied)),rhs))
      x=0d0;r=b;p=r
      rr=real(dot_product(r,r),8)
      tol=max(1d-12,1d-10*sqrt(rr))
      status=1
      do iteration=1,2000
        if(sqrt(rr)<=tol)then
          call apply(x,ap,ierr)
          if(ierr/=0.or..not.screen_finite(ap))return
          ap=ap-energy*x
          ap=ap-matmul(occupied,matmul(conjg(transpose(occupied)),ap))
          r=b-ap
          rr=real(dot_product(r,r),8)
          if(sqrt(rr)<=tol)then
            status=0
            return
          endif
          p=r
        endif
        call apply(p,ap,ierr)
        if(ierr/=0.or..not.screen_finite(ap))return
        ap=ap-energy*p
        ap=ap-matmul(occupied,matmul(conjg(transpose(occupied)),ap))
        curvature=real(dot_product(p,ap),8)
        if(curvature<=0d0)return
        x=x+(rr/curvature)*p
        r=r-(rr/curvature)*ap
        next_rr=real(dot_product(r,r),8)
        if(.not.screen_finite([next_rr]))return
        p=r+(next_rr/rr)*p
        rr=next_rr
      enddo
    end subroutine
  end subroutine longwave_band

  subroutine longwave_cell(n,boxes,g,rec,vol,nk,chi,macro,point,average,status)
    use hsex_screen_math, only: screen_forms,screen_finite,screen_inverse
    use, intrinsic :: iso_fortran_env, only: error_unit
    implicit none
    integer,intent(in) :: n(3),boxes,g(:,:),nk
    real(8),intent(in) :: rec(3,3),vol
    complex(8),intent(in) :: chi(:,:)
    real(8),intent(out) :: macro(3,3)
    complex(8),intent(out) :: point(:,:),average(:,:)
    integer,intent(out) :: status
    complex(8),allocatable :: dielectric(:,:),inverse(:,:),coupling(:,:),screened(:,:),forms(:,:),base(:,:)

    real(8),allocatable :: bare(:)
    real(8) :: pi,factor,radius
    complex(8) :: tensor(3,3)
    real(8) :: coords(3,size(g,2)+1)
    integer :: nb,na,i,j,info
    status=1;macro=0d0;point=0d0;average=0d0
    nb=size(g,2);na=boxes**3
    if(any(shape(chi)/=[nb+3,nb+3]).or.any(shape(point)/=[na,na]).or.any(shape(average)/=[na,na]))return
    if(any(n<1).or.boxes<1.or.nk<1.or.size(g,1)/=3)return
    if(any(mod(n,boxes)/=0))return
    if(.not.screen_finite(chi).or..not.screen_finite(rec).or..not.screen_finite([vol]).or.vol<=0d0)return
    status=2
    pi=acos(-1d0);factor=2d0/(nk*vol)
    allocate(bare(nb),dielectric(nb,nb),inverse(nb,nb),coupling(nb,3),screened(nb,3),stat=info)
    if(info/=0)return
    do i=1,nb
      radius=sum(matmul(rec,dble(g(:,i)))**2)
      if(radius<=1d-14)return
      bare(i)=sqrt(4d0*pi/radius)
    enddo
    do j=1,nb
      do i=1,nb
        dielectric(i,j)=factor*bare(i)*chi(i+3,j+3)*bare(j)
      enddo
      dielectric(j,j)=dielectric(j,j)+1d0
    enddo
    inverse=0d0
    do i=1,nb
      inverse(i,i)=1d0
    enddo
    status=3
    if(nb>0)then
      call screen_inverse(dielectric,inverse,info)
      if(info/=0)return
    endif
    do i=1,nb
      coupling(i,:)=factor*sqrt(4d0*pi)*bare(i)*chi(i+3,:3)
    enddo
    screened=0d0
    tensor=4d0*pi*factor*chi(:3,:3)
    if(nb>0)then
      screened=matmul(inverse,coupling)
      tensor=tensor-matmul(conjg(transpose(coupling)),screened)
    endif
    do i=1,3
      tensor(i,i)=tensor(i,i)+1d0
    enddo
    status=4
    if(maxval(abs(aimag(tensor)))>1d-8.or.maxval(abs(tensor-transpose(tensor)))>1d-8)return
    macro=real(tensor,8)
    ! Positive definiteness is required in every direction, including ones
    ! absent from the spherical quadrature.
    status=5
    block
      real(8) :: eigen(3),matrix(3,3),workspace(16)
      matrix=macro
      call dsyev('N','L',3,matrix,3,eigen,workspace,size(workspace),info)
      if(info/=0.or.minval(eigen)<=0d0)return
    end block
    allocate(forms(na,nb+1),base(na,na),stat=info)
    if(info/=0)return
    coords(:,1)=0d0;coords(:,2:)=dble(g)
    call screen_forms(n,boxes,coords,forms)
    do i=1,nb
      forms(:,i+1)=forms(:,i+1)*bare(i)
    enddo
    base=0d0
    if(nb>0)base=matmul(matmul(conjg(forms(:,2:)),inverse),transpose(forms(:,2:)))/vol
    call longwave_integrate(n,boxes,g,rec,vol,nk,macro,screened,base,point,average,status)
  end subroutine longwave_cell

  subroutine longwave_lowrank_cell(n,boxes,g,rec,vol,nk,basis,values,macro,point,average,status)
    use hsex_screen_math, only: screen_finite,screen_forms,screen_inverse
    implicit none
    integer,intent(in) :: n(3),boxes,g(:,:),nk
    real(8),intent(in) :: rec(3,3),vol,values(:)
    complex(8),intent(in) :: basis(:,:)
    real(8),intent(out) :: macro(3,3)
    complex(8),intent(out) :: point(:,:),average(:,:)
    integer,intent(out) :: status
    complex(8),allocatable :: f(:,:),head(:,:),small(:,:),inverse(:,:),screened(:,:),forms(:,:),d(:,:)
    complex(8),allocatable :: projected(:,:),temp(:,:),base(:,:)
    complex(8) :: tensor(3,3)
    real(8),allocatable :: bare(:)
    real(8) :: coords(3,size(g,2)+1),radius
    integer :: nb,r,na,i,code
    status=1;macro=0d0;point=0d0;average=0d0
    nb=size(g,2);r=size(values);na=boxes**3
    if(any(n<1).or.boxes<1.or.nk<1.or.vol<=0d0.or.size(g,1)/=3)return
    if(any(mod(n,boxes)/=0).or.r<1.or.r>nb+3)return
    if(any(shape(basis)/=[nb+3,r]).or.any(shape(point)/=[na,na]).or.any(shape(average)/=[na,na]))return
    if(.not.screen_finite(basis).or..not.screen_finite(values).or..not.screen_finite([vol]))return
    if(.not.screen_finite(rec).or.any(values<0d0))return
    allocate(f(nb,r),head(3,r),small(r,r),inverse(r,r),screened(nb,3),forms(na,nb+1),d(na,nb),stat=code)
    if(code/=0)return
    allocate(projected(na,r),temp(na,r),base(na,na),bare(nb),stat=code)
    if(code/=0)return
    do i=1,r
      f(:,i)=basis(4:,i)*sqrt(values(i));head(:,i)=basis(:3,i)*sqrt(values(i))
    enddo
    small=matmul(conjg(transpose(f)),f)
    do i=1,r
      small(i,i)=small(i,i)+1d0
    enddo
    call screen_inverse(small,inverse,code)
    if(code/=0)return
    screened=matmul(f,matmul(inverse,conjg(transpose(head))))
    tensor=matmul(head,matmul(inverse,conjg(transpose(head))))
    do i=1,3
      tensor(i,i)=tensor(i,i)+1d0
    enddo
    if(maxval(abs(aimag(tensor)))>1d-8.or.maxval(abs(tensor-transpose(tensor)))>1d-8)return
    macro=real(tensor,8)
    coords(:,1)=0d0;coords(:,2:)=dble(g)
    call screen_forms(n,boxes,coords,forms)
    do i=1,nb
      radius=sum(matmul(rec,dble(g(:,i)))**2)
      if(radius<=1d-14)return
      bare(i)=sqrt(4d0*acos(-1d0)/radius)
      d(:,i)=conjg(forms(:,i+1))*bare(i)
    enddo
    base=0d0;projected=0d0;temp=0d0
    if(nb>0)then
      call zgemm('N','C',na,na,nb,cmplx(1d0,0d0,8),d,na,d,na,cmplx(0d0,0d0,8),base,na)
      call zgemm('N','N',na,r,nb,cmplx(1d0,0d0,8),d,na,f,nb,cmplx(0d0,0d0,8),projected,na)
      call zgemm('N','N',na,r,r,cmplx(1d0,0d0,8),projected,na,inverse,r,cmplx(0d0,0d0,8),temp,na)
      call zgemm('N','C',na,na,r,cmplx(-1d0,0d0,8),temp,na,projected,na,cmplx(1d0,0d0,8),base,na)
    endif
    base=base/vol
    call longwave_integrate(n,boxes,g,rec,vol,nk,macro,screened,base,point,average,status)
  end subroutine longwave_lowrank_cell

  subroutine longwave_integrate(n,boxes,g,rec,vol,nk,macro,screened,base,point,average,status)
    use hsex_screen_math, only: screen_forms,screen_finite
    use, intrinsic :: iso_fortran_env, only: error_unit
    implicit none
    integer,intent(in) :: n(3),boxes,g(:,:),nk
    real(8),intent(in) :: rec(3,3),vol,macro(3,3)
    complex(8),intent(in) :: screened(:,:),base(:,:)
    complex(8),intent(out) :: point(:,:),average(:,:)
    integer,intent(out) :: status
    complex(8),allocatable :: forms(:,:),projected(:,:),previous(:,:),previous_regular(:,:),regular(:,:),vector(:)
    ! Quadrature vectors of one polar node are accumulated with one rank-k update (BLAS3).
    complex(8),allocatable :: columns(:,:),accumulated(:,:),pt(:,:)
    real(8) :: tensor(3,3),scale
    integer :: ncol
    real(8),allocatable :: bare(:),nodes(:),weights(:),radial(:),radial_weight(:)
    real(8) :: pi,qc,mu,phi,direction(3),denom,weight,radius,error,coords(3,size(g,2)+1)
    real(8) :: rec_inverse(3,3),rec_work(3,3)
    integer :: rec_piv(3),nb,na,i,j,info,order,azimuth,polar,rad,iteration,nrad
    status=1;point=0d0;average=0d0
    nb=size(g,2);na=boxes**3;pi=acos(-1d0)
    if(.not.screen_finite(macro).or..not.screen_finite(base).or..not.screen_finite(screened))return
    block
      real(8) :: eigen(3),matrix(3,3),workspace(16)
      matrix=macro
      call dsyev('N','L',3,matrix,3,eigen,workspace,size(workspace),info)
      if(info/=0.or.minval(eigen)<=0d0)return
    end block
    rec_work=rec;rec_inverse=0d0
    do i=1,3
      rec_inverse(i,i)=1d0
    enddo
    call dgesv(3,3,rec_work,3,rec_piv,rec_inverse,3,info)
    if(info/=0)return
    allocate(forms(na,nb+1),bare(nb),projected(na,3),previous(na,na),previous_regular(na,na),regular(na,na),vector(na),stat=info)
    if(info/=0)return
    allocate(accumulated(na,na),pt(na,3),stat=info)
    if(info/=0)return
    coords(:,1)=0d0;coords(:,2:)=dble(g)
    call screen_forms(n,boxes,coords,forms)
    do i=1,nb
      bare(i)=sqrt(4d0*pi/sum(matmul(rec,dble(g(:,i)))**2))
      forms(:,i+1)=forms(:,i+1)*bare(i)
    enddo
    projected=0d0
    if(nb>0)projected=matmul(conjg(forms(:,2:)),screened)
    qc=(6d0*pi*pi/(vol*nk))**(1d0/3d0)
    previous=0d0;previous_regular=0d0
    status=6
    do iteration=1,6
      order=4*2**(iteration-1)
      nrad=min(order,32)
      allocate(nodes(order),weights(order),radial(nrad),radial_weight(nrad))
      call legendre(nodes,weights)
      call legendre(radial,radial_weight)
      radial=(1d0+radial)/2d0;radial_weight=radial_weight/2d0
      ! regular = base + sum_dir weight (P d)(P d)^H = base + P T P^H with a 3x3 tensor T.
      ! average = base + sum_nodes c v v^H, accumulated per polar node by zherk.
      tensor=0d0;accumulated=0d0
      allocate(columns(na,2*order*nrad),stat=info)
      if(info/=0)return
      do polar=1,order
        mu=nodes(polar);ncol=2*order*nrad
        do azimuth=1,2*order
          phi=pi*(azimuth-.5d0)/order
          direction=[sqrt(1d0-mu*mu)*cos(phi),sqrt(1d0-mu*mu)*sin(phi),mu]
          denom=dot_product(direction,matmul(macro,direction))
          weight=weights(polar)/(4d0*order*vol*denom)
          do j=1,3
            tensor(:,j)=tensor(:,j)+weight*direction*direction(j)
          enddo
        enddo
        ! Columns are independent; each thread owns its form-factor workspace.
        !$omp parallel do collapse(2) schedule(static) default(shared) &
        !$omp& private(azimuth,rad,phi,direction,denom,weight,radius,coords,vector,scale)
        do azimuth=1,2*order
          do rad=1,nrad
            phi=pi*(azimuth-.5d0)/order
            direction=[sqrt(1d0-mu*mu)*cos(phi),sqrt(1d0-mu*mu)*sin(phi),mu]
            denom=dot_product(direction,matmul(macro,direction))
            weight=weights(polar)/(4d0*order*vol*denom)
            radius=qc*radial(rad)
            ! Only the analytic head/wings are continued inside this mini BZ.
            ! The finite-G body uses its q=0 limit. Box form factors retain
            ! their phases, so the integrable wing contribution is included.
            coords(:,1)=radius*matmul(rec_inverse,direction)
            call quadrature_vector(coords(:,1),direction,radius,vector)
            scale=weight*3d0*radial(rad)**2*radial_weight(rad)
            columns(:,(azimuth-1)*nrad+rad)=sqrt(max(scale,0d0))*vector
          enddo
        enddo
        !$omp end parallel do
        call zherk('L','N',na,ncol,1d0,columns,na,1d0,accumulated,na)
      enddo
      deallocate(columns)
      do j=2,na
        accumulated(1:j-1,j)=conjg(accumulated(j,1:j-1))
      enddo
      average=base+accumulated
      pt=matmul(projected,cmplx(tensor,0d0,8))
      regular=base+matmul(pt,conjg(transpose(projected)))
      deallocate(nodes,weights,radial,radial_weight)
      if(iteration>1)then
        error=max(maxval(abs(average-previous)),maxval(abs(regular-previous_regular)))/ &
          max(1d-14,maxval(abs(average)))
        write(error_unit,'(a,i0,a,es13.5)')'HSEX_W_LONGWAVE_QUADRATURE order=',order,' error=',error
        if(error<1d-7)exit
      endif
      previous=average
      previous_regular=regular
    enddo
    if(iteration>6)return
    if(.not.screen_finite(average).or..not.screen_finite(regular))return
    point=regular
    status=0
  contains
    ! vector = sqrt(4 pi)/|q| conj(F_0) - sum_G conj(F_G) bare_G (screened_G . d), with the
    ! separable box form factors F_G(a)=prod_axis f(b_axis)/m of screen_forms contracted
    ! axis by axis (no na x (nb+1) form matrix per node).
    subroutine quadrature_vector(q,d,radius,v)
      implicit none
      real(8),intent(in) :: q(3),d(3),radius
      complex(8),intent(out) :: v(:)
      complex(8) :: f(0:boxes-1,3),plane(0:boxes-1,0:boxes-1),c
      real(8) :: angle,coord(3)
      integer :: ig,a,b,jj,m,i1,i2,i3,idx
      v=0d0
      do ig=0,nb
        if(ig==0)then
          coord=q;c=sqrt(4d0*pi)/radius
        else
          coord=g(:,ig)+q;c=-bare(ig)*sum(screened(ig,:)*d)
        endif
        do a=1,3
          m=n(a)/boxes
          do b=0,boxes-1
            f(b,a)=0d0
            do jj=b*m,(b+1)*m-1
              angle=-2d0*pi*jj*coord(a)/n(a)
              f(b,a)=f(b,a)+cmplx(cos(angle),sin(angle),8)
            enddo
            f(b,a)=conjg(f(b,a))/m
          enddo
        enddo
        do i2=0,boxes-1
          do i1=0,boxes-1
            plane(i1,i2)=c*f(i1,1)*f(i2,2)
          enddo
        enddo
        do i3=0,boxes-1
          idx=i3*boxes*boxes
          do i2=0,boxes-1
            do i1=0,boxes-1
              v(idx+i1+boxes*i2+1)=v(idx+i1+boxes*i2+1)+plane(i1,i2)*f(i3,3)
            enddo
          enddo
        enddo
      enddo
    end subroutine quadrature_vector
  end subroutine longwave_integrate

  subroutine legendre(nodes,weights)
    implicit none
    real(8),intent(out) :: nodes(:),weights(:)
    real(8) :: z,p1,p2,p3,deriv,change
    integer :: i,j,l,n
    n=size(nodes)
    do i=1,n
      z=cos(acos(-1d0)*(i-.25d0)/(n+.5d0))
      do j=1,40
        p1=1d0;p2=0d0
        do l=1,n
          p3=p2;p2=p1
          p1=((2*l-1)*z*p2-(l-1)*p3)/l
        enddo
        deriv=n*(z*p1-p2)/(z*z-1d0)
        change=p1/deriv
        z=z-change
        if(abs(change)<1d-15)exit
      enddo
      nodes(i)=z;weights(i)=2d0/((1d0-z*z)*deriv*deriv)
    enddo
  end subroutine legendre
end module hsex_longwave
