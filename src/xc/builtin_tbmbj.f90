!
!  Copyright 2018-2020 SALMON developers
!
!  Licensed under the Apache License, Version 2.0 (the "License");
!  you may not use this file except in compliance with the License.
!  You may obtain a copy of the License at
!
!      http://www.apache.org/licenses/LICENSE-2.0
!
!  Unless required by applicable law or agreed to in writing, software
!  distributed under the License is distributed on an "AS IS" BASIS,
!  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
!  See the License for the specific language governing permissions and
!  limitations under the License.
!
!-----------------------------------------------------------------------------------------
module builtin_tbmbj
  use salmon_math, only: erfc_salmon
  implicit none
  
  real(8),parameter :: Pi=3.141592653589793d0

contains
  
  
  
  ! With icomm (the real-space communicator), the c-value is the average over the
  ! whole cell: the sum and the point count are reduced before the square root.
  subroutine exc_cor_tbmbj(nl, rho, rho_s,  grho_s, lrho_s, tau_s, j_s, cval, eexc, vexc, icomm)
  !subroutine exc_cor_tbmbj(nl, rho, rho_s,  grho_s, lrho_s, tau_s, j_s, cval, eexc, vexc, Hxyz, aLxyz)
    use communication, only: comm_summation
    implicit none
    integer, intent(in) :: nl
    real(8), intent(in) :: rho(nl), rho_s(nl)
    real(8), intent(in) :: grho_s(nl, 3), lrho_s(nl), tau_s(nl), j_s(nl, 3)
    real(8), intent(in) :: cval
    real(8), intent(out) :: eexc(nl), vexc(nl)
    integer, intent(in), optional :: icomm
    !real(8), intent(in) :: Hxyz, aLxyz
    
    real(8),parameter :: alpha=-0.012d0,beta=1.023d0,gamma=0.80d0
    real(8),parameter :: rho_thr=1d-10 ! skip MBJ where the density is negligible
    real(8) :: c,tau_s_jrho,D_s_jrho,Q_s,rhs,x_s,b_s,Vx_BR,Vx_MBJ
    real(8) :: trho,rs,rhos,ec,dec_drhoa,dec_drhob
    real(8) :: csum(2),csum_tot(2)
    integer :: i
    
    ! call rho_j_tau(GS_RT,rho_s,tau_s,j_s,grho_s,lrho_s)

    ! select case(functional)
    ! case('TBmBJ')
       if(cval > 1d-10) then
         c=cval ! use c-value given by input file
       else
         !c=sum(sqrt(grho_s(:,1)**2+grho_s(:,2)**2+grho_s(:,3)**2)/rho_s(:))*Hxyz/aLxyz
         ! Skip the divergent rho->0 summands (vacuum-like regions of a localized
         ! initial guess), but keep the full-cell average denominator (nl): the
         ! c-value is the average of |grad rho|/rho over the WHOLE cell (measure
         ! Hvol/V = 1/nl), so the near-zero-density points (true contribution ~0)
         ! must remain in the denominator. Dividing by the surviving-point count
         ! would inflate c by ~sqrt(nl/ncnt) in cells with appreciable vacuum.
         c=0d0
         do i=1,nl
           if(rho_s(i) > rho_thr) then
             c=c+sqrt(grho_s(i,1)**2+grho_s(i,2)**2+grho_s(i,3)**2)/rho_s(i)
           end if
         end do
         csum(1)=c
         csum(2)=dble(nl)
         if(present(icomm)) then
           call comm_summation(csum,csum_tot,2,icomm)
         else
           csum_tot=csum
         end if
         c=csum_tot(1)/csum_tot(2)
         c=alpha+beta*sqrt(c)
       endif
    ! case('BJ_PW')
    !    c=1d0
    ! end select
    
    do i=1,NL
      ! The MBJ potential divides by rho_s and feeds BR_Newton, whose root search
      ! does not terminate for a zero-density point. Skip negligible-density
      ! points (the XC potential there is ~0) to avoid Inf/NaN and a silent hang.
      if(rho_s(i) <= rho_thr) then
        Vexc(i)=0d0
        Eexc(i)=0d0
        cycle
      end if
      tau_s_jrho=tau_s(i)-(j_s(i,1)**2+j_s(i,2)**2+j_s(i,3)**2)/rho_s(i)/2
      D_s_jrho=2*tau_s_jrho-0.25d0*(grho_s(i,1)**2+grho_s(i,2)**2+grho_s(i,3)**2)/rho_s(i)
      Q_s=(lrho_s(i)-2*gamma*D_s_jrho)/6d0
      rhs=2d0/3d0*pi**(2d0/3d0)*rho_s(i)**(5d0/3d0)/Q_s
      call BR_Newton(rhs,x_s)
      b_s=(x_s**3*exp(-x_s)/(8*pi*rho_s(i)))**(1d0/3d0)
      Vx_BR=-(1-exp(-x_s)-0.5d0*x_s*exp(-x_s))/b_s
      Vx_MBJ=c*Vx_BR+(3*c-2)/pi*sqrt(5d0/12d0)*sqrt(2*tau_s_jrho/rho_s(i))

      trho=rho(i)+1d-10
      rs=(3d0/(4*Pi*trho))**(1d0/3d0)
      Eexc(i)=-.4582d0/rs
      Vexc(i)=Vx_MBJ
      rhos=rho_s(i)
      call PWc(rhos,rhos,ec,dec_drhoa,dec_drhob)
      Vexc(i)=Vexc(i)+ec+2d0*rho_s(i)*dec_drhoa
      Eexc(i)=Eexc(i)+ec
      Eexc(i)=Eexc(i)*trho
    enddo
    return
  End Subroutine exc_cor_tbmbj



  SUBROUTINE BR_Newton(rhs,x_s)
    implicit none
    real(8),intent(IN) :: rhs
    real(8),intent(OUT) :: x_s
    integer iter
    real(8) :: xmin,xmax,x,fx,dfx
    logical :: bracketed

  ! find xmax (for any finite rhs>0 this terminates within a few doublings; the
  ! iteration cap is a safeguard so a degenerate rhs cannot loop forever)
    xmin=0d0
    x=1d0
    xmax=x
    bracketed=.false.
    do iter=1,100
      fx=x*exp(-2d0/3d0*x)/rhs-(x-2)
      if(fx < 0) then
        xmax=x
        bracketed=.true.
        exit
      endif
      x=x*2
    enddo
    if(.not.bracketed)then
    ! No sign change found in 100 doublings: the bisection below would run on an
    ! interval that does not bracket a root and silently return a wrong value.
    ! Bail out explicitly. (The rho<=rho_thr skip in exc_cor_tbmbj should keep
    ! this from being reached; this is a safeguard.)
      write(*,*) "warning: BR_Newton could not bracket the root, rhs=",rhs
      x_s=xmax
      return
    end if
  ! bi-section
    do
      x=0.5d0*(xmin+xmax)
      fx=x*exp(-2d0/3d0*x)/rhs-(x-2)
      if(fx < 0) then
        xmax=x
      else
        xmin=x
      endif
      if(xmax-xmin < 1d-4) exit
    enddo
  ! Newton-Raphson
    do iter=1,5
      fx=x*exp(-2d0/3d0*x)/rhs-(x-2)
      dfx=(1-2d0/3d0*x)*exp(-2d0/3d0*x)/rhs-1d0
      x=x-fx/dfx
    enddo
    x_s=x
    return
  end subroutine BR_Newton



  SUBROUTINE PWc(rhoa,rhob,ec,dec_drhoa,dec_drhob)
  implicit none
  real(8),parameter :: Pi=3.141592653589793d0
  real(8),intent(IN) :: rhoa,rhob
  real(8),intent(OUT) :: ec,dec_drhoa,dec_drhob
  real(8),parameter :: pec0=1d0,pec1=1d0,par=1d0
  real(8),parameter :: Aec0=0.031091d0,Aec1=0.015545d0,Aar=0.016887d0
  real(8),parameter :: a1ec0=0.21370d0,a1ec1=0.20548d0,a1ar=0.11125d0
  real(8),parameter :: b1ec0=7.5957d0,b1ec1=14.1189d0,b1ar=10.357d0
  real(8),parameter :: b2ec0=3.5876d0,b2ec1=6.1977d0,b2ar=3.6231d0
  real(8),parameter :: b3ec0=1.6382d0,b3ec1=3.3662d0,b3ar=0.88026d0
  real(8),parameter :: b4ec0=0.49294d0,b4ec1=0.62517d0,b4ar=0.49671d0
  real(8),parameter :: f2d=1.709921d0,eps=1d-15
  real(8) rs,sqrs,zeta,fzeta,dfzeta,Q0ec0,Q0ec1,Q0ar,Q1ec0,Q1ec1,Q1ar
  real(8) Qdec0,Qdec1,Qdar,Gec0,Gec1,Gar,dGec0,dGec1,dGar,decdrs,decdzeta

  rs=(3d0/(4d0*Pi*(rhoa+rhob)))**(1d0/3d0)
  sqrs=sqrt(rs)
  zeta=(rhoa-rhob)/(rhoa+rhob)
  if(abs(zeta-1d0) < eps) zeta=1d0-eps
  if(abs(zeta+1d0) < eps) zeta=-1d0+eps
  fzeta=((1+zeta)**(4d0/3d0)+(1-zeta)**(4d0/3d0)-2)/(2d0**(4d0/3d0)-2d0)
  dfzeta=4d0/3d0*((1+zeta)**(1d0/3d0)-(1-zeta)**(1d0/3d0))/(2d0**(4d0/3d0)-2d0)

  Q0ec0=-2*Aec0*(1+a1ec0*rs)
  Q0ec1=-2*Aec1*(1+a1ec1*rs)
  Q0ar =-2*Aar *(1+a1ar *rs)
  Q1ec0=2*Aec0*(b1ec0*sqrs+b2ec0*rs+b3ec0*rs*sqrs+b4ec0*rs**(pec0+1))
  Q1ec1=2*Aec1*(b1ec1*sqrs+b2ec1*rs+b3ec1*rs*sqrs+b4ec1*rs**(pec1+1))
  Q1ar =2*Aar *(b1ar *sqrs+b2ar *rs+b3ar *rs*sqrs+b4ar *rs**(par +1))
  Qdec0=Aec0*(b1ec0/sqrs+2*b2ec0+3*b3ec0*sqrs+2*(pec0+1)*b4ec0*rs**pec0)
  Qdec1=Aec1*(b1ec1/sqrs+2*b2ec1+3*b3ec1*sqrs+2*(pec1+1)*b4ec1*rs**pec1)
  Qdar =Aar *(b1ar /sqrs+2*b2ar +3*b3ar *sqrs+2*(par +1)*b4ar *rs**par )
  Gec0=Q0ec0*log(1+1d0/Q1ec0)
  Gec1=Q0ec1*log(1+1d0/Q1ec1)
  Gar =Q0ar *log(1+1d0/Q1ar )
  dGec0=-2*Aec0*a1ec0*log(1+1d0/Q1ec0)-Q0ec0*Qdec0/(Q1ec0**2+Q1ec0)
  dGec1=-2*Aec1*a1ec1*log(1+1d0/Q1ec1)-Q0ec1*Qdec1/(Q1ec1**2+Q1ec1)
  dGar =-2*Aar *a1ar *log(1+1d0/Q1ar )-Q0ar *Qdar /(Q1ar **2+Q1ar )

  ec=Gec0-Gar*fzeta/f2d*(1-zeta**4)+(Gec1-Gec0)*fzeta*zeta**4
  decdrs=dGec0*(1-fzeta*zeta**4)+dGec1*fzeta*zeta**4-dGar*fzeta/f2d*(1-zeta**4)
  decdzeta=dfzeta*(-Gar/f2d*(1-zeta**4)+(Gec1-Gec0)*zeta**4) &
&         +4*zeta**3*(fzeta*(Gec1-Gec0)+Gar*fzeta/f2d)

  dec_drhoa=(-rs/3*decdrs-(zeta-1)*decdzeta)/(rhoa+rhob)
  dec_drhob=(-rs/3*decdrs-(zeta+1)*decdzeta)/(rhoa+rhob)

  return
  end subroutine



end module builtin_tbmbj
