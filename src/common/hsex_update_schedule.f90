! Absolute RT step scheduling, shared by projection and screening updates.
! Fixed mode: updates at first, first+interval, ...
! Energy mode (energy threshold > 0): an update is due when the energy deposited
! by the field since the previous update reaches the threshold in magnitude.
! The deposited energy is the field work per cell, Omega*sum J.dA, which needs no
! energy functional (TB-mBJ has none) and contains no W replacement jumps.
! interval>0 is then a maximum spacing counted from the previous update.
module hsex_update_schedule
  implicit none
  private
  public :: screen_update_due
  public :: screen_schedule_init,screen_schedule_decide,screen_now,screen_schedule_mark
  public :: screen_schedule_energy_mode,screen_schedule_add_work,screen_schedule_work
  logical :: energy_mode=.false.,decided=.false.
  integer :: first_step=0,max_interval=0,last_step=-1,decided_step=-1
  real(8) :: threshold=0d0,work=0d0,work_last=0d0
contains
  pure logical function screen_update_due(step,first,interval) result(due)
    implicit none
    integer,intent(in) :: step,first,interval
    due=.false.
    if(step<1.or.first<1.or.interval<0)return
    if(step<first)return
    if(interval==0)then
      due=step==first
    else
      due=mod(step-first,interval)==0
    endif
  end function

  subroutine screen_schedule_init(first,interval,energy_threshold)
    implicit none
    integer,intent(in) :: first,interval
    real(8),intent(in) :: energy_threshold
    first_step=first;max_interval=interval;threshold=energy_threshold
    energy_mode=energy_threshold>0d0
    last_step=-1;decided_step=-1;decided=.false.
    work=0d0;work_last=0d0
  end subroutine

  logical function screen_schedule_energy_mode()
    implicit none
    screen_schedule_energy_mode=energy_mode
  end function

  ! Decide once per step, before propagation, from the work accumulated up to the previous step.
  subroutine screen_schedule_decide(step)
    implicit none
    integer,intent(in) :: step
    integer :: reference
    decided_step=step
    if(.not.energy_mode)then
      decided=screen_update_due(step,first_step,max_interval)
      return
    endif
    decided=.false.
    if(step<1.or.first_step<1.or.step<first_step)return
    decided=abs(work-work_last)>=threshold
    if(max_interval>0)then
      reference=max(last_step,first_step)
      if(last_step>=0.and.step-reference>=max_interval)decided=.true.
    endif
  end subroutine

  logical function screen_now(step)
    implicit none
    integer,intent(in) :: step
    screen_now=decided.and.decided_step==step
  end function

  ! Called after a W replacement.
  subroutine screen_schedule_mark(step)
    implicit none
    integer,intent(in) :: step
    last_step=step;work_last=work
  end subroutine

  ! Field work of one step per cell: Omega * J_mid . (A(t)-A(t-dt)).
  subroutine screen_schedule_add_work(increment)
    implicit none
    real(8),intent(in) :: increment
    work=work+increment
  end subroutine

  real(8) function screen_schedule_work()
    implicit none
    screen_schedule_work=work
  end function
end module
