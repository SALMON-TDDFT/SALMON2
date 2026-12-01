program test_update_schedule
  use hsex_update_schedule, only: screen_update_due,screen_schedule_init,screen_schedule_decide,screen_now, &
    screen_schedule_mark,screen_schedule_add_work,screen_schedule_work
  implicit none
  integer :: step,count,fired(20)
  if(.not.screen_update_due(5,5,0))error stop 'legacy event missing'
  if(screen_update_due(6,5,0))error stop 'legacy event repeated'
  if(screen_update_due(1,0,0).or.screen_update_due(1,0,1))error stop 'disabled event fired'
  if(screen_update_due(5,5,-1).or.screen_update_due(0,1,1))error stop 'invalid event fired'
  count=0
  do step=1,9
    if(screen_update_due(step,2,3))then
      if(step/=2.and.step/=5.and.step/=8)error stop 'wrong event'
      count=count+1
    endif
  enddo
  if(count/=3)error stop 'missing periodic event'
  ! Restart at5 continues at6, preserving the absolute next event8.
  count=0
  do step=6,9
    if(screen_update_due(step,2,3))then
      if(step/=8)error stop 'restart event duplicated'
      count=count+1
    endif
  enddo
  if(count/=1)error stop 'restart event missing'
  if(.not.screen_update_due(huge(step),huge(step)-3,3))error stop 'large-index event'
  print *,'HSEX_UPDATE_SCHEDULE_LEGACY_PERIODIC_RESTART_PASS'
  ! Fixed mode through the stateful interface reproduces the pure schedule.
  call screen_schedule_init(2,3,0d0)
  do step=1,9
    call screen_schedule_decide(step)
    if(screen_now(step).neqv.screen_update_due(step,2,3))error stop 'fixed stateful schedule differs'
    if(screen_now(step-1).and.step>1)error stop 'stale decision reported'
  enddo
  ! Energy mode: the field does work 0.1 per step for steps 1..10, then nothing.
  call screen_schedule_init(2,0,0.25d0)
  count=0;fired=0
  do step=1,20
    call screen_schedule_decide(step)
    if(screen_now(step))then
      count=count+1;fired(count)=step
      call screen_schedule_mark(step)
    endif
    if(step<=10)call screen_schedule_add_work(.1d0)
  enddo
  ! Work after steps 1..k is 0.1k; first eligible step 2. Threshold 0.25:
  ! work at the decision of step 4 is 0.3 -> fire at 4; then +0.3 at 7; +0.3 at 10.
  if(count/=3.or.any(fired(:3)/=[4,7,10]))then
    print *,count,fired(:count)
    error stop 'energy schedule events'
  endif
  if(abs(screen_schedule_work()-1d0)>1d-12)error stop 'field work accumulation'
  ! Negative work (emission) of the same magnitude also triggers.
  call screen_schedule_init(1,0,0.25d0)
  call screen_schedule_add_work(-.3d0)
  call screen_schedule_decide(1)
  if(.not.screen_now(1))error stop 'emission did not trigger'
  ! Maximum spacing still fires without deposition, counted from the last update.
  call screen_schedule_init(1,5,1d0)
  count=0;fired=0
  do step=1,13
    call screen_schedule_decide(step)
    if(screen_now(step))then
      count=count+1;fired(count)=step;call screen_schedule_mark(step)
    endif
    if(step==1)call screen_schedule_add_work(2d0)
  enddo
  if(count/=3.or.any(fired(:3)/=[2,7,12]))then
    print *,count,fired(:count)
    error stop 'energy schedule maximum spacing'
  endif
  print *,'HSEX_UPDATE_SCHEDULE_ENERGY_PASS'
end program
