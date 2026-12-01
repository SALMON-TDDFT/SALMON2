program peierls_grid_test
 use hsex_peierls, only:s_peierls_images,s_peierls_table,peierls_build,peierls_prepare,peierls_phase
 use hsex_peierls_grid, only:s_peierls_grid,s_peierls_grid_table,peierls_grid_build,peierls_grid_prepare,peierls_grid_phase
 use hsex_peierls_grid, only:s_peierls_grid_values,peierls_grid_expand,peierls_grid_offsets,peierls_grid_batch
 use hsex_screen_math, only:screen_sites
 use, intrinsic :: ieee_arithmetic, only:ieee_value,ieee_quiet_nan,ieee_positive_inf
 implicit none
 type(s_peierls_images)::full
 type(s_peierls_grid)::compact
 type(s_peierls_table)::table
 type(s_peierls_grid_table)::ctable
 type(s_peierls_grid_values)::values
 real(8)::cell(3,3),r(3,8),ac(3),error
 real(8),allocatable::position(:,:)
 integer::sites(3,8),n,a,p,l,status,m1,m2,ij(3),pass
 integer(8)::index
 complex(8)::f,g,df(3),dg(3),batch(1),gradient(3,1)
 integer::offsets(1),mult(1)
 call screen_sites([2,2,2],sites)
 do pass=1,2
  cell=reshape([3d0,.2d0,.1d0,.3d0,3.4d0,.2d0,.1d0,.4d0,3.8d0],[3,3])
  if(pass==2)cell=reshape([3.8d0,3.8d0,0d0,0d0,3.8d0,3.8d0,3.8d0,0d0,3.8d0],[3,3])
  r=matmul(cell,real(sites,8))
  do n=2,3
   allocate(position(3,n**3))
   do a=0,n**3-1
    ij=[mod(a,n),mod(a/n,n),a/n**2]
    position(:,a+1)=matmul(cell,(real(ij,8)+.37d0)/n)
   enddo
   call peierls_build(cell,[2,2,2],position,r,1,n**6,full,status)
   if(status/=0)error stop 'full build'
   call peierls_grid_build(cell,[2,2,2],n,r,compact,status)
   if(status/=0)error stop 'compact build'
   ac=[.13d0,-.07d0,.21d0]
   call peierls_prepare(full,ac,table,status)
   if(status/=0)error stop 'full prepare'
   call peierls_grid_prepare(compact,ac,ctable,status)
   if(status/=0)error stop 'compact prepare'
   call peierls_grid_expand(compact,ac,values,status)
   if(status/=0)error stop 'expanded prepare'
   error=0d0
   do l=1,8
    do p=1,n**6
     index=int(l-1,8)*n**6+p
     call peierls_phase(full,table,index,f,m1,df)
     call peierls_grid_phase(compact,ctable,ac,p,l,g,m2,dg)
     if(m1/=m2)error stop 'tie multiplicity'
     call peierls_grid_offsets(compact,values,p,offsets)
     call peierls_grid_batch(values,offsets,l,batch,mult,gradient)
     if(mult(1)/=m1)error stop 'batch multiplicity'
     error=max(error,abs(f-batch(1)),maxval(abs(df-gradient(:,1))))
     error=max(error,abs(f-g),maxval(abs(df-dg)))
    enddo
   enddo
   if(error>1d-11)error stop 'compact phase/derivative'
   print *,'PEIERLS_GRID_PASS cell/boxes/error',pass,n,error
   deallocate(position)
  enddo
 enddo
 call peierls_grid_expand(compact,ac,values,status,1_8)
 if(status/=2)error stop 'budget fallback not selected'
 ac(1)=ieee_value(0d0,ieee_quiet_nan)
 call peierls_grid_expand(compact,ac,values,status)
 if(status==0)error stop 'NaN A accepted'
 ac(1)=ieee_value(0d0,ieee_positive_inf)
 call peierls_grid_expand(compact,ac,values,status)
 if(status==0)error stop 'infinite A accepted'
 print *,'PEIERLS_GRID_NONFINITE_REJECTION_PASS'
end program
