program test_rsh_literature
  use rsh_parameters, only: s_rsh_parameters,rsh_read
  implicit none
  type(s_rsh_parameters) :: p
  integer :: status,unit,csv_unit,i,j,start,comma,rows,records
  real(8) :: expected_eps,expected_mu
  character(1024) :: csv_path,line,library_path,record_path
  logical :: exists
  character(128) :: fields(6)
  character(8),parameter :: columns(4)=[character(8) :: 'ws','tf','erfc-fit','tf-fit']
  open(newunit=unit,file='si.rsh',status='new')
  write(unit,'(a)')'SALMON_RSH_LITERATURE_V1', &
    'Skone-Govoni-Galli-PRB93-235106-2016-TableI','Si','erfc-fit','END_RSH_PARAMETERS'
  close(unit)
  call rsh_read('si.rsh',p,status)
  if(status/=0)stop 1
  if(abs(p%alpha-1d0/11.76d0)>1d-14.or.p%mu/=.64d0)stop 2
  if(p%samples/=0.or.index(p%source,'Skone')/=1)stop 3
  open(newunit=unit,file='si.rsh',status='old')
  close(unit,status='delete')
  open(newunit=unit,file='bad.rsh',status='new')
  write(unit,'(a)')'SALMON_RSH_LITERATURE_V1', &
    'Skone-Govoni-Galli-PRB93-235106-2016-TableI','NiO','erfc-fit','END_RSH_PARAMETERS'
  close(unit)
  call rsh_read('bad.rsh',p,status)
  if(status==0)stop 4 ! No fitted value exists in the source table.
  open(newunit=unit,file='bad.rsh',status='old')
  close(unit,status='delete')
  call get_command_argument(1,csv_path)
  if(len_trim(csv_path)==0)stop 5
  call get_command_argument(2,library_path)
  if(len_trim(library_path)==0)stop 11
  open(newunit=csv_unit,file=trim(csv_path),status='old')
  read(csv_unit,'(a)')line ! Header.
  rows=0;records=0
  do
    read(csv_unit,'(a)',iostat=status)line
    if(status<0)exit
    if(status/=0)stop 6
    fields='';start=1
    do i=1,6
      comma=index(line(start:),',')
      if(comma==0)then
        fields(i)=trim(line(start:));exit
      endif
      fields(i)=line(start:start+comma-2);start=start+comma
    enddo
    read(fields(2),*)expected_eps
    do j=1,4
      open(newunit=unit,file='table.rsh',status='new')
      write(unit,'(a)')'SALMON_RSH_LITERATURE_V1', &
        'Skone-Govoni-Galli-PRB93-235106-2016-TableI',trim(fields(1)),trim(columns(j)),'END_RSH_PARAMETERS'
      close(unit)
      call rsh_read('table.rsh',p,status)
      record_path=trim(library_path)//'/'//trim(fields(1))//'-'//trim(columns(j))//'.rsh'
      inquire(file=trim(record_path),exist=exists)
      if(len_trim(fields(j+2))==0)then
        if(status==0)stop 7
        if(exists)stop 12 ! Do not invent missing fitted parameters.
      else
        read(fields(j+2),*)expected_mu
        if(status/=0)stop 8
        if(abs(p%epsilon-expected_eps)>1d-14.or.abs(p%mu-expected_mu)>1d-14)stop 9
        if(.not.exists)stop 13
        call rsh_read(trim(record_path),p,status)
        if(status/=0)stop 14
        if(abs(p%epsilon-expected_eps)>1d-14.or.abs(p%mu-expected_mu)>1d-14)stop 15
        if(abs(p%alpha-1d0/expected_eps)>1d-14)stop 16
        records=records+1
      endif
      open(newunit=unit,file='table.rsh',status='old')
      close(unit,status='delete')
    enddo
    rows=rows+1
  enddo
  close(csv_unit)
  if(rows/=23)stop 10
  if(records/=68)stop 17
  write(*,'(a)')'RSH_LITERATURE_TEST_PASS'
end program
