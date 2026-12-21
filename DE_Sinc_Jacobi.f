! Free-form Fortran 2008 despite the inherited .f filename.
! gfortran -O3 -ffree-form -ffree-line-length-none DE_Sinc_Jacobi.f -llapack -lblas -o de_sinc
! Based on the supplied DE_Sinc_Jacobi.f. Original solver numbers are preserved.
module de_sinc_module
  use, intrinsic :: iso_fortran_env, only: dp=>real64, int64, error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  implicit none
  integer, parameter :: nmax=128
contains
  subroutine set_icond(m,ipat,ti,tf,xi,constL)
    integer,intent(in)::m,ipat
    real(dp),intent(out)::ti,tf,xi(m),constL
    ti=0.0_dp; xi=0.0_dp
    select case(ipat)
    case(0)
      if(m/=1) error stop 'ipat=0 requires m=1'
      tf=1.0_dp; constL=0.0_dp
    case(1)
      if(m/=1) error stop 'ipat=1 requires m=1'
      tf=0.5_dp; xi=1.0_dp; constL=1.0_dp
    case(2)
      if(m<3.or.mod(m,2)==0) error stop 'ipat=2 requires odd m >= 3'
      tf=0.125_dp; xi((m+1)/2)=1.0_dp; constL=4.0_dp
    case(3)
      if(m/=3) error stop 'ipat=3 requires m=3'
      tf=0.2_dp; xi=[2.0_dp,0.5_dp,1.5_dp]
      ! Uniform Lipschitz constant in ||x-x_initial||_infinity <= 1.
      ! The original 1.5 is not valid on this ball. T=0.2 is unchanged.
      constL=5.5_dp
    case default
      error stop 'ipat must be 0,1,2,3'
    end select
  end subroutine

  subroutine func(m,x,f,ipat)
    integer,intent(in)::m,ipat
    real(dp),intent(in)::x(m)
    real(dp),intent(out)::f(m)
    integer::k
    select case(ipat)
    case(0)
      f(1)=1.0_dp
    case(1)
      f(1)=x(1)
    case(2)
      f(1)=-2.0_dp*x(1)+x(2)
      do k=2,m-1
        f(k)=x(k-1)-2.0_dp*x(k)+x(k+1)
      enddo
      f(m)=x(m-1)-2.0_dp*x(m)
    case(3)
      f(1)=x(1)*x(2); f(2)=x(2)*(x(3)-x(1)); f(3)=-x(3)*x(2)
    end select
  end subroutine

  subroutine func_jac(m,x,df,ipat)
    integer,intent(in)::m,ipat
    real(dp),intent(in)::x(m)
    real(dp),intent(out)::df(m,m)
    integer::k
    df=0.0_dp
    select case(ipat)
    case(0)
    case(1)
      df(1,1)=1.0_dp
    case(2)
      do k=1,m
        df(k,k)=-2.0_dp
      enddo
      do k=1,m-1
        df(k+1,k)=1.0_dp; df(k,k+1)=1.0_dp
      enddo
    case(3)
      df(1,1)=x(2); df(1,2)=x(1)
      df(2,1)=-x(2); df(2,2)=x(3)-x(1); df(2,3)=x(2)
      df(3,2)=-x(3); df(3,3)=-x(2)
    end select
  end subroutine

  subroutine build_weights(n,ti,tf,phi,w)
    integer,intent(in)::n
    real(dp),intent(in)::ti,tf
    real(dp),intent(out)::phi(-n:n),w(-n:n,-n:n)
    real(dp)::si(-2*nmax:2*nmax),p(-2*n:2*n),phid(-n:n),h,pi,s
    integer::i,j,k
    if(n<2.or.n>nmax) error stop '2 <= N <= 128 required by inherited Si table'
    h=log(real(n,dp))/real(n,dp); pi=4.0_dp*atan(1.0_dp)
    call setsi(nmax,si)
    do j=-n,n
      s=real(j,dp)*h
      phi(j)=(tf-ti)*0.5_dp*tanh(pi*0.5_dp*sinh(s))+(tf+ti)*0.5_dp
      phid(j)=(tf-ti)*0.5_dp*pi*0.5_dp*cosh(s)/cosh(pi*0.5_dp*sinh(s))**2
    enddo
    do k=-2*n,2*n
      p(k)=h*(0.5_dp+si(k)/pi)
    enddo
    do j=-n,n
      do i=-n,n
        w(i,j)=phid(j)*p(i-j)
      enddo
    enddo
  end subroutine

  subroutine comp_exact_solution(m,n,xe,phi,ipat)
    integer,intent(in)::m,n,ipat
    real(dp),intent(in)::phi(-n:n)
    real(dp),intent(out)::xe(m,-n:n)
    real(dp)::pi,dm,s1,s2,e1,ex
    integer::i,k,l
    pi=4.0_dp*atan(1.0_dp); dm=real(m,dp)
    do i=-n,n
      select case(ipat)
      case(0)
        xe(1,i)=phi(i)
      case(1)
        xe(1,i)=exp(phi(i))
      case(2)
        do k=1,m
          ex=0.0_dp
          do l=1,m
            s1=sin(real(k*l,dp)*pi/(dm+1.0_dp)); s2=sin(real(l,dp)*pi*0.5_dp)
            e1=exp(-4.0_dp*phi(i)*sin(real(l,dp)*pi/(2.0_dp*(dm+1.0_dp)))**2)
            ex=ex+s1*s2*e1
          enddo
          xe(k,i)=ex*2.0_dp/(dm+1.0_dp)
        enddo
      case(3)
        xe(1,i)=2.0_dp+tanh(phi(i))
        xe(2,i)=1.0_dp/(cosh(phi(i))*(2.0_dp*cosh(phi(i))+sinh(phi(i))))
        xe(3,i)=2.0_dp-tanh(phi(i))-xe(2,i)
      end select
    enddo
  end subroutine

  subroutine residual(m,n,ipat,x,xi,w,f,r,rnorm)
    integer,intent(in)::m,n,ipat
    real(dp),intent(in)::x(m,-n:n),xi(m),w(-n:n,-n:n)
    real(dp),intent(out)::f(m,-n:n),r(m,-n:n),rnorm
    integer::i,j
    do j=-n,n
      call func(m,x(:,j),f(:,j),ipat)
    enddo
    do i=-n,n
      r(:,i)=x(:,i)-xi
      do j=-n,n
        r(:,i)=r(:,i)-w(i,j)*f(:,j)
      enddo
    enddo
    rnorm=maxval(abs(r))
    if(.not.all(ieee_is_finite(r))) rnorm=huge(1.0_dp)
  end subroutine

  subroutine fp_sweep(m,n,ipat,isolver,x,xi,w,f)
    integer,intent(in)::m,n,ipat,isolver
    real(dp),intent(inout)::x(m,-n:n),f(m,-n:n)
    real(dp),intent(in)::xi(m),w(-n:n,-n:n)
    integer::i,j,k
    ! Same i,j,k ordering as the uploaded program, including OLD diagonal.
    do i=-n,n
      x(:,i)=xi
      do j=-n,n
        do k=1,m
          x(k,i)=x(k,i)+w(i,j)*f(k,j)
        enddo
      enddo
      if(isolver==1) call func(m,x(:,i),f(:,i),ipat)
    enddo
  end subroutine

  subroutine newton_step(m,n,ipat,x,w,r,info)
    integer,intent(in)::m,n,ipat
    real(dp),intent(inout)::x(m,-n:n)
    real(dp),intent(in)::w(-n:n,-n:n),r(m,-n:n)
    integer,intent(out)::info
    real(dp),allocatable::jac(:,:),rhs(:,:),df(:,:),qmat(:,:),rh(:,:),dh(:,:)
    integer,allocatable::piv(:)
    integer::d,q,i,j,k,l,a,b,ii,jj
    real(dp)::pi,lambda
    external dgesv
    q=2*n+1; info=0
    if(ipat==0) then
      x=x-r
    else if(ipat==2) then
      ! A=Q diag(lambda) Q^T. Solve (I-lambda_l W) for each spatial mode.
      ! This is the exact Newton direction, not a change of discretization.
      ! No dense [m*(2N+1)]^2 matrix is allocated for the heat problem.
      allocate(qmat(m,m),rh(m,q),dh(m,q),jac(q,q),rhs(q,1),piv(q))
      pi=4.0_dp*atan(1.0_dp)
      do l=1,m
        do k=1,m
          qmat(k,l)=sqrt(2.0_dp/real(m+1,dp))*sin(real(k*l,dp)*pi/real(m+1,dp))
        enddo
      enddo
      rh=matmul(transpose(qmat),r)
      do l=1,m
        lambda=-4.0_dp*sin(real(l,dp)*pi/(2.0_dp*real(m+1,dp)))**2
        jac=-lambda*w
        do i=1,q
          jac(i,i)=jac(i,i)+1.0_dp
        enddo
        rhs(:,1)=-rh(l,:)
        call dgesv(q,1,jac,q,piv,rhs,q,info)
        if(info/=0) return
        dh(l,:)=rhs(:,1)
      enddo
      x=x+matmul(qmat,dh)
    else
      d=m*q
      allocate(jac(d,d),rhs(d,1),df(m,m),piv(d))
      jac=0.0_dp
      do j=-n,n
        call func_jac(m,x(:,j),df,ipat)
        do i=-n,n
          do b=1,m
            jj=(j+n)*m+b
            do a=1,m
              ii=(i+n)*m+a
              jac(ii,jj)=-w(i,j)*df(a,b)
            enddo
          enddo
        enddo
      enddo
      do k=1,d
        jac(k,k)=jac(k,k)+1.0_dp
      enddo
      rhs(:,1)=-reshape(r,[d])
      call dgesv(d,1,jac,d,piv,rhs,d,info)
      if(info/=0) return
      x=x+reshape(rhs(:,1),[m,q])
    endif
  end subroutine

  subroutine solve_system(m,n,ipat,isolver,maxiter,tol,xi,w,x,xe,xref,have_ref,trace_unit,it,rn,success)
    integer,intent(in)::m,n,ipat,isolver,maxiter,trace_unit
    real(dp),intent(in)::tol,xi(m),w(-n:n,-n:n),xe(m,-n:n),xref(m,-n:n)
    logical,intent(in)::have_ref
    real(dp),intent(out)::x(m,-n:n),rn
    integer,intent(out)::it
    logical,intent(out)::success
    real(dp),allocatable::f(:,:),r(:,:)
    real(dp)::er
    integer::i,info
    if(isolver<0.or.isolver>2) error stop 'isolver must be 0, 1, or 2'
    allocate(f(m,-n:n),r(m,-n:n))
    do i=-n,n
      x(:,i)=xi
    enddo
    it=0; success=.false.
    do
      call residual(m,n,ipat,x,xi,w,f,r,rn)
      if(trace_unit/=0) then
        er=ieee_value(0.0_dp,ieee_quiet_nan)
        if(have_ref) er=maxval(abs(x-xref))
        write(trace_unit,'(i0,3(",",es25.16e3))') it,rn,er,maxval(abs(x-xe))
      endif
      if(rn<=tol) then
        success=.true.; exit
      endif
      if(it>=maxiter.or.rn>1.0e100_dp.or..not.all(ieee_is_finite(x))) exit
      if(isolver==2) then
        call newton_step(m,n,ipat,x,w,r,info)
        if(info/=0) exit
      else
        call fp_sweep(m,n,ipat,isolver,x,xi,w,f)
      endif
      it=it+1
    enddo
  end subroutine

  subroutine comp_gsnorm(n,w,constL,gsnorm)
    integer,intent(in)::n
    real(dp),intent(in)::w(-n:n,-n:n),constL
    real(dp),intent(out)::gsnorm
    real(dp)::v(-n:n)
    integer::i,j
    ! Nonnegative comparison matrix: |W|, not signed W.
    ! Only its row sums are needed: solve (I-L|E|)v=L(|D|+|F|)1.
    do i=-n,n
      v(i)=constL*sum(abs(w(i,i:n)))
      do j=-n,i-1
        v(i)=v(i)+constL*abs(w(i,j))*v(j)
      enddo
    enddo
    gsnorm=maxval(v)
  end subroutine

  subroutine export_problem(filename,m,n,ipat,ti,tf,xi,phi,w)
    character(*),intent(in)::filename
    integer,intent(in)::m,n,ipat
    real(dp),intent(in)::ti,tf,xi(m),phi(-n:n),w(-n:n,-n:n)
    integer::u,i,j,k
    open(newunit=u,file=filename,status='replace',action='write')
    write(u,'(a)') 'DE_SINC_PROBLEM_V1'
    write(u,*) ipat,m,n
    write(u,'(2(es26.17e3,1x))') ti,tf
    do k=1,m
      write(u,'(es26.17e3)') xi(k)
    enddo
    do i=-n,n
      write(u,'(es26.17e3)') phi(i)
    enddo
    do j=-n,n
      do i=-n,n
        write(u,'(es26.17e3)') w(i,j)
      enddo
    enddo
    close(u)
  end subroutine

  subroutine read_reference(filename,m,n,ipat,xi,w,xref,found)
    character(*),intent(in)::filename
    integer,intent(in)::m,n,ipat
    real(dp),intent(in)::xi(m),w(-n:n,-n:n)
    real(dp),intent(out)::xref(m,-n:n)
    logical,intent(out)::found
    integer::u,ios,ip0,m0,n0,dps,i,j,k
    real(dp)::res,tmp
    character(100)::magic
    inquire(file=filename,exist=found)
    xref=0.0_dp
    if(.not.found) return
    open(newunit=u,file=filename,status='old',action='read')
    read(u,'(a)',iostat=ios) magic
    if(ios/=0.or.trim(magic)/='DE_SINC_REFERENCE_V1') error stop 'Invalid reference file header'
    read(u,*) ip0,m0,n0
    if(ip0/=ipat.or.m0/=m.or.n0/=n) error stop 'Reference case/size mismatch'
    read(u,*) dps,res
    if(dps<80.or..not.ieee_is_finite(res).or.res>1.0e-60_dp.or.res<0) error stop 'Reference accuracy insufficient'
    do k=1,m
      read(u,*) tmp
      if(transfer(tmp,0_int64)/=transfer(xi(k),0_int64)) error stop 'Reference initial state mismatch'
    enddo
    do j=-n,n
      do i=-n,n
        read(u,*) tmp
        if(transfer(tmp,0_int64)/=transfer(w(i,j),0_int64)) error stop 'Reference weight mismatch: regenerate reference80.dat'
      enddo
    enddo
    do i=-n,n
      do k=1,m
        read(u,*) xref(k,i)
      enddo
    enddo
    if(.not.all(ieee_is_finite(xref))) error stop 'Nonfinite reference values'
    close(u)
  end subroutine

  subroutine scan_weights(prefix,nlo,nhi,nstep)
    character(*),intent(in)::prefix
    integer,intent(in)::nlo,nhi,nstep
    real(dp),allocatable::phi(:),w(:,:)
    real(dp)::ti,tf,xi(101),cl,wval,best,ratio
    integer::u,v,ip,n,md,idx,bestn,besti
    if(nlo<2.or.nhi>nmax.or.nlo>nhi.or.nstep<1) error stop 'Invalid weight scan range'
    open(newunit=u,file=trim(prefix)//'_weights.csv',status='replace')
    open(newunit=v,file=trim(prefix)//'_weights_max.csv',status='replace')
    write(u,'(a)') 'ipat,N,T,w_inf,max_row_index,w_over_T'
    write(v,'(a)') 'ipat,N_min,N_max,N_step,max_w_inf,N_at_max,row_at_max'
    do ip=0,3
      md=1
      if(ip==2) md=101
      if(ip==3) md=3
      call set_icond(md,ip,ti,tf,xi(1:md),cl)
      best=-1.0_dp; bestn=-1; besti=0
      do n=nlo,nhi,nstep
        allocate(phi(-n:n),w(-n:n,-n:n))
        call build_weights(n,ti,tf,phi,w)
        idx=maxloc(sum(abs(w),dim=2),dim=1)-n-1
        wval=maxval(sum(abs(w),dim=2)); ratio=wval/(tf-ti)
        write(u,'(i0,",",i0,2(",",es25.16e3),",",i0,",",es25.16e3)') ip,n,tf-ti,wval,idx,ratio
        if(wval>best) then
          best=wval; bestn=n; besti=idx
        endif
        deallocate(phi,w)
      enddo
      write(v,'(4(i0,","),es25.16e3,2(",",i0))') ip,nlo,nhi,nstep,best,bestn,besti
      write(*,'(a,i0,a,es23.15e3,a,i0)') 'ipat=',ip,' max_N w=',best,' first N attaining max=',bestn
    enddo
    close(u); close(v)
  end subroutine

  function median(v) result(x)
    real(dp),intent(in)::v(:)
    real(dp)::x,a(size(v)),tmp
    integer::i,j,k
    a=v
    do i=2,size(a)
      tmp=a(i); j=i-1
      do while(j>=1)
        if(a(j)<=tmp) exit
        a(j+1)=a(j); j=j-1
      enddo
      a(j+1)=tmp
    enddo
    k=size(a)/2
    if(mod(size(a),2)==0) then
      x=(a(k)+a(k+1))*0.5_dp
    else
      x=a(k+1)
    endif
  end function
subroutine setsi(nmax, si)
implicit none
integer, intent(in) :: nmax
integer :: k
real(dp), intent(out) :: si(-2*nmax:2*nmax)
if (nmax /= 128) error stop "setsi requires nmax=128"
si(0)=0.0d0
si(1)=1.851937051982466170361d0
si(2)=1.418151576132628450246d0
si(3)=1.674761798979961265948d0
si(4)=1.492161225584460055488d0
si(5)=1.633964846102835213310d0
si(6)=1.518033961467180605478d0
si(7)=1.616085517451643988592d0
si(8)=1.531131284990665745904d0
si(9)=1.606076891817979873675d0
si(10)=1.53902907957756446035d0
si(11)=1.599685602332216993004d0
si(12)=1.544307522339320502659d0
si(13)=1.595252550589564585049d0
si(14)=1.548083269679785785928d0
si(15)=1.591997975769490242043d0
si(16)=1.550917632803829298071d0
si(17)=1.589507363352956638819d0
si(18)=1.553123463303973272496d0
si(19)=1.587540105959460521882d0
si(20)=1.554888871044744746882d0
si(21)=1.585946994472831461545d0
si(22)=1.556333738245307072358d0
si(23)=1.584630597702548615625d0
si(24)=1.557538071093343915061d0
si(25)=1.583524602037988837984d0
si(26)=1.558557302244981334422d0
si(27)=1.582582310186386404799d0
si(28)=1.559431050403326722880d0
si(29)=1.581769888815912765059d0
si(30)=1.560188383041398825557d0
si(31)=1.581062225183880505554d0
si(32)=1.560851108998709781948d0
si(33)=1.580440288027112310745d0
si(34)=1.561435910729739909517d0
si(35)=1.579889392016345961932d0
si(36)=1.561955766742638492340d0
si(37)=1.579398024389854072445d0
si(38)=1.562420925373798284861d0
si(39)=1.578957032222775751499d0
si(40)=1.562839586736320656988d0
si(41)=1.578559047332564005227d0
si(42)=1.563218390009690585057d0
si(43)=1.578198071532227720154d0
si(44)=1.563562767945476514010d0
si(45)=1.577869172392969464650d0
si(46)=1.563877208964839735115d0
si(47)=1.577568256627067620036d0
si(48)=1.564165453777924373265d0
si(49)=1.577291898931346453346d0
si(50)=1.564430644845111935119d0
si(51)=1.577037211077807320666d0
si(52)=1.564675441367727559542d0
si(53)=1.576801740627193826213d0
si(54)=1.564902108739275905319d0
si(55)=1.576583391729755559952d0
si(56)=1.565112588838288450388d0
si(57)=1.576380362591380993019d0
si(58)=1.565308555784677923374d0
si(59)=1.576191095652701431774d0
si(60)=1.565491460549713722023d0
si(61)=1.576014237564875198623d0
si(62)=1.565662566935342617821d0
si(63)=1.575848606786015117674d0
si(64)=1.565822980809969237991d0
si(65)=1.575693167157597600116d0
si(66)=1.565973674030547250602d0
si(67)=1.575547006211810049325d0
si(68)=1.566115504144547554991d0
si(69)=1.575409317250300626979d0
si(70)=1.566249230715517133402d0
si(71)=1.575279384450939446377d0
si(72)=1.566375528928524719286d0
si(73)=1.575156570422072455860d0
si(74)=1.566495000989940700420d0
si(75)=1.575040305747548204904d0
si(76)=1.566608185727732274567d0
si(77)=1.574930080160667843877d0
si(78)=1.566715566715163590767d0
si(79)=1.574825435058470827921d0
si(80)=1.566817579176233156913d0
si(81)=1.574725957124756117795d0
si(82)=1.566914615880789678536d0
si(83)=1.574631272874871385789d0
si(84)=1.567007032197670991237d0
si(85)=1.574541043970486789047d0
si(86)=1.567095150442899343978d0
si(87)=1.574454963180476646841d0
si(88)=1.567179263635057619257d0
si(89)=1.574372750886296676100d0
si(90)=1.567259638750042751154d0
si(91)=1.574294152048106024988d0
si(92)=1.567336519551362260272d0
si(93)=1.574218933562288747560d0
si(94)=1.567410129059178342332d0
si(95)=1.574146881952705999320d0
si(96)=1.567480671710772152052d0
si(97)=1.574077801347520587144d0
si(98)=1.567548335256503089722d0
si(99)=1.574011511701217099517d0
si(100)=1.56761329242828732869d0
si(101)=1.57394784722783592003d0
si(102)=1.56767570241181320450d0
si(103)=1.57388665501671715214d0
si(104)=1.56773571214890925395d0
si(105)=1.57382779380642363759d0
si(106)=1.56779345749249410447d0
si(107)=1.57377113289614987680d0
si(108)=1.56784906423321513161d0
si(109)=1.57371655117696068857d0
si(110)=1.56790264901410406631d0
si(111)=1.57366393626774807223d0
si(112)=1.56795432014724550239d0
si(113)=1.57361318374293409320d0
si(114)=1.56800417834449020702d0
si(115)=1.57356419644075216943d0
si(116)=1.56805231737258580637d0
si(117)=1.57351688384246611446d0
si(118)=1.56809882464169116580d0
si(119)=1.57347116151418233431d0
si(120)=1.56814378173504543703d0
si(121)=1.57342695060401384683d0
si(122)=1.56818726488654373486d0
si(123)=1.57338417738829663242d0
si(124)=1.56822934541210029514d0
si(125)=1.57334277286136505915d0
si(126)=1.56827009009993328295d0
si(127)=1.57330267236408510562d0
si(128)=1.56830956156426372502d0
si(129)=1.57326381524693954255d0
si(130)=1.56834781856636818379d0
si(131)=1.57322614456397286596d0
si(132)=1.56838491630644731508d0
si(133)=1.57318960679434790155d0
si(134)=1.56842090668935910525d0
si(135)=1.57315415158865091642d0
si(136)=1.56845583856690693983d0
si(137)=1.57311973153741642396d0
si(138)=1.56848975795906078570d0
si(139)=1.57308630195963392499d0
si(140)=1.56852270825621799181d0
si(141)=1.57305382070925273344d0
si(142)=1.56855473040437288370d0
si(143)=1.57302224799792298326d0
si(144)=1.56858586307485666035d0
si(145)=1.57299154623240531239d0
si(146)=1.56861614282012703509d0
si(147)=1.57296167986525231698d0
si(148)=1.56864560421692713673d0
si(149)=1.57293261525751485944d0
si(150)=1.56867427999799245108d0
si(151)=1.57290432055235842644d0
si(152)=1.56870220117336051073d0
si(153)=1.57287676555859130411d0
si(154)=1.56872939714222847019d0
si(155)=1.57284992164320937270d0
si(156)=1.56875589579620677397d0
si(157)=1.57282376163215354651d0
si(158)=1.56878172361473123716d0
si(159)=1.57279825971855678144d0
si(160)=1.56880690575331963203d0
si(161)=1.57277339137782942611d0
si(162)=1.56883146612529111678d0
si(163)=1.57274913328899561152d0
si(164)=1.56885542747750652122d0
si(165)=1.57272546326175032126d0
si(166)=1.56887881146063372363d0
si(167)=1.57270236016875759319d0
si(168)=1.56890163869439433375d0
si(169)=1.57267980388275570180d0
si(170)=1.56892392882820496191d0
si(171)=1.57265777521807579008d0
si(172)=1.56894570059758791222d0
si(173)=1.57263625587621681326d0
si(174)=1.56896697187669167191d0
si(175)=1.57261522839515230734d0
si(176)=1.56898775972723062805d0
si(177)=1.57259467610207382581d0
si(178)=1.56900808044412563040d0
si(179)=1.57257458306930226900d0
si(180)=1.56902794959810198789d0
si(181)=1.57255493407312208821d0
si(182)=1.56904738207547893043d0
si(183)=1.57253571455531476815d0
si(184)=1.56906639211536421821d0
si(185)=1.57251691058718732789d0
si(186)=1.56908499334444920044d0
si(187)=1.57249850883590905657d0
si(188)=1.56910319880958300503d0
si(189)=1.57248049653298551152d0
si(190)=1.56912102100828949452d0
si(191)=1.57246286144471312811d0
si(192)=1.56913847191737698797d0
si(193)=1.57244559184447077642d0
si(194)=1.56915556301977837829d0
si(195)=1.57242867648671638731d0
si(196)=1.56917230532974803953d0
si(197)=1.57241210458256748053d0
si(198)=1.56918870941653170600d0
si(199)=1.57239586577685416951d0
si(200)=1.56920478542661621052d0
si(201)=1.57237995012654208637d0
si(202)=1.56922054310465750337d0
si(203)=1.57236434808043075382d0
si(204)=1.56923599181317765461d0
si(205)=1.57234905046004030365d0
si(206)=1.56925114055111449769d0
si(207)=1.57233404844160617391d0
si(208)=1.56926599797130113740d0
si(209)=1.57231933353910756862d0
si(210)=1.56928057239694666194d0
si(211)=1.57230489758826109209d0
si(212)=1.56929487183718401478d0
si(213)=1.57229073273141612115d0
si(214)=1.56930890400174605101d0
si(215)=1.57227683140329319989d0
si(216)=1.56932267631482628271d0
si(217)=1.57226318631751107002d0
si(218)=1.56933619592817667099d0
si(219)=1.57224979045385192384d0
si(220)=1.56934946973349101451d0
si(221)=1.57223663704621811592d0
si(222)=1.56936250437411898539d0
si(223)=1.57222371957123692519d0
si(224)=1.56937530625615264584d0
si(225)=1.57221103173747304549d0
si(226)=1.56938788155892431684d0
si(227)=1.57219856747521132483d0
si(228)=1.56940023624495194306d0
si(229)=1.57218632092677489216d0
si(230)=1.56941237606936558329d0
si(231)=1.57217428643734622472d0
si(232)=1.56942430658884633714d0
si(233)=1.57216245854626093757d0
si(234)=1.56943603317010687730d0
si(235)=1.57215083197874613380d0
si(236)=1.56944756099794077964d0
si(237)=1.57213940163807705523d0
si(238)=1.56945889508286601515d0
si(239)=1.57212816259812753155d0
si(240)=1.56947004026838627688d0
si(241)=1.57211711009629135200d0
si(242)=1.56948100123789225013d0
si(243)=1.57210623952675319042d0
si(244)=1.56949178252122348412d0
si(245)=1.57209554643408910967d0
si(246)=1.56950238850091018004d0
si(247)=1.57208502650717796528d0
si(248)=1.56951282341811296432d0
si(249)=1.57207467557340622853d0
si(250)=1.56952309137827755934d0
si(251)=1.57206448959314986343d0
si(252)=1.56953319635652019026d0
si(253)=1.57205446465451792690d0
si(254)=1.56954314220275856901d0
si(255)=1.57204459696834352340d0
si(256)=1.56955293264660236860d0
do k=1, 2*nmax
    si(-k)=-si(k)
end do
end subroutine setsi
end module de_sinc_module

program main
  use de_sinc_module
  use, intrinsic :: iso_fortran_env, only: compiler_version,compiler_options
  implicit none
  ! Edit these defaults, or pass a namelist file: ./de_sinc case.nml
  integer :: ipat=2, m=101, n=64, isolver=2 ! 0:Jacobi, 1:GS, 2:Newton, -1:all three
  integer :: maxiter=300, repeats=7, batch=5
  integer :: nscan_min=2, nscan_max=128, nscan_step=1
  real(dp) :: tol=1.0e-12_dp
  character(20) :: mode='solve' ! solve, export, weights
  character(512) :: prefix='de_sinc', reference_file='',config
  logical :: scan_w=.true., require_reference=.false.
  namelist /config_de/ ipat,m,n,isolver,maxiter,repeats,batch,tol,mode,prefix,reference_file, &
    scan_w,nscan_min,nscan_max,nscan_step,require_reference
  real(dp),allocatable::x(:,:),xi(:),xe(:,:),f(:,:),w(:,:),phi(:),xref(:,:),ct(:),wt(:)
  real(dp)::ti,tf,cl,gsnorm,gsbound,h,pi,rn,t0,t1,cpu,wall,errref
  integer::u,v,z,s,first,last,rep,b,it,ios,i,k,rowidx
  integer(int64)::clock0,clock1,clockrate
  logical::ok,found
  character(1)::sn
  character(1024)::stem
  if(command_argument_count()>1) error stop 'Usage: de_sinc [case.nml]'
  if(command_argument_count()==1) then
    call get_command_argument(1,config)
    open(newunit=u,file=trim(config),status='old',action='read',iostat=ios)
    if(ios/=0) error stop 'Cannot open namelist'
    read(u,nml=config_de,iostat=ios)
    if(ios/=0) error stop 'Invalid namelist /config_de/'
    close(u)
  endif
  if(isolver< -1.or.isolver>2) error stop 'Invalid isolver'
  if(repeats<1.or.batch<1.or.maxiter<1.or.tol<=0) error stop 'Invalid repetition/tolerance settings'
  if(n<2.or.n>nmax) error stop 'N must be in 2..128'
  if(ipat==0.or.ipat==1) m=1
  if(ipat==3) m=3
  if(scan_w.or.trim(mode)=='weights') call scan_weights(trim(prefix),nscan_min,nscan_max,nscan_step)
  if(trim(mode)=='weights') stop
  if(trim(mode)/='solve'.and.trim(mode)/='export') error stop 'Unknown mode'
  allocate(x(m,-n:n),xi(m),xe(m,-n:n),xref(m,-n:n),f(m,-n:n),w(-n:n,-n:n),phi(-n:n))
  call set_icond(m,ipat,ti,tf,xi,cl)
  call build_weights(n,ti,tf,phi,w)
  call export_problem(trim(prefix)//'_problem.dat',m,n,ipat,ti,tf,xi,phi,w)
  if(trim(mode)=='export') stop
  call comp_exact_solution(m,n,xe,phi,ipat)
  call comp_gsnorm(n,w,cl,gsnorm)
  pi=4.0_dp*atan(1.0_dp); h=log(real(n,dp))/real(n,dp)
  ! Manuscript Eq.(48), replacing the obsolete denominator 1-1.1*L*T.
  gsbound=exp(1.1_dp*cl*(tf-ti)*(h+1.0_dp))*cl*(tf-ti)*h* &
    (pi/8.0_dp+(1.0_dp+log(2.0_dp*real(n,dp)))/(4.0_dp*pi))
  rowidx=maxloc(sum(abs(w),dim=2),dim=1)-n-1
  write(*,*) 'ipat,m,N,isolver =',ipat,m,n,isolver
  write(*,*) 'w=max_i sum_j abs(w_ij) =',maxval(sum(abs(w),dim=2)),' row=',rowidx
  write(*,*) 'L, ||M_GS||, bound(48) =',cl,gsnorm,gsbound
  if(len_trim(reference_file)==0) reference_file=trim(prefix)//'_reference80.dat'
  call read_reference(trim(reference_file),m,n,ipat,xi,w,xref,found)
  if(require_reference.and..not.found) error stop '80-digit reference missing: run reference80.py first'
  if(.not.found) write(*,'(a)') 'No reference file: reference errors are NaN (not zero).'
  first=isolver; last=isolver
  if(isolver==-1) then
    first=0; last=2
  endif
  allocate(ct(repeats),wt(repeats))
  open(newunit=u,file=trim(prefix)//'_summary.csv',status='replace')
  write(u,'(a)') 'ipat,m,N,isolver,iterations,success,residual,tolerance,have_reference,'// &
    'error_to_rounded_reference,error_to_ODE,cpu_median_s,wall_median_s,cpu_min_s,cpu_max_s,repeats,batch'
  open(newunit=v,file=trim(prefix)//'_timings.csv',status='replace')
  write(v,'(a)') 'ipat,m,N,isolver,repetition,batch,cpu_s,wall_s'
  do s=first,last
    ! Warm-up, then repeated solves. No file output or reference work is timed.
    call solve_system(m,n,ipat,s,maxiter,tol,xi,w,x,xe,xref,found,0,it,rn,ok)
    do rep=1,repeats
      call cpu_time(t0)
      call system_clock(clock0,clockrate)
      do b=1,batch
        call solve_system(m,n,ipat,s,maxiter,tol,xi,w,x,xe,xref,found,0,it,rn,ok)
      enddo
      call system_clock(clock1)
      call cpu_time(t1)
      cpu=(t1-t0)/real(batch,dp)
      wall=real(clock1-clock0,dp)/real(clockrate,dp)/real(batch,dp)
      ct(rep)=cpu; wt(rep)=wall
      write(v,'(6(i0,","),es25.16e3,",",es25.16e3)') ipat,m,n,s,rep,batch,cpu,wall
    enddo
    write(sn,'(i1)') s; stem=trim(prefix)//'_s'//sn
    open(newunit=z,file=trim(stem)//'_history.csv',status='replace')
    write(z,'(a)') 'iteration,residual,error_to_rounded_reference,error_to_ODE'
    call solve_system(m,n,ipat,s,maxiter,tol,xi,w,x,xe,xref,found,z,it,rn,ok)
    close(z)
    errref=ieee_value(0.0_dp,ieee_quiet_nan)
    if(found) errref=maxval(abs(x-xref))
    write(u,'(5(i0,","),l1,2(",",es25.16e3),",",l1,6(",",es25.16e3),2(",",i0))') &
      ipat,m,n,s,it,ok,rn,tol,found,errref,maxval(abs(x-xe)),median(ct),median(wt),minval(ct),maxval(ct),repeats,batch
    open(newunit=z,file=trim(stem)//'_solution.csv',status='replace')
    write(z,'(a)') 'i,k,t,x'
    do i=-n,n
      do k=1,m
        write(z,'(i0,",",i0,2(",",es26.17e3))') i,k,phi(i),x(k,i)
      enddo
    enddo
    close(z)
    write(*,'(a,i0,a,i0,a,l1,a,es13.5,a,es13.5)') &
      'isolver=',s,' iter=',it,' success=',ok,' residual=',rn,' median CPU(s)=',median(ct)
    if(.not.ok) error stop 'Solver failed: see residual/history; no success claim made'
  enddo
  close(u); close(v)
  open(newunit=u,file=trim(prefix)//'_environment.txt',status='replace')
  write(u,'(a)') compiler_version(),compiler_options()
  write(u,'(a,i0)') 'Fortran real64 decimal precision = ',precision(1.0_dp)
  write(u,'(a)') 'Timed: initialization, iterations, true residual tests, Newton Jacobian and linear solves.'
  write(u,'(a)') 'Excluded: weights, reference generation/read, exact ODE evaluation, diagnostic file output.'
  close(u)
end program main
