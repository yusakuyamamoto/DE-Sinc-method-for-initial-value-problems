program main
parameter (nmax=128)
parameter (n=64)   ! The number of integration points is 2n+1.
!parameter (m=1, ipat=0)   ! Example 0. m is the dimension of vector x. m=1.
!parameter (m=1, ipat=1)   ! Example 1. m is the dimension of vector x. m=1.
parameter (m=101, ipat=2)   ! Example 2. m is the dimension of vector x.
!parameter (m=3, ipat=3)   ! Example 3. m is the dimension of vector x. m=3.
parameter (maxiter=14)   ! Maximum number of Jacobi or Gauss-Seidel iterations.
parameter (isolver=0)   ! 0:Jacobi, 1:Gauss-Seidel
implicit real*8 (a-h,o-z)
double precision ti, tf, h, pi, zero, one, errmax, constL, gsnorm, gsnbound   ! [ti, tf] is the time interval.
!   x: dependent variable vector, xi: initial value vector, xe, analytical solution f: right-hand side vector
!   phi: DE transformation function that maps (-\infty, \infty) to (a,b).
!   phid: derivative of phi.
!   si: si(i) is Si(i\pi).0
!   p: h*(1/2+Si(k\pi)/\pi)
!   w: weight matrix
!   EL, DFL: auxiliary matrices to compute ||M_GS||
double precision x(m,-n:n), xi(m), xe(m,-n:n), f(m,-n:n), phi(-n:n), phid(-n:n)
double precision si(-2*nmax:2*nmax), p(-2*n:2*n), w(-n:n,-n:n), EL(-n:n,-n:n), DFL(-n:n,-n:n), tmp, tmp2
zero=0.0d0
one=1.0d0
pi=atan(1.0d0)*4.0d0
call set_icond(m,ipat,ti,tf,xi,constL)
h=log(dble(n))/dble(n)
print *, 'ipat, N, h =', ipat, N, h
do j=-n, n
    phi(j)=(tf-ti)*0.5d0*tanh(pi*0.5d0*sinh(dble(j)*h))  + (tf+ti)*0.5d0
    phid(j)=(tf-ti)*0.5d0*pi*0.5d0*cosh(dble(j)*h)/(cosh(pi*0.5d0*sinh(dble(j)*h)))**2
end do
call setsi(nmax, si)
do k=-2*n, 2*n
    p(k)=h*(0.5d0+si(k)/pi)
end do
do j=-n, n
    do i=-n, n
        w(i,j)=phid(j)*p(i-j)
    end do
end do
call comp_gsnorm(n, w, EL, DFL, constL, gsnorm)
print *, '||M_GS|| =', gsnorm
gsnbound=constL*(tf-ti)*h/(one-1.1d0*constL*(tf-ti))*(pi/8.0d0+one*(one+log(2.0d0*dble(n)))/(pi*4.0d0))
print *, '||M_GS|| bound =', gsnbound
call comp_exact_solution(m, n, xe, phi, ipat)
print *, 'deviation from the exact solution'
call DE_Sinc_colloc(m, n, maxiter, x, xi, xe, f, phi, w, ipat, 1)
do i=-n, n
   do k=1, m
      xe(k,i)=x(k,i)
   end do
end do
print *, 'deviation from the converged solution of the Gauss-Seidel iteration'
call DE_Sinc_colloc(m, n, maxiter, x, xi, xe, f, phi, w, ipat, isolver)
if (ipat.eq.0) then
   do i=-n, n
       print *, x(1,i), phi(i)
   end do
else if (ipat.eq.1) then
   do i=-n, n
       print *, x(1,i), exp(phi(i))
   end do
end if
    print *, "Hello world!"
end program main
!!!
subroutine set_icond(m,ipat,ti,tf,xi,constL)
implicit real*8 (a-h,o-z)
double precision ti, tf, xi(m), zero, one, constL
zero=0.0d0
one=1.0d0
if (ipat.eq.0) then
   ti=zero
   tf=one
   xi(1)=zero
   constL=one
else if (ipat.eq.1) then   ! Scalar linear ODE: dx/dt=x, x(0)=1.
   ti=zero
   tf=0.5d0
   xi(1)=one
   constL=one
else if (ipat.eq.2) then
   ti=zero
   tf=0.125d0
   do i=1, m
      xi(i)=zero
   end do
   xi((m+1)/2)=one
   constL=4.0d0
else if (ipat.eq.3) then
   ti=zero
   tf=0.2d0
   do i=1, 3
      if (i.eq.1) xi(i)=2.0d0
      if (i.eq.2) xi(i)=0.5d0
      if (i.eq.3) xi(i)=1.5d0
   end do
   constL=1.5d0
end if
end subroutine set_icond
!!!
subroutine func(m, n, x, f, ipat)
implicit real*8 (a-h,o-z)
double precision x(m), f(m)
if (ipat.eq.0) then
   f(1)=1.0d0
else if (ipat.eq.1) then
   f(1)=x(1)
else if (ipat.eq.2) then
   f(1)=-2.0d0*x(1)+x(2)
   do i=2, m-1
      f(i)=x(i-1)-2.0d0*x(i)+x(i+1)
   end do
   f(m)=x(m-1)-2.0d0*x(m)
else if (ipat.eq.3) then
   f(1)=x(1)*x(2)
   f(2)=x(2)*(x(3)-x(1))
   f(3)=-x(3)*x(2)
end if
end subroutine func
!!!
subroutine comp_exact_solution(m, n, xe, phi, ipat)
implicit real*8 (a-h,o-z)
double precision xe(m,-n:n), phi(-n:n), pi, dm, exact, s1, s2, e1
pi=atan(1.0d0)*4.0d0
dm=dble(m)
if (ipat.eq.0) then
   do i=-n, n
      xe(1,i)=phi(i)
   end do
else if (ipat.eq.1) then
   do i=-n, n
      xe(1,i)=exp(phi(i))
   end do
else if (ipat.eq.2) then
   do i=-n, n
      do k=1, m
         exact=0.0d0
         do l=1, m
            s1=sin(dble(k*l)*pi/(dm+1.0d0))
            s2=sin(dble(l)*pi*0.5d0)
            e1=exp(-4.0d0*phi(i)*(sin(dble(l)*pi/(2.0d0*(dm+1.0d0))))**2)
            exact=exact+s1*s2*e1
         end do
         xe(k,i)=exact*2.0d0/(dm+1.0d0)
      end do
   end do
else if (ipat.eq.3) then
   do i=-n, n
      xe(1,i)=2.0d0+tanh(phi(i))
      xe(2,i)=1.0d0/(cosh(phi(i))*(2.0d0*cosh(phi(i))+sinh(phi(i))))
      xe(3,i)=2.0d0-tanh(phi(i))-1.0d0/(cosh(phi(i))*(2.0d0*cosh(phi(i))+sinh(phi(i))))
   end do
end if
end subroutine comp_exact_solution
!!!
subroutine DE_Sinc_colloc(m, n, maxiter, x, xi, xe, f, phi, w, ipat, isolver)
implicit real*8 (a-h,o-z)
double precision errmax
double precision x(m,-n:n), xi(m), xe(m,-n:n), f(m,-n:n), phi(-n:n), w(-n:n,-n:n)
do i=-n, n
    do k=1, m
        x(k,i)=xi(k)
    end do
    call func(m, n, x(1,i), f(1,i), ipat)
end do
if (isolver.eq.0) then
    do iter=1, maxiter
        do i=-n, n
            call func(m, n, x(1,i), f(1,i), ipat)
        end do
        do i=-n, n
            do k=1, m
                x(k,i)=xi(k)
            end do
            do j=-n, n
                do k=1, m
                    x(k,i)=x(k,i)+w(i,j)*f(k,j)
                end do
            end do
        end do
    call checkerr(m, n, x, xe, errmax)
    print *, "iter, maximum error =", iter, errmax
    end do
else
    do iter=1, maxiter
        do i=-n, n
            do k=1, m
                x(k,i)=xi(k)
            end do
            do j=-n, n
                do k=1, m
                    x(k,i)=x(k,i)+w(i,j)*f(k,j)
                end do
            end do
            call func(m, n, x(1,i), f(1,i), ipat)
        end do
    call checkerr(m, n, x, xe, errmax)
    print *, "iter, maximum error =", iter, errmax
    end do
end if
end subroutine DE_Sinc_colloc
!!!
subroutine checkerr(m, n, x, xe, errmax)
implicit real*8 (a-h,o-z)
double precision x(m,-n:n), xe(m,-n:n), errmax
errmax=0.0d0
do i=-n, n
   do k=1, m
      errmax=max(errmax,abs(x(k,i)-xe(k,i)))
   end do
end do
end subroutine checkerr
!!!
subroutine comp_gsnorm(n, w, EL, DFL, constL, gsnorm)
implicit real*8 (a-h,o-z)
double precision w(-n:n,-n:n), EL(-n:n,-n:n), DFL(-n:n,-n:n)
double precision constL, gsnorm, tmp
do j = -n, n
   do i=-n, j
      EL(i,j)=0.0d0
      DFL(i,j)=w(i,j)*constL
   end do
   do i=j+1, n
      EL(i,j)=-w(i,j)*constL
      DFL(i,j)=0.0d0
   end do
end do
do k=-n, n
   do i=-n, n
      do j=-n, i-1
         DFL(i,k)=DFL(i,k)-EL(i,j)*DFL(j,k)
      end do
   end do
end do
gsnorm=0.0d0
do i=-n, n
   tmp=0.0d0
   do j=-n, n
      tmp=tmp+abs(DFL(i,j))
   end do
!   print *, 'i, tmp =', i, tmp
   if (tmp > gsnorm) gsnorm=tmp
end do
end subroutine comp_gsnorm
!!!
subroutine setsi(nmax, si)
implicit real*8 (a-h,o-z)
double precision si(-2*nmax:2*nmax)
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
