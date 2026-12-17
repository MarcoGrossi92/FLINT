module ytf_mix_mod
implicit none
contains
subroutine ytf_mix(roi,temp,omegadot)
use FLINT_Lib_Thermodynamic
use FLINT_Lib_Chemistry_data
use FLINT_Lib_Chemistry_falloff
implicit none
real(8), intent(inout) :: roi(ns)
real(8), intent(in)    :: temp
real(8), intent(out)   :: omegadot(ns)

real(8) :: coi(ns), Tdiff
real(8) :: M !< Third body
real(8) :: pres, lnp !< Ideal-gas pressure [Pa] and ln(p) for PLOG
integer :: is, T_i, Tint(2)
real(8) :: prodf(1:12)
real(8) :: prodb(1:12)
real(8) :: k(2) !< Pressure-dependent rate coefficients

! Define the whole INTENT(OUT) block first: an INTENT(OUT) dummy is undefined on
! entry, so species after this routine's own slots (allowed by the mechanism
! contract: they are inert) would otherwise receive whatever the caller passed.
omegadot = 0.0d0

do is = 1, ns
  coi(is) = roi(is)/Wm_tab(is) ! kmol/m^3
enddo
T_i = int(temp)
Tdiff = temp - T_i
Tint(1) = T_i
Tint(2) = T_i + 1
pres = sum(coi(1:ns))*Runiv*temp
if (pres > 0.0d0) then
  lnp = log(pres)
else
  lnp = -huge(1.0d0)
endif
! reac n. 1: H + O2 <=> O + OH
prodf(1)=f_kf(1,Tint,Tdiff)*(coi(2))*(coi(3))
prodb(1)=f_kb(1,Tint,Tdiff)*(coi(4))*(coi(5))
! reac n. 2: H2 + O => H + OH
prodf(2)=f_kf(2,Tint,Tdiff)*(coi(1))*(coi(4))
! reac n. 3: 2 H + M <=> H2 + M
M=sum(coi(1:8))+coi(1)*1.5d0+coi(6)*11.0d0
prodf(3)=f_kf(3,Tint,Tdiff)*(coi(3)*coi(3))*M
prodb(3)=f_kb(3,Tint,Tdiff)*(coi(1))*M
! reac n. 4: H + OH + H2O <=> H2O + H2O
M=coi(6)
prodf(4)=f_kf(4,Tint,Tdiff)*(coi(3))*(coi(5))*M
prodb(4)=f_kb(4,Tint,Tdiff)*(coi(6))*M
! reac n. 5: 1.5 H2 + 0.75 O2 (+M) <=> 1.5 H2O (+M)
M=0.5d0*sum(coi(1:8))+coi(6)*3.5d0
k = f_k_troe(1,Tint,Tdiff,M)
prodf(5)=k(1)*(pow_order(coi(1),1.5d0))*(pow_order(coi(2),0.75d0))
prodb(5)=k(2)*(pow_order(coi(6),1.5d0))
! reac n. 6: H2O2 (+N2) => 2 OH (+N2)
M=coi(8)*2.0d0
k = f_k_lindemann(1,Tint,Tdiff,M)
prodf(6)=k(1)*(coi(7))
! reac n. 7: H2 + O2 <=> 2 OH
k = f_k_plog(1,Tint,Tdiff,lnp)
prodf(7)=k(1)*(coi(1))*(coi(2))
prodb(7)=k(2)*(coi(5)*coi(5))
! reac n. 8: H2 + O2 <=> 2 OH
k = f_k_plog(2,Tint,Tdiff,lnp)
prodf(8)=k(1)*(coi(1))*(coi(2))
prodb(8)=k(2)*(coi(5)*coi(5))
! reac n. 9: 2 OH <=> H2O2
k = f_k_plog(3,Tint,Tdiff,lnp)
prodf(9)=k(1)*(coi(5)*coi(5))
prodb(9)=k(2)*(coi(7))
! reac n. 10: 1.5 H2 + O2 => H2O + 0.5 H2O2
k = f_k_plog(4,Tint,Tdiff,lnp)
prodf(10)=k(1)*(coi(2))*(coi(7))
! reac n. 11: H2O + 0.5 H2O2 => 1.5 H2 + O2
k = f_k_plog(5,Tint,Tdiff,lnp)
prodf(11)=k(1)*(pow_order(coi(1),-1.5d0))*(coi(2))*(coi(6))*(pow_order(coi(7),1.5d0))
! reac n. 12: 0.001 H2 + 0.0005 O2 => 0.001 H2O
prodf(12)=f_kf(5,Tint,Tdiff)*(pow_order(coi(1),0.001d0))*(pow_order(coi(2),0.00050000000000000001d0))
! species source terms
omegadot(1)=omegadot(1)-prodf(2)+(prodf(3)-prodb(3))-1.5d0*(prodf(5)-prodb(5))-(prodf(7)-prodb(7))-(prodf(8)-prodb(8))-1.5d0*prodf(10)
omegadot(1)=omegadot(1)+1.5d0*prodf(11)-0.001d0*prodf(12)
omegadot(1)=Wm_tab(1)*omegadot(1)
omegadot(2)=omegadot(2)-(prodf(1)-prodb(1))-0.75d0*(prodf(5)-prodb(5))-(prodf(7)-prodb(7))-(prodf(8)-prodb(8))-prodf(10)+prodf(11)
omegadot(2)=omegadot(2)-0.00050000000000000001d0*prodf(12)
omegadot(2)=Wm_tab(2)*omegadot(2)
omegadot(3)=omegadot(3)-(prodf(1)-prodb(1))+prodf(2)-2.0d0*(prodf(3)-prodb(3))-(prodf(4)-prodb(4))
omegadot(3)=Wm_tab(3)*omegadot(3)
omegadot(4)=omegadot(4)+(prodf(1)-prodb(1))-prodf(2)
omegadot(4)=Wm_tab(4)*omegadot(4)
omegadot(5)=omegadot(5)+(prodf(1)-prodb(1))+prodf(2)-(prodf(4)-prodb(4))+2.0d0*prodf(6)+2.0d0*(prodf(7)-prodb(7))+2.0d0*(prodf(8)-prodb(8))
omegadot(5)=omegadot(5)-2.0d0*(prodf(9)-prodb(9))
omegadot(5)=Wm_tab(5)*omegadot(5)
omegadot(6)=omegadot(6)+(prodf(4)-prodb(4))+1.5d0*(prodf(5)-prodb(5))+prodf(10)-prodf(11)+0.001d0*prodf(12)
omegadot(6)=Wm_tab(6)*omegadot(6)
omegadot(7)=omegadot(7)-prodf(6)+(prodf(9)-prodb(9))+0.5d0*prodf(10)-0.5d0*prodf(11)
omegadot(7)=Wm_tab(7)*omegadot(7)
end subroutine ytf_mix
end module ytf_mix_mod
