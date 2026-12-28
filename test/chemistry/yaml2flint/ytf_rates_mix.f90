module ytf_rates_mix_mod
implicit none
contains
subroutine ytf_rates_mix(roi,temp,omegadot)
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
real(8) :: prodf(1:15)
real(8) :: prodb(1:15)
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
! reac n. 1: H + O2 (+M) <=> HO2 (+M)
M=sum(coi(1:9))+coi(1)+coi(6)*5.0d0
k = f_k_sri(1,Tint,Tdiff,M)
prodf(1)=k(1)*(coi(2))*(coi(3))
prodb(1)=k(2)*(coi(8))
! reac n. 2: H2O2 (+M) => 2 OH (+M)
M=sum(coi(1:9))
k = f_k_sri(2,Tint,Tdiff,M)
prodf(2)=k(1)*(coi(7))
! reac n. 3: H + OH (+N2) <=> H2O (+N2)
M=coi(9)
k = f_k_sri(3,Tint,Tdiff,M)
prodf(3)=k(1)*(coi(3))*(coi(5))
prodb(3)=k(2)*(coi(6))
! reac n. 4: H + HO2 (+M) <=> H2O2 (+M)
M=sum(coi(1:9))
k = f_k_troe(1,Tint,Tdiff,M)
prodf(4)=k(1)*(coi(3))*(coi(8))
prodb(4)=k(2)*(coi(7))
! reac n. 5: HO2 <=> O + OH
k = f_k_chebyshev(1,Tint,Tdiff,lnp)
prodf(5)=k(1)*(coi(8))
prodb(5)=k(2)*(coi(4))*(coi(5))
! reac n. 6: 0.5 H2 + N2 + O2 => 0.5 H2O2 + N2 + 0.5 O2
k = f_k_chebyshev(2,Tint,Tdiff,lnp)
prodf(6)=k(1)*(pow_order(coi(1),0.25d0))*(pow_order(coi(2),1.5d0))*(pow_order(coi(6),-0.5d0))*(coi(9))
! reac n. 7: H2O2 <=> 2 OH
prodf(7)=f_kf(1,Tint,Tdiff)*(coi(7))
prodb(7)=f_kb(1,Tint,Tdiff)*(coi(5)*coi(5))
! reac n. 8: 2 OH + N2 <=> H2O + O + N2
M=coi(9)
k = f_k_plog(1,Tint,Tdiff,lnp)
prodf(8)=k(1)*(coi(5)*coi(5))*M
prodb(8)=k(2)*(coi(4))*(coi(6))*M
! reac n. 9: H2O2 + H <=> H2O + O + H
M=coi(3)
k = f_k_plog(2,Tint,Tdiff,lnp)
prodf(9)=k(1)*(coi(7))*M
prodb(9)=k(2)*(coi(4))*(coi(6))*M
! reac n. 10: H2 + 0.5 O2 (+M) => H2O (+M)
M=sum(coi(1:9))
k = f_k_lindemann(1,Tint,Tdiff,M)
prodf(10)=k(1)*(pow_order(coi(1),0.5d0))*(pow_order(coi(2),1.3d0))
! reac n. 11: H2 + O (+M) => H2O (+M)
M=sum(coi(1:9))
k = f_k_troe(2,Tint,Tdiff,M)
prodf(11)=k(1)*(pow_order(coi(1),0.69999999999999996d0))*(coi(4))*(pow_order(coi(6),0.5d0))
! reac n. 12: O + OH (+M) => HO2 (+M)
M=sum(coi(1:9))
k = f_k_sri(4,Tint,Tdiff,M)
prodf(12)=k(1)*(pow_order(coi(4),1.5d0))*(coi(5))
! reac n. 13: H2 + O <=> H + OH
prodf(13)=f_kf(2,Tint,Tdiff)*(coi(1))*(coi(4))
prodb(13)=f_kb(2,Tint,Tdiff)*(coi(3))*(coi(5))
! reac n. 14: H2 + O + M <=> H2O + M
M=sum(coi(1:9))+coi(6)*4.0d0
prodf(14)=f_kf(3,Tint,Tdiff)*(coi(1))*(coi(4))*M
prodb(14)=f_kb(3,Tint,Tdiff)*(coi(6))*M
! reac n. 15: H + O2 <=> O + OH
prodf(15)=f_kf(4,Tint,Tdiff)*(coi(2))*(coi(3))
prodb(15)=f_kb(4,Tint,Tdiff)*(coi(4))*(coi(5))
! species source terms
omegadot(1)=omegadot(1)-0.5d0*prodf(6)-prodf(10)-prodf(11)-(prodf(13)-prodb(13))-(prodf(14)-prodb(14))
omegadot(1)=Wm_tab(1)*omegadot(1)
omegadot(2)=omegadot(2)-(prodf(1)-prodb(1))-0.5d0*prodf(6)-0.5d0*prodf(10)-(prodf(15)-prodb(15))
omegadot(2)=Wm_tab(2)*omegadot(2)
omegadot(3)=omegadot(3)-(prodf(1)-prodb(1))-(prodf(3)-prodb(3))-(prodf(4)-prodb(4))+(prodf(13)-prodb(13))-(prodf(15)-prodb(15))
omegadot(3)=Wm_tab(3)*omegadot(3)
omegadot(4)=omegadot(4)+(prodf(5)-prodb(5))+(prodf(8)-prodb(8))+(prodf(9)-prodb(9))-prodf(11)-prodf(12)-(prodf(13)-prodb(13))
omegadot(4)=omegadot(4)-(prodf(14)-prodb(14))+(prodf(15)-prodb(15))
omegadot(4)=Wm_tab(4)*omegadot(4)
omegadot(5)=omegadot(5)+2.0d0*prodf(2)-(prodf(3)-prodb(3))+(prodf(5)-prodb(5))+2.0d0*(prodf(7)-prodb(7))-2.0d0*(prodf(8)-prodb(8))-prodf(12)
omegadot(5)=omegadot(5)+(prodf(13)-prodb(13))+(prodf(15)-prodb(15))
omegadot(5)=Wm_tab(5)*omegadot(5)
omegadot(6)=omegadot(6)+(prodf(3)-prodb(3))+(prodf(8)-prodb(8))+(prodf(9)-prodb(9))+prodf(10)+prodf(11)+(prodf(14)-prodb(14))
omegadot(6)=Wm_tab(6)*omegadot(6)
omegadot(7)=omegadot(7)-prodf(2)+(prodf(4)-prodb(4))+0.5d0*prodf(6)-(prodf(7)-prodb(7))-(prodf(9)-prodb(9))
omegadot(7)=Wm_tab(7)*omegadot(7)
omegadot(8)=omegadot(8)+(prodf(1)-prodb(1))-(prodf(4)-prodb(4))-(prodf(5)-prodb(5))+prodf(12)
omegadot(8)=Wm_tab(8)*omegadot(8)
end subroutine ytf_rates_mix

subroutine ytf_rates_mix_jac(roi,temp,dwdr,dwdT)
use FLINT_Lib_Thermodynamic
use FLINT_Lib_Chemistry_data
use FLINT_Lib_Chemistry_falloff
implicit none
real(8), intent(in)  :: roi(ns), temp
real(8), intent(out) :: dwdr(ns,ns)
real(8), intent(out) :: dwdT(ns)

real(8) :: coi(ns), inv_wm
real(8) :: Tdiff
real(8) :: row_tb(1:9)
real(8) :: ctot, pres, lnp, inv_ctot, row_plog(1:9)
integer :: is, i, j, T_i, Tint(2)
real(8) :: bp, dkb_T, dkf_T, dq_M, dq_T, fp, kb, kbM, kf, kfM, tmp
real(8) :: fv(4)
real(8) :: M
real(8) :: k(2)
real(8) :: dk_M(2)
real(8) :: dk_lnp(2)
real(8) :: dk_T(2)

dwdr = 0.0d0
dwdT = 0.0d0
row_tb = 0.0d0
row_plog = 0.0d0
do is = 1, ns
  coi(is) = roi(is)/Wm_tab(is)
enddo
T_i = int(temp)
Tdiff = temp - T_i
Tint(1) = T_i
Tint(2) = T_i + 1
ctot = sum(coi(1:ns))
pres = ctot*Runiv*temp
if (pres > 0.0d0) then
  lnp = log(pres)
  inv_ctot = 1.0d0 / ctot
else
  lnp = -huge(1.0d0)
  inv_ctot = 0.0d0
endif
! reac n. 1: H + O2 (+M) <=> HO2 (+M)
fp = (coi(2))*(coi(3))
M=sum(coi(1:9))+coi(1)+coi(6)*5.0d0
call f_k_sri_deriv(1,Tint,Tdiff,M,k,dk_M,dk_T)
dq_M = dk_M(1)*fp - dk_M(2)*coi(8)
row_tb(2) = row_tb(2)-dq_M
row_tb(3) = row_tb(3)-dq_M
row_tb(8) = row_tb(8)+dq_M
tmp = dq_M
dwdr(2,1) = dwdr(2,1)-tmp
dwdr(3,1) = dwdr(3,1)-tmp
dwdr(8,1) = dwdr(8,1)+tmp
tmp = k(1)*coi(3)
dwdr(2,2) = dwdr(2,2)-tmp
dwdr(3,2) = dwdr(3,2)-tmp
dwdr(8,2) = dwdr(8,2)+tmp
tmp = k(1)*coi(2)
dwdr(2,3) = dwdr(2,3)-tmp
dwdr(3,3) = dwdr(3,3)-tmp
dwdr(8,3) = dwdr(8,3)+tmp
tmp = 5.0d0*dq_M
dwdr(2,6) = dwdr(2,6)-tmp
dwdr(3,6) = dwdr(3,6)-tmp
dwdr(8,6) = dwdr(8,6)+tmp
tmp = -k(2)
dwdr(2,8) = dwdr(2,8)-tmp
dwdr(3,8) = dwdr(3,8)-tmp
dwdr(8,8) = dwdr(8,8)+tmp
dq_T = dk_T(1)*fp - dk_T(2)*coi(8)
dwdT(2) = dwdT(2)-dq_T
dwdT(3) = dwdT(3)-dq_T
dwdT(8) = dwdT(8)+dq_T
! reac n. 2: H2O2 (+M) => 2 OH (+M)
M=sum(coi(1:9))
call f_k_sri_deriv(2,Tint,Tdiff,M,k,dk_M,dk_T)
dq_M = dk_M(1)*coi(7)
row_tb(5) = row_tb(5)+2.0d0*dq_M
row_tb(7) = row_tb(7)-dq_M
tmp = k(1)
dwdr(5,7) = dwdr(5,7)+2.0d0*tmp
dwdr(7,7) = dwdr(7,7)-tmp
dq_T = dk_T(1)*coi(7)
dwdT(5) = dwdT(5)+2.0d0*dq_T
dwdT(7) = dwdT(7)-dq_T
! reac n. 3: H + OH (+N2) <=> H2O (+N2)
fp = (coi(3))*(coi(5))
M=coi(9)
call f_k_sri_deriv(3,Tint,Tdiff,M,k,dk_M,dk_T)
dq_M = dk_M(1)*fp - dk_M(2)*coi(6)
tmp = k(1)*coi(5)
dwdr(3,3) = dwdr(3,3)-tmp
dwdr(5,3) = dwdr(5,3)-tmp
dwdr(6,3) = dwdr(6,3)+tmp
tmp = k(1)*coi(3)
dwdr(3,5) = dwdr(3,5)-tmp
dwdr(5,5) = dwdr(5,5)-tmp
dwdr(6,5) = dwdr(6,5)+tmp
tmp = -k(2)
dwdr(3,6) = dwdr(3,6)-tmp
dwdr(5,6) = dwdr(5,6)-tmp
dwdr(6,6) = dwdr(6,6)+tmp
tmp = dq_M
dwdr(3,9) = dwdr(3,9)-tmp
dwdr(5,9) = dwdr(5,9)-tmp
dwdr(6,9) = dwdr(6,9)+tmp
dq_T = dk_T(1)*fp - dk_T(2)*coi(6)
dwdT(3) = dwdT(3)-dq_T
dwdT(5) = dwdT(5)-dq_T
dwdT(6) = dwdT(6)+dq_T
! reac n. 4: H + HO2 (+M) <=> H2O2 (+M)
fp = (coi(3))*(coi(8))
M=sum(coi(1:9))
call f_k_troe_deriv(1,Tint,Tdiff,M,k,dk_M,dk_T)
dq_M = dk_M(1)*fp - dk_M(2)*coi(7)
row_tb(3) = row_tb(3)-dq_M
row_tb(7) = row_tb(7)+dq_M
row_tb(8) = row_tb(8)-dq_M
tmp = k(1)*coi(8)
dwdr(3,3) = dwdr(3,3)-tmp
dwdr(7,3) = dwdr(7,3)+tmp
dwdr(8,3) = dwdr(8,3)-tmp
tmp = -k(2)
dwdr(3,7) = dwdr(3,7)-tmp
dwdr(7,7) = dwdr(7,7)+tmp
dwdr(8,7) = dwdr(8,7)-tmp
tmp = k(1)*coi(3)
dwdr(3,8) = dwdr(3,8)-tmp
dwdr(7,8) = dwdr(7,8)+tmp
dwdr(8,8) = dwdr(8,8)-tmp
dq_T = dk_T(1)*fp - dk_T(2)*coi(7)
dwdT(3) = dwdT(3)-dq_T
dwdT(7) = dwdT(7)+dq_T
dwdT(8) = dwdT(8)-dq_T
! reac n. 5: HO2 <=> O + OH
bp = (coi(4))*(coi(5))
call f_k_chebyshev_deriv(1,Tint,Tdiff,temp,lnp,k,dk_lnp,dk_T)
tmp = (dk_lnp(1)*coi(8) - dk_lnp(2)*bp)*inv_ctot
row_plog(4) = row_plog(4)+tmp
row_plog(5) = row_plog(5)+tmp
row_plog(8) = row_plog(8)-tmp
tmp = -k(2)*coi(5)
dwdr(4,4) = dwdr(4,4)+tmp
dwdr(5,4) = dwdr(5,4)+tmp
dwdr(8,4) = dwdr(8,4)-tmp
tmp = -k(2)*coi(4)
dwdr(4,5) = dwdr(4,5)+tmp
dwdr(5,5) = dwdr(5,5)+tmp
dwdr(8,5) = dwdr(8,5)-tmp
tmp = k(1)
dwdr(4,8) = dwdr(4,8)+tmp
dwdr(5,8) = dwdr(5,8)+tmp
dwdr(8,8) = dwdr(8,8)-tmp
dq_T = dk_T(1)*coi(8) - dk_T(2)*bp
dwdT(4) = dwdT(4)+dq_T
dwdT(5) = dwdT(5)+dq_T
dwdT(8) = dwdT(8)-dq_T
! reac n. 6: 0.5 H2 + N2 + O2 => 0.5 H2O2 + N2 + 0.5 O2
fv(1) = pow_order(coi(1),0.25d0)
fv(2) = pow_order(coi(2),1.5d0)
fv(3) = pow_order(coi(6),-0.5d0)
fv(4) = coi(9)
fp = fv(1)*fv(2)*fv(3)*fv(4)
call f_k_chebyshev_deriv(2,Tint,Tdiff,temp,lnp,k,dk_lnp,dk_T)
tmp = (dk_lnp(1)*fp)*inv_ctot
row_plog(1) = row_plog(1)-0.5d0*tmp
row_plog(2) = row_plog(2)-0.5d0*tmp
row_plog(7) = row_plog(7)+0.5d0*tmp
tmp = k(1)*dpow_order(coi(1),0.25d0)*fv(2)*fv(3)*fv(4)
dwdr(1,1) = dwdr(1,1)-0.5d0*tmp
dwdr(2,1) = dwdr(2,1)-0.5d0*tmp
dwdr(7,1) = dwdr(7,1)+0.5d0*tmp
tmp = k(1)*dpow_order(coi(2),1.5d0)*fv(1)*fv(3)*fv(4)
dwdr(1,2) = dwdr(1,2)-0.5d0*tmp
dwdr(2,2) = dwdr(2,2)-0.5d0*tmp
dwdr(7,2) = dwdr(7,2)+0.5d0*tmp
tmp = k(1)*((dpow_order(coi(6),-0.5d0))*fv(1)*fv(2)*fv(4))
dwdr(1,6) = dwdr(1,6)-0.5d0*tmp
dwdr(2,6) = dwdr(2,6)-0.5d0*tmp
dwdr(7,6) = dwdr(7,6)+0.5d0*tmp
tmp = k(1)*fv(1)*fv(2)*fv(3)
dwdr(1,9) = dwdr(1,9)-0.5d0*tmp
dwdr(2,9) = dwdr(2,9)-0.5d0*tmp
dwdr(7,9) = dwdr(7,9)+0.5d0*tmp
dq_T = dk_T(1)*fp
dwdT(1) = dwdT(1)-0.5d0*dq_T
dwdT(2) = dwdT(2)-0.5d0*dq_T
dwdT(7) = dwdT(7)+0.5d0*dq_T
! reac n. 7: H2O2 <=> 2 OH
call f_kf_deriv(1,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(1,Tint,Tdiff,kb,dkb_T)
tmp = -kb*2.0d0*coi(5)
dwdr(5,5) = dwdr(5,5)+2.0d0*tmp
dwdr(7,5) = dwdr(7,5)-tmp
tmp = kf
dwdr(5,7) = dwdr(5,7)+2.0d0*tmp
dwdr(7,7) = dwdr(7,7)-tmp
dq_T = dkf_T*coi(7) - dkb_T*coi(5)*coi(5)
dwdT(5) = dwdT(5)+2.0d0*dq_T
dwdT(7) = dwdT(7)-dq_T
! reac n. 8: 2 OH + N2 <=> H2O + O + N2
bp = (coi(4))*(coi(6))
M=coi(9)
call f_k_plog_deriv(1,Tint,Tdiff,temp,lnp,k,dk_lnp,dk_T)
tmp = (dk_lnp(1)*coi(5)*coi(5) - dk_lnp(2)*bp)*inv_ctot*M
kfM = k(1)*M
kbM = k(2)*M
dq_M = k(1)*coi(5)*coi(5) - k(2)*bp
row_plog(4) = row_plog(4)+tmp
row_plog(5) = row_plog(5)-2.0d0*tmp
row_plog(6) = row_plog(6)+tmp
tmp = -kbM*coi(6)
dwdr(4,4) = dwdr(4,4)+tmp
dwdr(5,4) = dwdr(5,4)-2.0d0*tmp
dwdr(6,4) = dwdr(6,4)+tmp
tmp = kfM*2.0d0*coi(5)
dwdr(4,5) = dwdr(4,5)+tmp
dwdr(5,5) = dwdr(5,5)-2.0d0*tmp
dwdr(6,5) = dwdr(6,5)+tmp
tmp = -kbM*coi(4)
dwdr(4,6) = dwdr(4,6)+tmp
dwdr(5,6) = dwdr(5,6)-2.0d0*tmp
dwdr(6,6) = dwdr(6,6)+tmp
tmp = dq_M
dwdr(4,9) = dwdr(4,9)+tmp
dwdr(5,9) = dwdr(5,9)-2.0d0*tmp
dwdr(6,9) = dwdr(6,9)+tmp
dq_T = (dk_T(1)*coi(5)*coi(5) - dk_T(2)*bp)*M
dwdT(4) = dwdT(4)+dq_T
dwdT(5) = dwdT(5)-2.0d0*dq_T
dwdT(6) = dwdT(6)+dq_T
! reac n. 9: H2O2 + H <=> H2O + O + H
bp = (coi(4))*(coi(6))
M=coi(3)
call f_k_plog_deriv(2,Tint,Tdiff,temp,lnp,k,dk_lnp,dk_T)
tmp = (dk_lnp(1)*coi(7) - dk_lnp(2)*bp)*inv_ctot*M
kfM = k(1)*M
kbM = k(2)*M
dq_M = k(1)*coi(7) - k(2)*bp
row_plog(4) = row_plog(4)+tmp
row_plog(6) = row_plog(6)+tmp
row_plog(7) = row_plog(7)-tmp
tmp = dq_M
dwdr(4,3) = dwdr(4,3)+tmp
dwdr(6,3) = dwdr(6,3)+tmp
dwdr(7,3) = dwdr(7,3)-tmp
tmp = -kbM*coi(6)
dwdr(4,4) = dwdr(4,4)+tmp
dwdr(6,4) = dwdr(6,4)+tmp
dwdr(7,4) = dwdr(7,4)-tmp
tmp = -kbM*coi(4)
dwdr(4,6) = dwdr(4,6)+tmp
dwdr(6,6) = dwdr(6,6)+tmp
dwdr(7,6) = dwdr(7,6)-tmp
tmp = kfM
dwdr(4,7) = dwdr(4,7)+tmp
dwdr(6,7) = dwdr(6,7)+tmp
dwdr(7,7) = dwdr(7,7)-tmp
dq_T = (dk_T(1)*coi(7) - dk_T(2)*bp)*M
dwdT(4) = dwdT(4)+dq_T
dwdT(6) = dwdT(6)+dq_T
dwdT(7) = dwdT(7)-dq_T
! reac n. 10: H2 + 0.5 O2 (+M) => H2O (+M)
fv(1) = pow_order(coi(1),0.5d0)
fv(2) = pow_order(coi(2),1.3d0)
fp = fv(1)*fv(2)
M=sum(coi(1:9))
call f_k_lindemann_deriv(1,Tint,Tdiff,M,k,dk_M,dk_T)
dq_M = dk_M(1)*fp
row_tb(1) = row_tb(1)-dq_M
row_tb(2) = row_tb(2)-0.5d0*dq_M
row_tb(6) = row_tb(6)+dq_M
tmp = k(1)*dpow_order(coi(1),0.5d0)*fv(2)
dwdr(1,1) = dwdr(1,1)-tmp
dwdr(2,1) = dwdr(2,1)-0.5d0*tmp
dwdr(6,1) = dwdr(6,1)+tmp
tmp = k(1)*dpow_order(coi(2),1.3d0)*fv(1)
dwdr(1,2) = dwdr(1,2)-tmp
dwdr(2,2) = dwdr(2,2)-0.5d0*tmp
dwdr(6,2) = dwdr(6,2)+tmp
dq_T = dk_T(1)*fp
dwdT(1) = dwdT(1)-dq_T
dwdT(2) = dwdT(2)-0.5d0*dq_T
dwdT(6) = dwdT(6)+dq_T
! reac n. 11: H2 + O (+M) => H2O (+M)
fv(1) = pow_order(coi(1),0.69999999999999996d0)
fv(2) = coi(4)
fv(3) = pow_order(coi(6),0.5d0)
fp = fv(1)*fv(2)*fv(3)
M=sum(coi(1:9))
call f_k_troe_deriv(2,Tint,Tdiff,M,k,dk_M,dk_T)
dq_M = dk_M(1)*fp
row_tb(1) = row_tb(1)-dq_M
row_tb(4) = row_tb(4)-dq_M
row_tb(6) = row_tb(6)+dq_M
tmp = k(1)*dpow_order(coi(1),0.69999999999999996d0)*fv(2)*fv(3)
dwdr(1,1) = dwdr(1,1)-tmp
dwdr(4,1) = dwdr(4,1)-tmp
dwdr(6,1) = dwdr(6,1)+tmp
tmp = k(1)*fv(1)*fv(3)
dwdr(1,4) = dwdr(1,4)-tmp
dwdr(4,4) = dwdr(4,4)-tmp
dwdr(6,4) = dwdr(6,4)+tmp
tmp = k(1)*dpow_order(coi(6),0.5d0)*fv(1)*fv(2)
dwdr(1,6) = dwdr(1,6)-tmp
dwdr(4,6) = dwdr(4,6)-tmp
dwdr(6,6) = dwdr(6,6)+tmp
dq_T = dk_T(1)*fp
dwdT(1) = dwdT(1)-dq_T
dwdT(4) = dwdT(4)-dq_T
dwdT(6) = dwdT(6)+dq_T
! reac n. 12: O + OH (+M) => HO2 (+M)
fv(1) = pow_order(coi(4),1.5d0)
fv(2) = coi(5)
fp = fv(1)*fv(2)
M=sum(coi(1:9))
call f_k_sri_deriv(4,Tint,Tdiff,M,k,dk_M,dk_T)
dq_M = dk_M(1)*fp
row_tb(4) = row_tb(4)-dq_M
row_tb(5) = row_tb(5)-dq_M
row_tb(8) = row_tb(8)+dq_M
tmp = k(1)*dpow_order(coi(4),1.5d0)*fv(2)
dwdr(4,4) = dwdr(4,4)-tmp
dwdr(5,4) = dwdr(5,4)-tmp
dwdr(8,4) = dwdr(8,4)+tmp
tmp = k(1)*fv(1)
dwdr(4,5) = dwdr(4,5)-tmp
dwdr(5,5) = dwdr(5,5)-tmp
dwdr(8,5) = dwdr(8,5)+tmp
dq_T = dk_T(1)*fp
dwdT(4) = dwdT(4)-dq_T
dwdT(5) = dwdT(5)-dq_T
dwdT(8) = dwdT(8)+dq_T
! reac n. 13: H2 + O <=> H + OH
fp = (coi(1))*(coi(4))
bp = (coi(3))*(coi(5))
call f_kf_deriv(2,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(2,Tint,Tdiff,kb,dkb_T)
tmp = kf*coi(4)
dwdr(1,1) = dwdr(1,1)-tmp
dwdr(3,1) = dwdr(3,1)+tmp
dwdr(4,1) = dwdr(4,1)-tmp
dwdr(5,1) = dwdr(5,1)+tmp
tmp = -kb*coi(5)
dwdr(1,3) = dwdr(1,3)-tmp
dwdr(3,3) = dwdr(3,3)+tmp
dwdr(4,3) = dwdr(4,3)-tmp
dwdr(5,3) = dwdr(5,3)+tmp
tmp = kf*coi(1)
dwdr(1,4) = dwdr(1,4)-tmp
dwdr(3,4) = dwdr(3,4)+tmp
dwdr(4,4) = dwdr(4,4)-tmp
dwdr(5,4) = dwdr(5,4)+tmp
tmp = -kb*coi(3)
dwdr(1,5) = dwdr(1,5)-tmp
dwdr(3,5) = dwdr(3,5)+tmp
dwdr(4,5) = dwdr(4,5)-tmp
dwdr(5,5) = dwdr(5,5)+tmp
dq_T = dkf_T*fp - dkb_T*bp
dwdT(1) = dwdT(1)-dq_T
dwdT(3) = dwdT(3)+dq_T
dwdT(4) = dwdT(4)-dq_T
dwdT(5) = dwdT(5)+dq_T
! reac n. 14: H2 + O + M <=> H2O + M
fp = (coi(1))*(coi(4))
M=sum(coi(1:9))+coi(6)*4.0d0
call f_kf_deriv(3,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(3,Tint,Tdiff,kb,dkb_T)
kfM = kf*M
kbM = kb*M
dq_M = kf*fp - kb*coi(6)
row_tb(1) = row_tb(1)-dq_M
row_tb(4) = row_tb(4)-dq_M
row_tb(6) = row_tb(6)+dq_M
tmp = kfM*coi(4)
dwdr(1,1) = dwdr(1,1)-tmp
dwdr(4,1) = dwdr(4,1)-tmp
dwdr(6,1) = dwdr(6,1)+tmp
tmp = kfM*coi(1)
dwdr(1,4) = dwdr(1,4)-tmp
dwdr(4,4) = dwdr(4,4)-tmp
dwdr(6,4) = dwdr(6,4)+tmp
tmp = -kbM+4.0d0*dq_M
dwdr(1,6) = dwdr(1,6)-tmp
dwdr(4,6) = dwdr(4,6)-tmp
dwdr(6,6) = dwdr(6,6)+tmp
dq_T = (dkf_T*fp - dkb_T*coi(6))*M
dwdT(1) = dwdT(1)-dq_T
dwdT(4) = dwdT(4)-dq_T
dwdT(6) = dwdT(6)+dq_T
! reac n. 15: H + O2 <=> O + OH
fp = (coi(2))*(coi(3))
bp = (coi(4))*(coi(5))
call f_kf_deriv(4,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(4,Tint,Tdiff,kb,dkb_T)
tmp = kf*coi(3)
dwdr(2,2) = dwdr(2,2)-tmp
dwdr(3,2) = dwdr(3,2)-tmp
dwdr(4,2) = dwdr(4,2)+tmp
dwdr(5,2) = dwdr(5,2)+tmp
tmp = kf*coi(2)
dwdr(2,3) = dwdr(2,3)-tmp
dwdr(3,3) = dwdr(3,3)-tmp
dwdr(4,3) = dwdr(4,3)+tmp
dwdr(5,3) = dwdr(5,3)+tmp
tmp = -kb*coi(5)
dwdr(2,4) = dwdr(2,4)-tmp
dwdr(3,4) = dwdr(3,4)-tmp
dwdr(4,4) = dwdr(4,4)+tmp
dwdr(5,4) = dwdr(5,4)+tmp
tmp = -kb*coi(4)
dwdr(2,5) = dwdr(2,5)-tmp
dwdr(3,5) = dwdr(3,5)-tmp
dwdr(4,5) = dwdr(4,5)+tmp
dwdr(5,5) = dwdr(5,5)+tmp
dq_T = dkf_T*fp - dkb_T*bp
dwdT(2) = dwdT(2)-dq_T
dwdT(3) = dwdT(3)-dq_T
dwdT(4) = dwdT(4)+dq_T
dwdT(5) = dwdT(5)+dq_T
! Apply uniform third-body / PLOG contributions and molecular-weight scaling
do j = 1, 9
  inv_wm = 1.0d0 / Wm_tab(j)
  do i = 1, 9
    dwdr(i,j) = (dwdr(i,j) + row_tb(i) + row_plog(i))*(Wm_tab(i)*inv_wm)
  enddo
enddo
if (ns > 9) then
  do j = 10, ns
    inv_wm = 1.0d0 / Wm_tab(j)
    do i = 1, 9
      dwdr(i,j) = row_plog(i)*(Wm_tab(i)*inv_wm)
    enddo
  enddo
endif
do i = 1, 9
  dwdT(i) = dwdT(i)*Wm_tab(i)
enddo
end subroutine ytf_rates_mix_jac
end module ytf_rates_mix_mod
