module Gerlinger9_mod
implicit none
contains
subroutine Gerlinger9(roi,temp,omegadot)
use FLINT_Lib_Thermodynamic
use FLINT_Lib_Chemistry_data
use FLINT_Lib_Chemistry_falloff
implicit none
real(8), intent(inout)  :: roi(ns)
real(8), intent(in)  :: temp
real(8), intent(out) :: omegadot(ns) 

real(8) :: coi(ns), Tdiff 
real(8) :: M !< Third body
integer :: is, T_i, Tint(2)
real(8) :: prodf(1:19), prodb(1:19)
real(8) :: k(2) !< Falloff rate coefficients


! Define the whole INTENT(OUT) block first: an INTENT(OUT) dummy is undefined on
! entry, so species after this routine's own slots (allowed by the mechanism
! contract: they are inert) would otherwise receive whatever the caller passed.
omegadot = 0d0

do is = 1, ns 
 coi(is)=roi(is)/Wm_tab(is) ! kmol/m^3
enddo 
T_i = int(temp) 
Tdiff  = temp-T_i 
Tint(1) = T_i 
Tint(2) = T_i + 1 
! reac n. 1: H2 + O2 <=> H + HO2
prodf(1)=f_kf(1,Tint,Tdiff)*(coi(3))*(coi(2))
prodb(1)=f_kb(1,Tint,Tdiff)*(coi(7))*(coi(8))
! reac n. 2: H + O2 <=> O + OH
prodf(2)=f_kf(2,Tint,Tdiff)*(coi(7))*(coi(2))
prodb(2)=f_kb(2,Tint,Tdiff)*(coi(6))*(coi(5))
! reac n. 3: H2 + O <=> H + OH
prodf(3)=f_kf(3,Tint,Tdiff)*(coi(3))*(coi(6))
prodb(3)=f_kb(3,Tint,Tdiff)*(coi(7))*(coi(5))
! reac n. 4: H2 + OH <=> H + H2O
prodf(4)=f_kf(4,Tint,Tdiff)*(coi(3))*(coi(5))
prodb(4)=f_kb(4,Tint,Tdiff)*(coi(7))*(coi(4))
! reac n. 5: 2 OH <=> H2O + O
prodf(5)=f_kf(5,Tint,Tdiff)*(coi(5)*coi(5))
prodb(5)=f_kb(5,Tint,Tdiff)*(coi(4))*(coi(6))
! reac n. 6: H + OH + M <=> H2O + M
M=coi(1)+coi(2)+coi(3)+coi(4)*6+coi(5)+coi(6)+coi(7)+coi(8)+coi(9)
prodf(6)=f_kf(6,Tint,Tdiff)*(coi(7))*(coi(5))*M
prodb(6)=f_kb(6,Tint,Tdiff)*(coi(4))*M
! reac n. 7: 2 H + M <=> H2 + M
M=coi(1)+coi(2)+coi(3)*2+coi(4)*6+coi(5)+coi(6)+coi(7)+coi(8)+coi(9)
prodf(7)=f_kf(7,Tint,Tdiff)*(coi(7)*coi(7))*M
prodb(7)=f_kb(7,Tint,Tdiff)*(coi(3))*M
! reac n. 8: H + O + M <=> OH + M
M=coi(1)+coi(2)+coi(3)+coi(4)*5+coi(5)+coi(6)+coi(7)+coi(8)+coi(9)
prodf(8)=f_kf(8,Tint,Tdiff)*(coi(7))*(coi(6))*M
prodb(8)=f_kb(8,Tint,Tdiff)*(coi(5))*M
! reac n. 9: H + O2 + M <=> HO2 + M
M=coi(1)+coi(2)+coi(3)*2+coi(4)*16+coi(5)+coi(6)+coi(7)+coi(8)+coi(9)
prodf(9)=f_kf(9,Tint,Tdiff)*(coi(7))*(coi(2))*M
prodb(9)=f_kb(9,Tint,Tdiff)*(coi(8))*M
! reac n. 10: H + HO2 <=> 2 OH
prodf(10)=f_kf(10,Tint,Tdiff)*(coi(7))*(coi(8))
prodb(10)=f_kb(10,Tint,Tdiff)*(coi(5)*coi(5))
! reac n. 11: H + HO2 <=> H2O + O
prodf(11)=f_kf(11,Tint,Tdiff)*(coi(7))*(coi(8))
prodb(11)=f_kb(11,Tint,Tdiff)*(coi(4))*(coi(6))
! reac n. 12: HO2 + O <=> O2 + OH
prodf(12)=f_kf(12,Tint,Tdiff)*(coi(8))*(coi(6))
prodb(12)=f_kb(12,Tint,Tdiff)*(coi(2))*(coi(5))
! reac n. 13: HO2 + OH <=> H2O + O2
prodf(13)=f_kf(13,Tint,Tdiff)*(coi(8))*(coi(5))
prodb(13)=f_kb(13,Tint,Tdiff)*(coi(4))*(coi(2))
! reac n. 14: 2 HO2 <=> H2O2 + O2
prodf(14)=f_kf(14,Tint,Tdiff)*(coi(8)*coi(8))
prodb(14)=f_kb(14,Tint,Tdiff)*(coi(9))*(coi(2))
! reac n. 15: H + H2O2 <=> H2 + HO2
prodf(15)=f_kf(15,Tint,Tdiff)*(coi(7))*(coi(9))
prodb(15)=f_kb(15,Tint,Tdiff)*(coi(3))*(coi(8))
! reac n. 16: H2O2 + O <=> HO2 + OH
prodf(16)=f_kf(16,Tint,Tdiff)*(coi(9))*(coi(6))
prodb(16)=f_kb(16,Tint,Tdiff)*(coi(8))*(coi(5))
! reac n. 17: H2O2 + OH <=> H2O + HO2
prodf(17)=f_kf(17,Tint,Tdiff)*(coi(9))*(coi(5))
prodb(17)=f_kb(17,Tint,Tdiff)*(coi(4))*(coi(8))
! reac n. 18: H2O2 + M <=> 2 OH + M
M=coi(1)+coi(2)+coi(3)+coi(4)*15+coi(5)+coi(6)+coi(7)+coi(8)+coi(9)
prodf(18)=f_kf(18,Tint,Tdiff)*(coi(9))*M
prodb(18)=f_kb(18,Tint,Tdiff)*(coi(5)*coi(5))*M
! reac n. 19: 2 O + M <=> O2 + M
M=sum(coi(1:9))
prodf(19)=f_kf(19,Tint,Tdiff)*(coi(6)*coi(6))*M
prodb(19)=f_kb(19,Tint,Tdiff)*(coi(2))*M
! species source terms
omegadot(1)=0.d0
omegadot(2)=Wm_tab(2)*(+(0.0-1.0)*(prodf(1)-prodb(1))+(0.0-1.0)*(prodf(2)-prodb(2))+(0.0-1.0)*(prodf(9)-prodb(9))+(1.0-0.0)*(prodf(12)-prodb(12))+(1.0-0.0)*(prodf(13)-prodb(13))+(1.0-0.0)*(prodf(14)-prodb(14))+(1.0-0.0)*(prodf(19)-prodb(19)))
omegadot(3)=Wm_tab(3)*(+(0.0-1.0)*(prodf(1)-prodb(1))+(0.0-1.0)*(prodf(3)-prodb(3))+(0.0-1.0)*(prodf(4)-prodb(4))+(1.0-0.0)*(prodf(7)-prodb(7))+(1.0-0.0)*(prodf(15)-prodb(15)))
omegadot(4)=Wm_tab(4)*(+(1.0-0.0)*(prodf(4)-prodb(4))+(1.0-0.0)*(prodf(5)-prodb(5))+(1.0-0.0)*(prodf(6)-prodb(6))+(1.0-0.0)*(prodf(11)-prodb(11))+(1.0-0.0)*(prodf(13)-prodb(13))+(1.0-0.0)*(prodf(17)-prodb(17)))
omegadot(5)=Wm_tab(5)*(+(1.0-0.0)*(prodf(2)-prodb(2))+(1.0-0.0)*(prodf(3)-prodb(3))+(0.0-1.0)*(prodf(4)-prodb(4))+(0.0-2.0)*(prodf(5)-prodb(5))+(0.0-1.0)*(prodf(6)-prodb(6))+(1.0-0.0)*(prodf(8)-prodb(8))+(2.0-0.0)*(prodf(10)-prodb(10))+(1.0-0.0)*(prodf(12)-prodb(12))+(0.0-1.0)*(prodf(13)-prodb(13))+(1.0-0.0)*(prodf(16)-prodb(16))+(0.0-1.0)*(prodf(17)-prodb(17))+(2.0-0.0)*(prodf(18)-prodb(18)))
omegadot(6)=Wm_tab(6)*(+(1.0-0.0)*(prodf(2)-prodb(2))+(0.0-1.0)*(prodf(3)-prodb(3))+(1.0-0.0)*(prodf(5)-prodb(5))+(0.0-1.0)*(prodf(8)-prodb(8))+(1.0-0.0)*(prodf(11)-prodb(11))+(0.0-1.0)*(prodf(12)-prodb(12))+(0.0-1.0)*(prodf(16)-prodb(16))+(0.0-2.0)*(prodf(19)-prodb(19)))
omegadot(7)=Wm_tab(7)*(+(1.0-0.0)*(prodf(1)-prodb(1))+(0.0-1.0)*(prodf(2)-prodb(2))+(1.0-0.0)*(prodf(3)-prodb(3))+(1.0-0.0)*(prodf(4)-prodb(4))+(0.0-1.0)*(prodf(6)-prodb(6))+(0.0-2.0)*(prodf(7)-prodb(7))+(0.0-1.0)*(prodf(8)-prodb(8))+(0.0-1.0)*(prodf(9)-prodb(9))+(0.0-1.0)*(prodf(10)-prodb(10))+(0.0-1.0)*(prodf(11)-prodb(11))+(0.0-1.0)*(prodf(15)-prodb(15)))
omegadot(8)=Wm_tab(8)*(+(1.0-0.0)*(prodf(1)-prodb(1))+(1.0-0.0)*(prodf(9)-prodb(9))+(0.0-1.0)*(prodf(10)-prodb(10))+(0.0-1.0)*(prodf(11)-prodb(11))+(0.0-1.0)*(prodf(12)-prodb(12))+(0.0-1.0)*(prodf(13)-prodb(13))+(0.0-2.0)*(prodf(14)-prodb(14))+(1.0-0.0)*(prodf(15)-prodb(15))+(1.0-0.0)*(prodf(16)-prodb(16))+(1.0-0.0)*(prodf(17)-prodb(17)))
omegadot(9)=Wm_tab(9)*(+(1.0-0.0)*(prodf(14)-prodb(14))+(0.0-1.0)*(prodf(15)-prodb(15))+(0.0-1.0)*(prodf(16)-prodb(16))+(0.0-1.0)*(prodf(17)-prodb(17))+(0.0-1.0)*(prodf(18)-prodb(18)))
end subroutine Gerlinger9

! Analytical Jacobian of Gerlinger9, written by utils/yaml2flint.py --jacobian
subroutine Gerlinger9_jac(roi,temp,dwdr,dwdT)
use FLINT_Lib_Thermodynamic
use FLINT_Lib_Chemistry_data
implicit none
real(8), intent(in)  :: roi(ns), temp
real(8), intent(out) :: dwdr(ns,ns)
real(8), intent(out) :: dwdT(ns)

real(8) :: coi(ns), inv_wm
real(8) :: Tdiff
real(8) :: row_tb(1:9)
integer :: is, i, j, T_i, Tint(2)
real(8) :: bp, dkb_T, dkf_T, dq_M, dq_T, fp, kb, kbM, kf, kfM, tmp
real(8) :: M

dwdr = 0.0d0
dwdT = 0.0d0
row_tb = 0.0d0
do is = 1, ns
  coi(is) = roi(is)/Wm_tab(is)
enddo
T_i = int(temp)
Tdiff = temp - T_i
Tint(1) = T_i
Tint(2) = T_i + 1
! reac n. 1: H2 + O2 <=> H + HO2
fp = (coi(2))*(coi(3))
bp = (coi(7))*(coi(8))
call f_kf_deriv(1,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(1,Tint,Tdiff,kb,dkb_T)
tmp = kf*coi(3)
dwdr(2,2) = dwdr(2,2)-tmp
dwdr(3,2) = dwdr(3,2)-tmp
dwdr(7,2) = dwdr(7,2)+tmp
dwdr(8,2) = dwdr(8,2)+tmp
tmp = kf*coi(2)
dwdr(2,3) = dwdr(2,3)-tmp
dwdr(3,3) = dwdr(3,3)-tmp
dwdr(7,3) = dwdr(7,3)+tmp
dwdr(8,3) = dwdr(8,3)+tmp
tmp = -kb*coi(8)
dwdr(2,7) = dwdr(2,7)-tmp
dwdr(3,7) = dwdr(3,7)-tmp
dwdr(7,7) = dwdr(7,7)+tmp
dwdr(8,7) = dwdr(8,7)+tmp
tmp = -kb*coi(7)
dwdr(2,8) = dwdr(2,8)-tmp
dwdr(3,8) = dwdr(3,8)-tmp
dwdr(7,8) = dwdr(7,8)+tmp
dwdr(8,8) = dwdr(8,8)+tmp
dq_T = dkf_T*fp - dkb_T*bp
dwdT(2) = dwdT(2)-dq_T
dwdT(3) = dwdT(3)-dq_T
dwdT(7) = dwdT(7)+dq_T
dwdT(8) = dwdT(8)+dq_T
! reac n. 2: H + O2 <=> O + OH
fp = (coi(2))*(coi(7))
bp = (coi(5))*(coi(6))
call f_kf_deriv(2,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(2,Tint,Tdiff,kb,dkb_T)
tmp = kf*coi(7)
dwdr(2,2) = dwdr(2,2)-tmp
dwdr(5,2) = dwdr(5,2)+tmp
dwdr(6,2) = dwdr(6,2)+tmp
dwdr(7,2) = dwdr(7,2)-tmp
tmp = -kb*coi(6)
dwdr(2,5) = dwdr(2,5)-tmp
dwdr(5,5) = dwdr(5,5)+tmp
dwdr(6,5) = dwdr(6,5)+tmp
dwdr(7,5) = dwdr(7,5)-tmp
tmp = -kb*coi(5)
dwdr(2,6) = dwdr(2,6)-tmp
dwdr(5,6) = dwdr(5,6)+tmp
dwdr(6,6) = dwdr(6,6)+tmp
dwdr(7,6) = dwdr(7,6)-tmp
tmp = kf*coi(2)
dwdr(2,7) = dwdr(2,7)-tmp
dwdr(5,7) = dwdr(5,7)+tmp
dwdr(6,7) = dwdr(6,7)+tmp
dwdr(7,7) = dwdr(7,7)-tmp
dq_T = dkf_T*fp - dkb_T*bp
dwdT(2) = dwdT(2)-dq_T
dwdT(5) = dwdT(5)+dq_T
dwdT(6) = dwdT(6)+dq_T
dwdT(7) = dwdT(7)-dq_T
! reac n. 3: H2 + O <=> H + OH
fp = (coi(3))*(coi(6))
bp = (coi(5))*(coi(7))
call f_kf_deriv(3,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(3,Tint,Tdiff,kb,dkb_T)
tmp = kf*coi(6)
dwdr(3,3) = dwdr(3,3)-tmp
dwdr(5,3) = dwdr(5,3)+tmp
dwdr(6,3) = dwdr(6,3)-tmp
dwdr(7,3) = dwdr(7,3)+tmp
tmp = -kb*coi(7)
dwdr(3,5) = dwdr(3,5)-tmp
dwdr(5,5) = dwdr(5,5)+tmp
dwdr(6,5) = dwdr(6,5)-tmp
dwdr(7,5) = dwdr(7,5)+tmp
tmp = kf*coi(3)
dwdr(3,6) = dwdr(3,6)-tmp
dwdr(5,6) = dwdr(5,6)+tmp
dwdr(6,6) = dwdr(6,6)-tmp
dwdr(7,6) = dwdr(7,6)+tmp
tmp = -kb*coi(5)
dwdr(3,7) = dwdr(3,7)-tmp
dwdr(5,7) = dwdr(5,7)+tmp
dwdr(6,7) = dwdr(6,7)-tmp
dwdr(7,7) = dwdr(7,7)+tmp
dq_T = dkf_T*fp - dkb_T*bp
dwdT(3) = dwdT(3)-dq_T
dwdT(5) = dwdT(5)+dq_T
dwdT(6) = dwdT(6)-dq_T
dwdT(7) = dwdT(7)+dq_T
! reac n. 4: H2 + OH <=> H + H2O
fp = (coi(3))*(coi(5))
bp = (coi(4))*(coi(7))
call f_kf_deriv(4,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(4,Tint,Tdiff,kb,dkb_T)
tmp = kf*coi(5)
dwdr(3,3) = dwdr(3,3)-tmp
dwdr(4,3) = dwdr(4,3)+tmp
dwdr(5,3) = dwdr(5,3)-tmp
dwdr(7,3) = dwdr(7,3)+tmp
tmp = -kb*coi(7)
dwdr(3,4) = dwdr(3,4)-tmp
dwdr(4,4) = dwdr(4,4)+tmp
dwdr(5,4) = dwdr(5,4)-tmp
dwdr(7,4) = dwdr(7,4)+tmp
tmp = kf*coi(3)
dwdr(3,5) = dwdr(3,5)-tmp
dwdr(4,5) = dwdr(4,5)+tmp
dwdr(5,5) = dwdr(5,5)-tmp
dwdr(7,5) = dwdr(7,5)+tmp
tmp = -kb*coi(4)
dwdr(3,7) = dwdr(3,7)-tmp
dwdr(4,7) = dwdr(4,7)+tmp
dwdr(5,7) = dwdr(5,7)-tmp
dwdr(7,7) = dwdr(7,7)+tmp
dq_T = dkf_T*fp - dkb_T*bp
dwdT(3) = dwdT(3)-dq_T
dwdT(4) = dwdT(4)+dq_T
dwdT(5) = dwdT(5)-dq_T
dwdT(7) = dwdT(7)+dq_T
! reac n. 5: 2 OH <=> H2O + O
bp = (coi(4))*(coi(6))
call f_kf_deriv(5,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(5,Tint,Tdiff,kb,dkb_T)
tmp = -kb*coi(6)
dwdr(4,4) = dwdr(4,4)+tmp
dwdr(5,4) = dwdr(5,4)-2.0d0*tmp
dwdr(6,4) = dwdr(6,4)+tmp
tmp = kf*2.0d0*coi(5)
dwdr(4,5) = dwdr(4,5)+tmp
dwdr(5,5) = dwdr(5,5)-2.0d0*tmp
dwdr(6,5) = dwdr(6,5)+tmp
tmp = -kb*coi(4)
dwdr(4,6) = dwdr(4,6)+tmp
dwdr(5,6) = dwdr(5,6)-2.0d0*tmp
dwdr(6,6) = dwdr(6,6)+tmp
dq_T = dkf_T*coi(5)*coi(5) - dkb_T*bp
dwdT(4) = dwdT(4)+dq_T
dwdT(5) = dwdT(5)-2.0d0*dq_T
dwdT(6) = dwdT(6)+dq_T
! reac n. 6: H + OH + M <=> H2O + M
fp = (coi(5))*(coi(7))
M=sum(coi(1:9))+coi(4)*5.0d0
call f_kf_deriv(6,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(6,Tint,Tdiff,kb,dkb_T)
kfM = kf*M
kbM = kb*M
dq_M = kf*fp - kb*coi(4)
row_tb(4) = row_tb(4)+dq_M
row_tb(5) = row_tb(5)-dq_M
row_tb(7) = row_tb(7)-dq_M
tmp = -kbM+5.0d0*dq_M
dwdr(4,4) = dwdr(4,4)+tmp
dwdr(5,4) = dwdr(5,4)-tmp
dwdr(7,4) = dwdr(7,4)-tmp
tmp = kfM*coi(7)
dwdr(4,5) = dwdr(4,5)+tmp
dwdr(5,5) = dwdr(5,5)-tmp
dwdr(7,5) = dwdr(7,5)-tmp
tmp = kfM*coi(5)
dwdr(4,7) = dwdr(4,7)+tmp
dwdr(5,7) = dwdr(5,7)-tmp
dwdr(7,7) = dwdr(7,7)-tmp
dq_T = (dkf_T*fp - dkb_T*coi(4))*M
dwdT(4) = dwdT(4)+dq_T
dwdT(5) = dwdT(5)-dq_T
dwdT(7) = dwdT(7)-dq_T
! reac n. 7: 2 H + M <=> H2 + M
M=sum(coi(1:9))+coi(3)+coi(4)*5.0d0
call f_kf_deriv(7,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(7,Tint,Tdiff,kb,dkb_T)
kfM = kf*M
kbM = kb*M
dq_M = kf*coi(7)*coi(7) - kb*coi(3)
row_tb(3) = row_tb(3)+dq_M
row_tb(7) = row_tb(7)-2.0d0*dq_M
tmp = -kbM+dq_M
dwdr(3,3) = dwdr(3,3)+tmp
dwdr(7,3) = dwdr(7,3)-2.0d0*tmp
tmp = 5.0d0*dq_M
dwdr(3,4) = dwdr(3,4)+tmp
dwdr(7,4) = dwdr(7,4)-2.0d0*tmp
tmp = kfM*2.0d0*coi(7)
dwdr(3,7) = dwdr(3,7)+tmp
dwdr(7,7) = dwdr(7,7)-2.0d0*tmp
dq_T = (dkf_T*coi(7)*coi(7) - dkb_T*coi(3))*M
dwdT(3) = dwdT(3)+dq_T
dwdT(7) = dwdT(7)-2.0d0*dq_T
! reac n. 8: H + O + M <=> OH + M
fp = (coi(6))*(coi(7))
M=sum(coi(1:9))+coi(4)*4.0d0
call f_kf_deriv(8,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(8,Tint,Tdiff,kb,dkb_T)
kfM = kf*M
kbM = kb*M
dq_M = kf*fp - kb*coi(5)
row_tb(5) = row_tb(5)+dq_M
row_tb(6) = row_tb(6)-dq_M
row_tb(7) = row_tb(7)-dq_M
tmp = 4.0d0*dq_M
dwdr(5,4) = dwdr(5,4)+tmp
dwdr(6,4) = dwdr(6,4)-tmp
dwdr(7,4) = dwdr(7,4)-tmp
tmp = -kbM
dwdr(5,5) = dwdr(5,5)+tmp
dwdr(6,5) = dwdr(6,5)-tmp
dwdr(7,5) = dwdr(7,5)-tmp
tmp = kfM*coi(7)
dwdr(5,6) = dwdr(5,6)+tmp
dwdr(6,6) = dwdr(6,6)-tmp
dwdr(7,6) = dwdr(7,6)-tmp
tmp = kfM*coi(6)
dwdr(5,7) = dwdr(5,7)+tmp
dwdr(6,7) = dwdr(6,7)-tmp
dwdr(7,7) = dwdr(7,7)-tmp
dq_T = (dkf_T*fp - dkb_T*coi(5))*M
dwdT(5) = dwdT(5)+dq_T
dwdT(6) = dwdT(6)-dq_T
dwdT(7) = dwdT(7)-dq_T
! reac n. 9: H + O2 + M <=> HO2 + M
fp = (coi(2))*(coi(7))
M=sum(coi(1:9))+coi(3)+coi(4)*15.0d0
call f_kf_deriv(9,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(9,Tint,Tdiff,kb,dkb_T)
kfM = kf*M
kbM = kb*M
dq_M = kf*fp - kb*coi(8)
row_tb(2) = row_tb(2)-dq_M
row_tb(7) = row_tb(7)-dq_M
row_tb(8) = row_tb(8)+dq_M
tmp = kfM*coi(7)
dwdr(2,2) = dwdr(2,2)-tmp
dwdr(7,2) = dwdr(7,2)-tmp
dwdr(8,2) = dwdr(8,2)+tmp
tmp = dq_M
dwdr(2,3) = dwdr(2,3)-tmp
dwdr(7,3) = dwdr(7,3)-tmp
dwdr(8,3) = dwdr(8,3)+tmp
tmp = 15.0d0*dq_M
dwdr(2,4) = dwdr(2,4)-tmp
dwdr(7,4) = dwdr(7,4)-tmp
dwdr(8,4) = dwdr(8,4)+tmp
tmp = kfM*coi(2)
dwdr(2,7) = dwdr(2,7)-tmp
dwdr(7,7) = dwdr(7,7)-tmp
dwdr(8,7) = dwdr(8,7)+tmp
tmp = -kbM
dwdr(2,8) = dwdr(2,8)-tmp
dwdr(7,8) = dwdr(7,8)-tmp
dwdr(8,8) = dwdr(8,8)+tmp
dq_T = (dkf_T*fp - dkb_T*coi(8))*M
dwdT(2) = dwdT(2)-dq_T
dwdT(7) = dwdT(7)-dq_T
dwdT(8) = dwdT(8)+dq_T
! reac n. 10: H + HO2 <=> 2 OH
fp = (coi(7))*(coi(8))
call f_kf_deriv(10,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(10,Tint,Tdiff,kb,dkb_T)
tmp = -kb*2.0d0*coi(5)
dwdr(5,5) = dwdr(5,5)+2.0d0*tmp
dwdr(7,5) = dwdr(7,5)-tmp
dwdr(8,5) = dwdr(8,5)-tmp
tmp = kf*coi(8)
dwdr(5,7) = dwdr(5,7)+2.0d0*tmp
dwdr(7,7) = dwdr(7,7)-tmp
dwdr(8,7) = dwdr(8,7)-tmp
tmp = kf*coi(7)
dwdr(5,8) = dwdr(5,8)+2.0d0*tmp
dwdr(7,8) = dwdr(7,8)-tmp
dwdr(8,8) = dwdr(8,8)-tmp
dq_T = dkf_T*fp - dkb_T*coi(5)*coi(5)
dwdT(5) = dwdT(5)+2.0d0*dq_T
dwdT(7) = dwdT(7)-dq_T
dwdT(8) = dwdT(8)-dq_T
! reac n. 11: H + HO2 <=> H2O + O
fp = (coi(7))*(coi(8))
bp = (coi(4))*(coi(6))
call f_kf_deriv(11,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(11,Tint,Tdiff,kb,dkb_T)
tmp = -kb*coi(6)
dwdr(4,4) = dwdr(4,4)+tmp
dwdr(6,4) = dwdr(6,4)+tmp
dwdr(7,4) = dwdr(7,4)-tmp
dwdr(8,4) = dwdr(8,4)-tmp
tmp = -kb*coi(4)
dwdr(4,6) = dwdr(4,6)+tmp
dwdr(6,6) = dwdr(6,6)+tmp
dwdr(7,6) = dwdr(7,6)-tmp
dwdr(8,6) = dwdr(8,6)-tmp
tmp = kf*coi(8)
dwdr(4,7) = dwdr(4,7)+tmp
dwdr(6,7) = dwdr(6,7)+tmp
dwdr(7,7) = dwdr(7,7)-tmp
dwdr(8,7) = dwdr(8,7)-tmp
tmp = kf*coi(7)
dwdr(4,8) = dwdr(4,8)+tmp
dwdr(6,8) = dwdr(6,8)+tmp
dwdr(7,8) = dwdr(7,8)-tmp
dwdr(8,8) = dwdr(8,8)-tmp
dq_T = dkf_T*fp - dkb_T*bp
dwdT(4) = dwdT(4)+dq_T
dwdT(6) = dwdT(6)+dq_T
dwdT(7) = dwdT(7)-dq_T
dwdT(8) = dwdT(8)-dq_T
! reac n. 12: HO2 + O <=> O2 + OH
fp = (coi(6))*(coi(8))
bp = (coi(2))*(coi(5))
call f_kf_deriv(12,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(12,Tint,Tdiff,kb,dkb_T)
tmp = -kb*coi(5)
dwdr(2,2) = dwdr(2,2)+tmp
dwdr(5,2) = dwdr(5,2)+tmp
dwdr(6,2) = dwdr(6,2)-tmp
dwdr(8,2) = dwdr(8,2)-tmp
tmp = -kb*coi(2)
dwdr(2,5) = dwdr(2,5)+tmp
dwdr(5,5) = dwdr(5,5)+tmp
dwdr(6,5) = dwdr(6,5)-tmp
dwdr(8,5) = dwdr(8,5)-tmp
tmp = kf*coi(8)
dwdr(2,6) = dwdr(2,6)+tmp
dwdr(5,6) = dwdr(5,6)+tmp
dwdr(6,6) = dwdr(6,6)-tmp
dwdr(8,6) = dwdr(8,6)-tmp
tmp = kf*coi(6)
dwdr(2,8) = dwdr(2,8)+tmp
dwdr(5,8) = dwdr(5,8)+tmp
dwdr(6,8) = dwdr(6,8)-tmp
dwdr(8,8) = dwdr(8,8)-tmp
dq_T = dkf_T*fp - dkb_T*bp
dwdT(2) = dwdT(2)+dq_T
dwdT(5) = dwdT(5)+dq_T
dwdT(6) = dwdT(6)-dq_T
dwdT(8) = dwdT(8)-dq_T
! reac n. 13: HO2 + OH <=> H2O + O2
fp = (coi(5))*(coi(8))
bp = (coi(2))*(coi(4))
call f_kf_deriv(13,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(13,Tint,Tdiff,kb,dkb_T)
tmp = -kb*coi(4)
dwdr(2,2) = dwdr(2,2)+tmp
dwdr(4,2) = dwdr(4,2)+tmp
dwdr(5,2) = dwdr(5,2)-tmp
dwdr(8,2) = dwdr(8,2)-tmp
tmp = -kb*coi(2)
dwdr(2,4) = dwdr(2,4)+tmp
dwdr(4,4) = dwdr(4,4)+tmp
dwdr(5,4) = dwdr(5,4)-tmp
dwdr(8,4) = dwdr(8,4)-tmp
tmp = kf*coi(8)
dwdr(2,5) = dwdr(2,5)+tmp
dwdr(4,5) = dwdr(4,5)+tmp
dwdr(5,5) = dwdr(5,5)-tmp
dwdr(8,5) = dwdr(8,5)-tmp
tmp = kf*coi(5)
dwdr(2,8) = dwdr(2,8)+tmp
dwdr(4,8) = dwdr(4,8)+tmp
dwdr(5,8) = dwdr(5,8)-tmp
dwdr(8,8) = dwdr(8,8)-tmp
dq_T = dkf_T*fp - dkb_T*bp
dwdT(2) = dwdT(2)+dq_T
dwdT(4) = dwdT(4)+dq_T
dwdT(5) = dwdT(5)-dq_T
dwdT(8) = dwdT(8)-dq_T
! reac n. 14: 2 HO2 <=> H2O2 + O2
bp = (coi(2))*(coi(9))
call f_kf_deriv(14,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(14,Tint,Tdiff,kb,dkb_T)
tmp = -kb*coi(9)
dwdr(2,2) = dwdr(2,2)+tmp
dwdr(8,2) = dwdr(8,2)-2.0d0*tmp
dwdr(9,2) = dwdr(9,2)+tmp
tmp = kf*2.0d0*coi(8)
dwdr(2,8) = dwdr(2,8)+tmp
dwdr(8,8) = dwdr(8,8)-2.0d0*tmp
dwdr(9,8) = dwdr(9,8)+tmp
tmp = -kb*coi(2)
dwdr(2,9) = dwdr(2,9)+tmp
dwdr(8,9) = dwdr(8,9)-2.0d0*tmp
dwdr(9,9) = dwdr(9,9)+tmp
dq_T = dkf_T*coi(8)*coi(8) - dkb_T*bp
dwdT(2) = dwdT(2)+dq_T
dwdT(8) = dwdT(8)-2.0d0*dq_T
dwdT(9) = dwdT(9)+dq_T
! reac n. 15: H + H2O2 <=> H2 + HO2
fp = (coi(7))*(coi(9))
bp = (coi(3))*(coi(8))
call f_kf_deriv(15,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(15,Tint,Tdiff,kb,dkb_T)
tmp = -kb*coi(8)
dwdr(3,3) = dwdr(3,3)+tmp
dwdr(7,3) = dwdr(7,3)-tmp
dwdr(8,3) = dwdr(8,3)+tmp
dwdr(9,3) = dwdr(9,3)-tmp
tmp = kf*coi(9)
dwdr(3,7) = dwdr(3,7)+tmp
dwdr(7,7) = dwdr(7,7)-tmp
dwdr(8,7) = dwdr(8,7)+tmp
dwdr(9,7) = dwdr(9,7)-tmp
tmp = -kb*coi(3)
dwdr(3,8) = dwdr(3,8)+tmp
dwdr(7,8) = dwdr(7,8)-tmp
dwdr(8,8) = dwdr(8,8)+tmp
dwdr(9,8) = dwdr(9,8)-tmp
tmp = kf*coi(7)
dwdr(3,9) = dwdr(3,9)+tmp
dwdr(7,9) = dwdr(7,9)-tmp
dwdr(8,9) = dwdr(8,9)+tmp
dwdr(9,9) = dwdr(9,9)-tmp
dq_T = dkf_T*fp - dkb_T*bp
dwdT(3) = dwdT(3)+dq_T
dwdT(7) = dwdT(7)-dq_T
dwdT(8) = dwdT(8)+dq_T
dwdT(9) = dwdT(9)-dq_T
! reac n. 16: H2O2 + O <=> HO2 + OH
fp = (coi(6))*(coi(9))
bp = (coi(5))*(coi(8))
call f_kf_deriv(16,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(16,Tint,Tdiff,kb,dkb_T)
tmp = -kb*coi(8)
dwdr(5,5) = dwdr(5,5)+tmp
dwdr(6,5) = dwdr(6,5)-tmp
dwdr(8,5) = dwdr(8,5)+tmp
dwdr(9,5) = dwdr(9,5)-tmp
tmp = kf*coi(9)
dwdr(5,6) = dwdr(5,6)+tmp
dwdr(6,6) = dwdr(6,6)-tmp
dwdr(8,6) = dwdr(8,6)+tmp
dwdr(9,6) = dwdr(9,6)-tmp
tmp = -kb*coi(5)
dwdr(5,8) = dwdr(5,8)+tmp
dwdr(6,8) = dwdr(6,8)-tmp
dwdr(8,8) = dwdr(8,8)+tmp
dwdr(9,8) = dwdr(9,8)-tmp
tmp = kf*coi(6)
dwdr(5,9) = dwdr(5,9)+tmp
dwdr(6,9) = dwdr(6,9)-tmp
dwdr(8,9) = dwdr(8,9)+tmp
dwdr(9,9) = dwdr(9,9)-tmp
dq_T = dkf_T*fp - dkb_T*bp
dwdT(5) = dwdT(5)+dq_T
dwdT(6) = dwdT(6)-dq_T
dwdT(8) = dwdT(8)+dq_T
dwdT(9) = dwdT(9)-dq_T
! reac n. 17: H2O2 + OH <=> H2O + HO2
fp = (coi(5))*(coi(9))
bp = (coi(4))*(coi(8))
call f_kf_deriv(17,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(17,Tint,Tdiff,kb,dkb_T)
tmp = -kb*coi(8)
dwdr(4,4) = dwdr(4,4)+tmp
dwdr(5,4) = dwdr(5,4)-tmp
dwdr(8,4) = dwdr(8,4)+tmp
dwdr(9,4) = dwdr(9,4)-tmp
tmp = kf*coi(9)
dwdr(4,5) = dwdr(4,5)+tmp
dwdr(5,5) = dwdr(5,5)-tmp
dwdr(8,5) = dwdr(8,5)+tmp
dwdr(9,5) = dwdr(9,5)-tmp
tmp = -kb*coi(4)
dwdr(4,8) = dwdr(4,8)+tmp
dwdr(5,8) = dwdr(5,8)-tmp
dwdr(8,8) = dwdr(8,8)+tmp
dwdr(9,8) = dwdr(9,8)-tmp
tmp = kf*coi(5)
dwdr(4,9) = dwdr(4,9)+tmp
dwdr(5,9) = dwdr(5,9)-tmp
dwdr(8,9) = dwdr(8,9)+tmp
dwdr(9,9) = dwdr(9,9)-tmp
dq_T = dkf_T*fp - dkb_T*bp
dwdT(4) = dwdT(4)+dq_T
dwdT(5) = dwdT(5)-dq_T
dwdT(8) = dwdT(8)+dq_T
dwdT(9) = dwdT(9)-dq_T
! reac n. 18: H2O2 + M <=> 2 OH + M
M=sum(coi(1:9))+coi(4)*14.0d0
call f_kf_deriv(18,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(18,Tint,Tdiff,kb,dkb_T)
kfM = kf*M
kbM = kb*M
dq_M = kf*coi(9) - kb*coi(5)*coi(5)
row_tb(5) = row_tb(5)+2.0d0*dq_M
row_tb(9) = row_tb(9)-dq_M
tmp = 14.0d0*dq_M
dwdr(5,4) = dwdr(5,4)+2.0d0*tmp
dwdr(9,4) = dwdr(9,4)-tmp
tmp = -kbM*2.0d0*coi(5)
dwdr(5,5) = dwdr(5,5)+2.0d0*tmp
dwdr(9,5) = dwdr(9,5)-tmp
tmp = kfM
dwdr(5,9) = dwdr(5,9)+2.0d0*tmp
dwdr(9,9) = dwdr(9,9)-tmp
dq_T = (dkf_T*coi(9) - dkb_T*coi(5)*coi(5))*M
dwdT(5) = dwdT(5)+2.0d0*dq_T
dwdT(9) = dwdT(9)-dq_T
! reac n. 19: 2 O + M <=> O2 + M
M=sum(coi(1:9))
call f_kf_deriv(19,Tint,Tdiff,kf,dkf_T)
call f_kb_deriv(19,Tint,Tdiff,kb,dkb_T)
kfM = kf*M
kbM = kb*M
dq_M = kf*coi(6)*coi(6) - kb*coi(2)
row_tb(2) = row_tb(2)+dq_M
row_tb(6) = row_tb(6)-2.0d0*dq_M
tmp = -kbM
dwdr(2,2) = dwdr(2,2)+tmp
dwdr(6,2) = dwdr(6,2)-2.0d0*tmp
tmp = kfM*2.0d0*coi(6)
dwdr(2,6) = dwdr(2,6)+tmp
dwdr(6,6) = dwdr(6,6)-2.0d0*tmp
dq_T = (dkf_T*coi(6)*coi(6) - dkb_T*coi(2))*M
dwdT(2) = dwdT(2)+dq_T
dwdT(6) = dwdT(6)-2.0d0*dq_T
! Apply uniform third-body / PLOG contributions and molecular-weight scaling
do j = 1, 9
  inv_wm = 1.0d0 / Wm_tab(j)
  do i = 1, 9
    dwdr(i,j) = (dwdr(i,j) + row_tb(i))*(Wm_tab(i)*inv_wm)
  enddo
enddo
do i = 1, 9
  dwdT(i) = dwdT(i)*Wm_tab(i)
enddo
end subroutine Gerlinger9_jac
end module Gerlinger9_mod
