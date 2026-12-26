# -*- coding: utf-8 -*-
"""
Created on Sun Mar 15 05:34:14 2020

@author: vchandra
"""
import numpy
import matplotlib.pyplot as plt
import math
from copy import copy, deepcopy

# define variables for fluid phase
#L_tube = 0.5          #Length of reactor
L_tube = 0.052
vel = 0.4
rho_f = 1.0
Cp_f = 1500.0
dia_tube = 0.012
porosity = 0.60
visc_f = 4e-6
D1_f = 5.584e-7
D2_f = 1.085e-6
k_f = 0.16
T_wall = 500.0
sup_area = 333.333
c1_in = 2.5
c2_in = 5.0
T_in = 490.0
c1_0 = c1_in
c2_0 = c2_in
T_0 = T_in
catalyst_den = 2500.0

# define the solid phase variables
r_part = 1.5e-3
T_s_init = T_in
c1_s_init = c1_in
c2_s_init = c2_in
D1_s = D1_f*0.333
D2_s = D2_f*0.333
k_s = 1.7
gas_const = 8.3145
H_CO = 0.19615
H_H2 = 0.26992
H = 152000.0

grid = 30.0
delta_r = r_part/grid
delta_t = 0.0005
delta_x = 0.001

#Empirical Values
Re = (vel*2.0*r_part)/(visc_f)
Sc1 = visc_f/(rho_f*D1_f)
Sc2 = visc_f/(rho_f*D2_f)
Pr = (Cp_f*visc_f)/k_f
Sh1 = (7.0 - 10.0*(1.0-porosity) + 5.0*(1.0-porosity)*(1.0-porosity))*(1.0 + 0.7*(Re**0.2)*(Sc1**0.333)) + (1.33 - 2.4*(1.0-porosity) + 1.2*((1.0-porosity)**2.0))*(Re**0.7)*(Sc1**0.333)
Sh2 = (7.0 - 10.0*(1.0-porosity) + 5.0*(1.0-porosity)*(1.0-porosity))*(1.0 + 0.7*(Re**0.2)*(Sc2**0.333)) + (1.33 - 2.4*(1.0-porosity) + 1.2*((1.0-porosity)**2.0))*(Re**0.7)*(Sc2**0.333)
Nu = (7.0 - 10.0*(1.0-porosity) + 5.0*(1.0-porosity)*(1.0-porosity))*(1.0 + 0.7*(Re**0.2)*(Pr**0.333)) + (1.33 - 2.4*(1.0-porosity) + 1.2*((1.0-porosity)**2.0))*(Re**0.7)*(Pr**0.333)
Nu_wall = 0.0
if Re<40.0:
    Nu_wall = 0.6*(Re**0.5)
else:
    Nu_wall = 0.2*(Re**0.8)
wall_htc = (Nu_wall*k_f)/(2.0*r_part) + 0.025
D_ax1 = 0.73*D1_f + (0.5*vel*2.0*r_part)/(1.0+((9.7*D1_f)/(vel*2.0*r_part)))
D_ax2 = 0.73*D2_f + (0.5*vel*2.0*r_part)/(1.0+((9.7*D2_f)/(vel*2.0*r_part)))
therm_diff = k_f/(rho_f*Cp_f)
heat_ax = 0.73*therm_diff + (0.5*vel*2.0*r_part)/(1.0+((9.7*therm_diff)/(vel*2.0*r_part)))
#T_ax = heat_ax*rho_f*Cp_f
T_ax = heat_ax
K_m1 = (Sh1*D1_f)/(2.0*r_part)
K_m2 = (Sh2*D2_f)/(2.0*r_part)
h_f = (Nu*k_f)/(2.0*r_part)
Biot_mass1 = (K_m1*2.0*r_part)/D1_s
Biot_mass2 = (K_m2*2.0*r_part)/D2_s
Biot_heat = (h_f*2.0*r_part)/k_s

# compute auxiliary variables
overall_htc = (wall_htc*sup_area*delta_t)/(rho_f*Cp_f)
N = int(L_tube / delta_x)       #Number of cells in the fluid phase
beta_c1 = (D_ax1 * delta_t) / (delta_x**2)
beta_c2 = (D_ax2 * delta_t) / (delta_x**2)
beta_T = (T_ax * delta_t) / (delta_x**2)
alpha = (vel * delta_t)/(delta_x)
M = int(r_part / delta_r)       #Number of cells in the solid phase
beta_cs1 = (D1_s * delta_t) / delta_r**2
beta_cs2 = (D2_s * delta_t) / delta_r**2
gamma_Ts = (k_s * delta_t) / delta_r**2
Bi_m1 = (K_m1 * delta_r)/D1_s
Bi_m2 = (K_m2 * delta_r)/D2_s
Bi_T = (h_f * delta_r)/k_s
mu1 = (porosity*K_m1)*(3.0/r_part)
mu2 = (porosity*K_m2)*(3.0/r_part)

# construct arrays
L = numpy.linspace(delta_x / 2, L_tube - delta_x / 2, num=N)
ae_c1 = numpy.zeros([N,])
aw_c1 = numpy.zeros([N,])
ap_c1 = numpy.zeros([N,])
ae_c2 = numpy.zeros([N,])
aw_c2 = numpy.zeros([N,])
ap_c2 = numpy.zeros([N,])
ae_T = numpy.zeros([N,])
aw_T = numpy.zeros([N,])
ap_T = numpy.zeros([N,])
A = numpy.zeros([N,N])
B = numpy.zeros([N,N])
X = numpy.zeros([N,N])

r = numpy.linspace(delta_r / 2, r_part - delta_r / 2, num=M)
cs_ae1 = numpy.zeros([M,])
cs_aw1 = numpy.zeros([M,])
cs_ap1 = numpy.zeros([M,])
cs_ae2 = numpy.zeros([M,])
cs_aw2 = numpy.zeros([M,])
cs_ap2 = numpy.zeros([M,])
Ts_ae = numpy.zeros([M,])
Ts_aw = numpy.zeros([M,])
Ts_ap = numpy.zeros([M,])
C = numpy.zeros([M,M])
D = numpy.zeros([M,M])
Y = numpy.zeros([M,M])
S_c1 = beta_cs1 * Bi_m1 * (r_part**2 / r[M-1]**2)
S_c2 = beta_cs2 * Bi_m2 * (r_part**2 / r[M-1]**2)
S_T = gamma_Ts * Bi_T * (r_part**2 / r[M-1]**2)

# Filling the matrices
for i in range(0,N):
    if i > 0:
        aw_c1[i] = beta_c1 + alpha    # west side concentration
        aw_c2[i] = beta_c2 + alpha
        aw_T[i] = beta_T + alpha    # west side temperature
    if i < N-1:
         ae_c1[i] = beta_c1    # east side concentration
         ae_c2[i] = beta_c2
         ae_T[i] = beta_T    # east side temperature
    if i > 0 and i < N-1:
        ap_c1[i] = 1 + aw_c1[i] + ae_c1[i]       # center concentration
        ap_c2[i] = 1 + aw_c2[i] + ae_c2[i]
        ap_T[i] = 1 + aw_T[i] + ae_T[i] + overall_htc      # center temperature

for i in range(0,M):
    if i > 0:
        cs_aw1[i] = beta_cs1 * (0.5*(r[i-1]+r[i]))**2 / r[i]**2    # west side
        cs_aw2[i] = beta_cs2 * (0.5*(r[i-1]+r[i]))**2 / r[i]**2
        Ts_aw[i] = gamma_Ts * (0.5*(r[i-1]+r[i]))**2 / r[i]**2 
    if i < M-1:
         cs_ae1[i] = beta_cs1 * (0.5*(r[i+1]+r[i]))**2 / r[i]**2    # east side
         cs_ae2[i] = beta_cs2 * (0.5*(r[i+1]+r[i]))**2 / r[i]**2
         Ts_ae[i] = gamma_Ts * (0.5*(r[i+1]+r[i]))**2 / r[i]**2 
    if i > 0 and i < M-1:
        cs_ap1[i] = 1 + cs_aw1[i] + cs_ae1[i]       # center
        cs_ap2[i] = 1 + cs_aw2[i] + cs_ae2[i]
        Ts_ap[i] = 1 + Ts_aw[i] + Ts_ae[i]

# construct matrices
for i in range(1,N-1):
    A[i,i] = ap_c1[i]
    A[i,i-1] = -aw_c1[i]
    A[i,i+1] = -ae_c1[i]
    B[i,i] = ap_T[i]
    B[i,i-1] = -aw_T[i]
    B[i,i+1] = -ae_T[i]
    X[i,i] = ap_c2[i]
    X[i,i-1] = -aw_c2[i]
    X[i,i+1] = -ae_c2[i]

for i in range(1,M-1):
    C[i,i] = cs_ap1[i]
    C[i,i-1] = -cs_aw1[i]
    C[i,i+1] = -cs_ae1[i]
    D[i,i] = Ts_ap[i]
    D[i,i-1] = -Ts_aw[i]
    D[i,i+1] = -Ts_ae[i]
    Y[i,i] = cs_ap2[i]
    Y[i,i-1] = -cs_aw2[i]
    Y[i,i+1] = -cs_ae2[i]

# construct production matrices
c1_prev = numpy.ones([N,]) * c1_0
c2_prev = numpy.ones([N,]) * c2_0
T_prev = numpy.ones([N,]) * T_0
c1_prod = numpy.ones([N,])
c2_prod = numpy.ones([N,])
T_prod = numpy.ones([N,])
c1_Sc = numpy.ones([N,])
c2_Sc = numpy.ones([N,])
T_Sc = numpy.ones([N,])
c1_new = numpy.ones([N,]) * c1_0
c2_new = numpy.ones([N,]) * c2_0
T_new = numpy.ones([N,]) * T_0

Ts_prev = numpy.ones([M,N]) *T_s_init
cs1_prev = numpy.ones([M,N]) * c1_s_init
cs2_prev = numpy.ones([M,N]) * c2_s_init
Ts_latest = numpy.ones([M,N]) * T_s_init
cs1_latest = numpy.ones([M,N]) * c1_s_init
cs2_latest = numpy.ones([M,N]) * c2_s_init
chain_grow = numpy.ones([M,N])
T_right = numpy.zeros([M,])
cs1_prod = numpy.ones([M,]) * c1_s_init
cs2_prod = numpy.ones([M,]) * c2_s_init
Ts_prod = numpy.ones([M,])
cs1_new = numpy.ones([M,])
cs2_new = numpy.ones([M,])
Ts_new = numpy.ones([M,])
cs1_update = numpy.ones([M,])
cs2_update = numpy.ones([M,])
Ts_update = numpy.ones([M,])
cs_guess = numpy.ones([M,])

# these follow from the boundary conditions
A[0,0] = 1 + alpha + 3*beta_c1
A[0,1] = -ae_c1[0]
A[N-1,N-1] = 1 + alpha + beta_c1 
A[N-1,N-2] = -aw_c1[N-1]

#B[0,0] = 1 + alpha + 3*beta_T + overall_htc
B[0,0] = 1 + alpha + beta_T + overall_htc
B[0,1] = -ae_T[0]
B[N-1,N-1] = 1 + alpha + beta_T + overall_htc
B[N-1,N-2] = -aw_T[N-1]

X[0,0] = 1 + alpha + 3*beta_c2
X[0,1] = -ae_c2[0]
X[N-1,N-1] = 1 + alpha + beta_c2 
X[N-1,N-2] = -aw_c2[N-1]

C[0,0] = 1 + cs_ae1[0]
C[0,1] = -cs_ae1[0]
C[M-1,M-1] = 1 + cs_aw1[M-1] + (1.333*S_c1)
C[M-1,M-2] = -cs_aw1[M-1] - (0.333*S_c1)

D[0,0] = 1 + Ts_ae[0]
D[0,1] = -Ts_ae[0]
D[M-1,M-1] = 1 + Ts_aw[M-1] + (1.333*S_T)
D[M-1,M-2] = -Ts_aw[M-1] - (0.333*S_T)

Y[0,0] = 1 + cs_ae2[0]
Y[0,1] = -cs_ae2[0]
Y[M-1,M-1] = 1 + cs_aw2[M-1] + (1.333*S_c2)
Y[M-1,M-2] = -cs_aw2[M-1] - (0.333*S_c2)

E = deepcopy(C)
F = deepcopy(A)
W = deepcopy(X)
Z = deepcopy(Y)
temp_ratio = 0.0
c_ratio = 0.0
chain_length = 0.86
const1 = 0.0
source1 = 0.0
rate1 = 0.0
rate2 = 0.0
rate3 = 0.0
resi = 0.0
resi2 = 0.0
resi3 = 0.0
resi4 = 0.0
vol_flux1 = 0.0
vol_flux2 = 0.0
catalyst_vol = 0.0
chain1 = 0.0
chain_ave = 0.0
numo3 = 0.0
deno3 = 0.0
eff_fac = 0.0
w_flux = 0.0
selectivity = 0.0
sel_c5 = 0.0
post_out = numpy.ones([3,])
eff_ave = numpy.zeros([5000,])
alpha_ave = numpy.zeros([5000,])
sel_ave = numpy.zeros([5000,])

def calc_effectiveness():
    effy = 0.0
    for i in range(0,N):
        c1_Sc[i] = mu1*delta_t*(1.3333*cs1_latest[M-1,i]-0.333*cs1_latest[M-2,i])
        c2_Sc[i] = mu2*delta_t*(1.3333*cs2_latest[M-1,i]-0.333*cs2_latest[M-2,i])
        T_Sc[i] = (-3.0*delta_t)*(porosity/(r_part*rho_f*Cp_f))*h_f*(T_new[i]-1.3333*Ts_latest[M-1,i]+0.333*Ts_latest[M-2,i])
    return effy

def Calc_rate_a(T_ratio):
    absorp = 0.0088533*math.exp(4494*T_ratio)
    return absorp

def Calc_rate_b(T_ratio):
    Arr_coe = 2.226*math.exp(-1.0*8236*T_ratio)
    return Arr_coe

def Calc_rate_c(T_ratio):
    Arr_c = math.exp((120400/gas_const)*T_ratio)
    return Arr_c

def update_sol(sol_c):
    err5 = 0.0
    for q in range(0,M):
        cs1_update[q] = sol_c[q]
    return err5

def solve_CO(p_num):
    err = 0.0
    err4 = 0.0
    Ts_update[:] = Ts_latest[:,p_num]
    cs2_update[:] = cs2_latest[:,p_num]
    cs1_update[:] = cs1_prev[:,p_num]
    ctr = 0
    flag = False
    while (flag == False): 
        ctr = ctr + 1
        cs_guess = cs1_update                
        for p in range(0,M):
            temp_ratio = 1.0/493.15 - 1.0/Ts_update[p]
            a = Calc_rate_a(temp_ratio)
            b = Calc_rate_b(temp_ratio)
            iso_k1 = a*H_CO*H_H2
            iso_k2 = b*H_CO
            den = (1.0 + iso_k2*cs_guess[p])*(1.0 + iso_k2*cs_guess[p])*(1.0 + iso_k2*cs_guess[p])
            num = -2.0*catalyst_den*iso_k1*iso_k2*cs2_update[p]*cs_guess[p]*cs_guess[p]
            source1 = num/den
            numo = (1.0 - iso_k2*iso_k2*cs_guess[p]*cs_guess[p])*catalyst_den*iso_k1*cs2_update[p]
            rate1 = (numo/(den*(1.0 + iso_k2*cs_guess[p])))
            E[p,p] = C[p,p] + (rate1 * delta_t)
            cs1_prod[p] = source1*delta_t
        cs1_prod[M-1] += (S_c1 * c1_new[p_num])
        cs1_new = numpy.linalg.solve(E, cs_guess + cs1_prod)
        resi2 = numpy.absolute(cs1_new - cs_guess)
        conv_cri = resi2.max()
        if (conv_cri < 1e-5):
            flag = True
        else:
            err4 = update_sol(cs1_new)
    #print "Particle %i Newtown-Raphson iterations = %i" %(p_num,ctr)
    cs1_latest[:,p_num] = cs1_new[:]
    return err

def solve_H2():
    err2 = 0.0
    for j in range(0,N):
        cs1_new[:] = cs1_latest[:,j]
        cs2_update[:] = cs2_prev[:,j]
        Ts_new[:] = Ts_latest[:,j]
        for q in range(0,M):
            temp_ratio = 1.0/493.15 - 1.0/Ts_new[q]
            a = Calc_rate_a(temp_ratio)
            b = Calc_rate_b(temp_ratio)
            c = Calc_rate_c(temp_ratio)
            iso_k1 = a*H_CO*H_H2
            iso_k2 = b*H_CO
            c_ratio = cs2_update[q]/cs1_new[q]
            const1 = c_ratio**1.76
            chain_grow[q,j] = 1.0/(1.0 + 0.0567*const1*c)
            numo2 = catalyst_den*(3.0 - chain_grow[q,j])*iso_k1*cs1_new[q]
            rate2 = numo2/((1.0 + iso_k2*cs1_new[q])*(1.0 + iso_k2*cs1_new[q]))
            Z[q,q] = Y[q,q] + (rate2 * delta_t)
            cs2_prod[q] = cs2_update[q]
        cs2_prod[M-1] += (S_c2 * c2_new[j])
        cs2_new = numpy.linalg.solve(Z,cs2_prod)
        cs2_latest[:,j] = cs2_new[:]
    return err2

def solve_Temp():
    err3 = 0.0
    for j in range(0,N):
        cs1_new[:] = cs1_latest[:,j]
        cs2_new[:] = cs2_latest[:,j]
        Ts_update[:] = Ts_prev[:,j]
        for q in range(0,M):
            temp_ratio = 1.0/493.15 - 1.0/Ts_update[q]
            a = Calc_rate_a(temp_ratio)
            b = Calc_rate_b(temp_ratio)
            iso_k1 = a*H_CO*H_H2
            iso_k2 = b*H_CO
            rate3 = (catalyst_den*iso_k1*cs1_new[q]*cs2_new[q])/((1.0 + iso_k2*cs1_new[q])*(1.0 + iso_k2*cs1_new[q]))
            Ts_prod[q] = H * rate3 * delta_t
            T_right[q] = Ts_prev[q,j]
        Ts_prod[M-1] += (S_T * T_new[j])
        Ts_new = numpy.linalg.solve(D,T_right + Ts_prod)
        Ts_latest[:,j] = Ts_new[:]
    return err3

def post_process():
    post_data = numpy.ones([3,])
    selly = 0.0
    vol_flux1 = 0.0
    catalyst_vol = 0.0
    chain1 = 0.0
    selectivity = 0.0
    temp_ratio = 1.0/493.15 - 1.0/T_in
    a = 0.0088533*math.exp(4494*temp_ratio)
    b = 2.226*math.exp(-1.0*8236*temp_ratio)
    iso_k1 = a*H_CO*H_H2
    iso_k2 = b*H_CO
    base_rate = (catalyst_den*iso_k1*c1_in*c2_in)/((1.0 + iso_k2*c1_in)*(1.0 + iso_k2*c1_in))
    temp_r = delta_r
    for i in range(0,N):
        temp_r = delta_r
        for j in range(0,M):
            temp_ratio = 1.0/493.15 - 1.0/Ts_latest[j,i]
            a = Calc_rate_a(temp_ratio)
            b = Calc_rate_b(temp_ratio)
            iso_k1 = a*H_CO*H_H2
            iso_k2 = b*H_CO
            d = math.pow(chain_grow[j,i],4)
            numo3 = catalyst_den*iso_k1*cs1_latest[j,i]*cs2_latest[j,i]
            deno3 = (1.0 + iso_k2*cs1_latest[j,i])*(1.0 + iso_k2*cs1_latest[j,i])
            rate_CO = numo3/deno3
            vol_flux1 += ((4./3.)*math.pi*(temp_r**3 - (temp_r-delta_r)**3))*rate_CO
            catalyst_vol += ((4./3.)*math.pi*(temp_r**3 - (temp_r-delta_r)**3))
            chain1 += ((4./3.)*math.pi*(temp_r**3 - (temp_r-delta_r)**3))*rate_CO*chain_grow[j,i]
            selectivity += ((4./3.)*math.pi*(temp_r**3 - (temp_r-delta_r)**3))*rate_CO*(d*(5.0 - 4.0*chain_grow[j,i]))
            temp_r = temp_r+delta_r
    w_flux = catalyst_vol*base_rate
    eff_fac = vol_flux1/w_flux
    chain_ave = chain1/vol_flux1
    selly = selectivity/vol_flux1
    post_data[0] = eff_fac
    post_data[1] = chain_ave
    post_data[2] = selly
    return post_data

f = open('data_log.txt','w')

# populate solution vectors
for i in range(0,5000):
    #Solve for CO
    for p in range(0,N):
        resi = solve_CO(p)
    cs1_prev = cs1_latest
    eff_factor = calc_effectiveness()
    for o in range(0,N):
        F[o,o] = A[o,o] + (mu1*delta_t)
        c1_prod[o] = c1_prev[o] + c1_Sc[o]
    c1_prod[0] += (2*beta_c1*c1_in) + (alpha*c1_in)
    c1_new = numpy.linalg.solve(F, c1_prod)
    #solve for H2
    resi3 = solve_H2()
    cs2_prev = cs2_latest
    eff_factor = calc_effectiveness()
    for j in range(0,N):
        W[j,j] = X[j,j] + (mu2*delta_t)
        c2_prod[j] = c2_prev[j] + c2_Sc[j]
    c2_prod[0] += (2*beta_c2*c2_in) + (alpha*c2_in)
    c2_new = numpy.linalg.solve(W, c2_prod)
    #solve for temp
    resi4 = solve_Temp()
    Ts_prev = Ts_latest
    eff_factor = calc_effectiveness()
    for j in range(0,N):
        T_prod[j] = T_prev[j] + (overall_htc*T_wall) + T_Sc[j]
    #T_prod[0] += (2*beta_T*T_in) + (alpha*T_in)
    T_prod[0] += (alpha*T_in)
    T_new = numpy.linalg.solve(B, T_prod)
    post_out = post_process()
    print "Completed time-step %i" %i
    print("Effectiveness Factor = %f Average chain length = %f selectivity = %f" %(post_out[0], post_out[1], post_out[2]))
    eff_ave[i] = post_out[0]
    alpha_ave[i] = post_out[1]
    sel_ave[i] = post_out[2]
    f.write(str(post_out[1]))
    f.write('\n')
    if numpy.linalg.norm(c2_prev - c2_new,2) < 1e-5:
        print "Convergence reached after %i steps" % i
        break
    c1_prev = c1_new
    c2_prev = c2_new
    T_prev = T_new
f.close()

# print solution
print "Schmidt number CO = %f  Schmidt number H2 = %f Prandtl number = %f" % (Sc1, Sc2, Pr) 
print("Sh_CO = %f Sh_H2 = %f Nu = %f Bi_CO = %f Bi_H2 = %f" %(Sh1, Sh2, Nu, Bi_m1, Bi_m2))
print "Wall Nusselt number = %f  Wall HTC = %f " % (Nu_wall, wall_htc) 

f = open('eff.txt','w')
for i in range(0,3000):
    f.write(str(eff_ave[i]))
    f.write('\n')
f.close()

f = open('alph.txt','w')
for i in range(0,3000):
    f.write(str(alpha_ave[i]))
    f.write('\n')
f.close()

f = open('sel.txt','w')
for i in range(0,3000):
    f.write(str(sel_ave[i]))
    f.write('\n')
f.close()

f = open('reactor_profile.txt','w')
f.write(str(T_new))
f.write('\n')
f.write(str(c1_new))
f.write('\n')
f.write(str(c2_new))
f.close()

# plot results
plt.plot(L/L_tube,c1_new/c1_in,'--o',label='Concentration 1')
plt.plot(L/L_tube,c2_new/c2_in,'--o',label='Concentration 2')
plt.plot(L/L_tube,T_new/T_in,'--',label='Temperature')
plt.xlabel("Reactor Length (m)")
plt.ylabel("Dimensionless C/T")
plt.rcParams.update({'font.size': 22})
#plt.axis((0,1,0.0001,10000))
plt.legend(loc=4, prop={'size':20})
plt.show()