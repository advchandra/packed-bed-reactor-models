# -*- coding: utf-8 -*-
"""
Created on Fri Sep 28 14:27:24 2018

@author: vchandra
"""

import numpy
import matplotlib.pyplot as plt
import math
from copy import copy, deepcopy

# define variables for fluid phase
L_tube = 0.5          #Length of reactor
vel = 0.3333
rho_f = 1
Cp_f = 1
dia_tube = 0.15
porosity = 0.60
D_f = 1e-4
k_f = 1e-4
T_wall = 1.0
sup_area = 26.667
c_in = 1.0
T_in = 1.0
c_0 = 0.6
T_0 = 0.5

# define the solid phase variables
T_s_init = 0.5
c_s_init = 0.6
r_part = 0.015
D_s = 2e-5
k_s = 1e-3
Arr_num = 20.0
Prater = 0.02
H = (Prater*k_s*T_in)/(c_in*D_s)
#H = 0.6
thiele = 3.0
E_a = Arr_num * T_in
k_0 = (thiele**2 * D_s) / (r_part**2)
Arr_coeff = k_0 / (math.exp(-Arr_num))

delta_r = 0.0003
delta_t = 0.01
delta_x = 0.01

#Empirical Values
Re = (vel*2.0*r_part)/(D_f)
Sh = (7 - 10*(1-porosity) + 5*(1-porosity)*(1-porosity))*(1 + 0.7*(Re**0.2)) + (1.33 - 2.4*(1-porosity) + 1.2*((1-porosity)**2))*(Re**0.7)
Nu_wall = 0.0
if Re<40.0:
    Nu_wall = 0.6*(Re**0.5)
else:
    Nu_wall = 0.2*(Re**0.8)
D_ax = 0.73*D_f + (0.5*vel*2.0*r_part)/(1+(9.7*D_f)/(vel*2*r_part))
wall_htc = (Nu_wall*k_f)/(2.0*r_part)
#wall_htc = 0.0
K_m = (Sh*D_f)/(2.0*r_part)
h_f = (Sh*k_f)/(2.0*r_part)
T_ax = D_ax
Biot_mass = (K_m*2.0*r_part)/D_s
Biot_heat = (h_f*2.0*r_part)/k_s
Pe_ax = (vel*2.0*r_part)/D_ax

# compute auxiliary variables
overall_htc = (wall_htc*sup_area*delta_t)/(rho_f*Cp_f)
N = int(L_tube / delta_x)       #Number of cells in the fluid phase
beta_c = (D_ax * delta_t) / (delta_x**2)
beta_T = (T_ax * delta_t) / (delta_x**2)
alpha = (vel * delta_t)/(delta_x)
M = int(r_part / delta_r)       #Number of cells in the solid phase
beta_cs = (D_s * delta_t) / delta_r**2
gamma_Ts = (k_s * delta_t) / delta_r**2
Bi_m = (K_m * delta_r)/D_s
Bi_T = (h_f * delta_r)/k_s
mu = (porosity*K_m)*(3.0/r_part)

# construct arrays
L = numpy.linspace(delta_x / 2, L_tube - delta_x / 2, num=N)
ae_c = numpy.zeros([N,])
aw_c = numpy.zeros([N,])
ap_c = numpy.zeros([N,])
ae_T = numpy.zeros([N,])
aw_T = numpy.zeros([N,])
ap_T = numpy.zeros([N,])
A = numpy.zeros([N,N])
B = numpy.zeros([N,N])

r = numpy.linspace(delta_r / 2, r_part - delta_r / 2, num=M)
cs_ae = numpy.zeros([M,])
cs_aw = numpy.zeros([M,])
cs_ap = numpy.zeros([M,])
Ts_ae = numpy.zeros([M,])
Ts_aw = numpy.zeros([M,])
Ts_ap = numpy.zeros([M,])
C = numpy.zeros([M,M])
D = numpy.zeros([M,M])
S_c = beta_cs * Bi_m * (r_part**2 / r[M-1]**2)
S_T = gamma_Ts * Bi_T * (r_part**2 / r[M-1]**2)

# Filling the matrices
for i in range(0,N):
    if i > 0:
        aw_c[i] = beta_c + alpha    # west side concentration
        aw_T[i] = beta_T + alpha    # west side temperature
    if i < N-1:
         ae_c[i] = beta_c    # east side concentration
         ae_T[i] = beta_T    # east side temperature
    if i > 0 and i < N-1:
        ap_c[i] = 1 + aw_c[i] + ae_c[i]       # center concentration
        ap_T[i] = 1 + aw_T[i] + ae_T[i] + overall_htc      # center temperature

for i in range(0,M):
    if i > 0:
        cs_aw[i] = beta_cs * (0.5*(r[i-1]+r[i]))**2 / r[i]**2    # west side
        Ts_aw[i] = gamma_Ts * (0.5*(r[i-1]+r[i]))**2 / r[i]**2 
    if i < M-1:
         cs_ae[i] = beta_cs * (0.5*(r[i+1]+r[i]))**2 / r[i]**2    # east side
         Ts_ae[i] = gamma_Ts * (0.5*(r[i+1]+r[i]))**2 / r[i]**2 
    if i > 0 and i < M-1:
        cs_ap[i] = 1 + cs_aw[i] + cs_ae[i]       # center
        Ts_ap[i] = 1 + Ts_aw[i] + Ts_ae[i]

# construct matrices
for i in range(1,N-1):
    A[i,i] = ap_c[i]
    A[i,i-1] = -aw_c[i]
    A[i,i+1] = -ae_c[i]
    B[i,i] = ap_T[i]
    B[i,i-1] = -aw_T[i]
    B[i,i+1] = -ae_T[i]

for i in range(1,M-1):
    C[i,i] = cs_ap[i]
    C[i,i-1] = -cs_aw[i]
    C[i,i+1] = -cs_ae[i]
    D[i,i] = Ts_ap[i]
    D[i,i-1] = -Ts_aw[i]
    D[i,i+1] = -Ts_ae[i]

# construct production matrices
c_prev = numpy.ones([N,]) * c_0
T_prev = numpy.ones([N,]) * T_0
T_prod = numpy.ones([N,])
c_prod = numpy.ones([N,])
c_Sc = numpy.ones([N,])
T_Sc = numpy.ones([N,])
c_new = numpy.ones([N,]) * c_0
T_new = numpy.ones([N,]) * T_0

Ts_prev = numpy.ones([M,N]) *T_s_init
cs_prev = numpy.ones([M,N]) * c_s_init
Ts_latest = numpy.ones([M,N]) * T_s_init
cs_latest = numpy.ones([M,N]) * c_s_init
k = numpy.ones([M,N]) * k_0
T_right = numpy.zeros([M,])
cs_prod = numpy.ones([M,])
Ts_prod = numpy.ones([M,])
cs_new = numpy.ones([M,])
Ts_new = numpy.ones([M,])
eff_factor = numpy.ones([N,])

# these follow from the boundary conditions
A[0,0] = 1 + alpha + 3*beta_c
A[0,1] = -ae_c[0]
A[N-1,N-1] = 1 + alpha + beta_c 
A[N-1,N-2] = -aw_c[N-1]

#B[0,0] = 1 + alpha + 3*beta_T + overall_htc
B[0,0] = 1 + alpha + beta_T + overall_htc
B[0,1] = -ae_T[0]
B[N-1,N-1] = 1 + alpha + beta_T + overall_htc
B[N-1,N-2] = -aw_T[N-1]

C[0,0] = 1 + cs_ae[0]
C[0,1] = -cs_ae[0]
C[M-1,M-1] = 1 + cs_aw[M-1] + (1.333*S_c)
C[M-1,M-2] = -cs_aw[M-1] - (0.333*S_c)

D[0,0] = 1 + Ts_ae[0]
D[0,1] = -Ts_ae[0]
D[M-1,M-1] = 1 + Ts_aw[M-1] + (1.333*S_T)
D[M-1,M-2] = -Ts_aw[M-1] - (0.333*S_T)

E = deepcopy(C)
F = deepcopy(A)

def calc_effectiveness():
    eff_fac = numpy.zeros([N,])
    for i in range(0,N):
        c_Sc[i] = mu*delta_t*(1.3333*cs_latest[M-1,i]-0.333*cs_latest[M-2,i])
        T_Sc[i] = (-3.0*delta_t)*(porosity/(r_part*rho_f*Cp_f))*h_f*(T_new[i]-1.3333*Ts_latest[M-1,i]+0.333*Ts_latest[M-2,i])
    return eff_fac

def write_sel():
    er1 = 0.0
    f = open('c_profile.txt','w')
    f.write(str(c_new))
    f.write('\n')
    f.close()
    return er1

def write_alpha():
    er2 = 0.0
    f = open('t_profile.txt','w')
    f.write(str(T_new))
    f.write('\n')
    f.close()
    return er2

# populate solution vectors
for i in range(0,100000):
    #Solid phase solver
    k = Arr_coeff * numpy.exp(-E_a/Ts_prev)
    for j in range(0,N):
        for p in range(0,M):
            E[p,p] = C[p,p] + (k[p,j] * delta_t)
            T_right[p] = Ts_prev[p,j]
        cs_prod = cs_prev[:,j]
        cs_prod[M-1] += (S_c * c_new[j])
        cs_new = numpy.linalg.solve(E, cs_prod)
        Ts_prod = H * k[:,j] * cs_new * delta_t
        Ts_prod[M-1] += (S_T * T_new[j])
        Ts_new = numpy.linalg.solve(D,T_right + Ts_prod)
        cs_latest[:,j] = cs_new[:]
        Ts_latest[:,j] = Ts_new[:]
    cs_prev = cs_latest
    Ts_prev = Ts_latest
    #Fluid phase solver
    eff_factor = calc_effectiveness()
    for j in range(0,N):
        T_prod[j] = T_prev[j] + (overall_htc*T_wall) + T_Sc[j]
        F[j,j] = A[j,j] + (mu*delta_t)
        c_prod[j] = c_prev[j] + c_Sc[j]
    #T_prod[0] += (2*beta_T*T_in) + (alpha*T_in)
    T_prod[0] += (alpha*T_in)
    c_prod[0] += (2*beta_c*c_in) + (alpha*c_in)
    c_new = numpy.linalg.solve(F, c_prod)
    T_new = numpy.linalg.solve(B, T_prod)
    print ('Completed time-step %i', i)
    err1 = write_sel()
    err2 = write_alpha()
    if numpy.linalg.norm(T_prev - T_new,2) < 1e-8:
        print ('Convergence reached after %i steps', i)
        break
    c_prev = c_new
    T_prev = T_new

# construct analytical solution
print('Isothermal Rate Constant = %f  Thiele Modulus = %f Arrhenius coefficient = %f' % (k_0, thiele, Arr_coeff)) 
print("D_ax = %f T_ax = %f wall_h = %f h_f = %f k_m = %f" %(D_ax, T_ax, wall_htc, h_f, K_m))
print("Heat = %f Biot_m = %f Biot_h = %f Nu_wall = %f" %(H, Biot_mass, Biot_heat, Nu_wall))
print("Reynolds = %f Sherwood = %f Axial Peclet = %f" %(Re,Sh,Pe_ax))

#Construct the numerical solution
f = open('reactor_profile.txt','w')
f.write(str(T_new))
f.write('\n')
f.write(str(c_new))
f.close()

#calculate bed effectiveness factor
vol_flux1 = 0.0
catalyst_vol = 0.0
eff_fac1 = 0.0
rate_k = 0.0
w_flux = 0.0
temp_r = delta_r
base_rate = k_0*c_in
for i in range(0,N):
    temp_r = delta_r
    for j in range(0,M):
        rate_k = Arr_coeff * math.exp(-E_a/Ts_latest[j,i])
        vol_flux1 += ((4./3.)*math.pi*(temp_r**3 - (temp_r-delta_r)**3))*rate_k*cs_latest[j,i]
        catalyst_vol += ((4./3.)*math.pi*(temp_r**3 - (temp_r-delta_r)**3))
        temp_r = temp_r+delta_r

w_flux = catalyst_vol*base_rate
eff_fac1 = vol_flux1/w_flux
print('Bed effectiveness factor = %f', eff_fac1)

# plot results
plt.plot(L,c_new,'--o',label='Concentration')
plt.plot(L,T_new,'--',label='Temperature')
plt.xlabel("Reactor Length (m)")
plt.ylabel("Dimensionless C/T")
plt.rcParams.update({'font.size': 22})
#plt.axis((0,1,0.0001,10000))
plt.legend(loc=4, prop={'size':20})
plt.show()
