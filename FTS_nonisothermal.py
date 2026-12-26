# -*- coding: utf-8 -*-
"""
Created on Sun Mar 08 14:37:36 2020

@author: vchandra
"""

import numpy
import matplotlib.pyplot as plt
import math
from copy import copy, deepcopy

# define variables
r_part = 0.00075  #Radius of particle
delta_t = 0.001
M = 50
delta_r = r_part/M

#Boundary and Initial Values
c_0 = 2.5
c2_0 = 5.0
#T_0 = 1.0
T_0 = 490.0
c_s = 2.5
c2_s = 5.0
T_s = 490.0

#System Parameters
D1 = 1.8595e-7
D2 = 3.616e-7
#T_D = 0.001
T_D = 1.7
Arr_num = 20.0
#H = 0.6
H = 152000.0
thiele1 = 3.0
thiele2 = 2.0
K_m = 0.02
h_f = 1334.0
gas_const = 8.3145
H_CO = 0.19615
H_H2 = 0.26992
temp_ratio = 1/493.15 - 1/490
a = 0.0088533*math.exp(4494*temp_ratio)
b = 2.226*math.exp(-1.0*8236*temp_ratio)
catalyst_den = 2500
iso_k1 = a*H_CO*H_H2
iso_k2 = b*H_CO

#Calculate the remaining parameters
E_a1 = Arr_num * gas_const * T_s
E_a2 = Arr_num * gas_const * T_s
k_1 = (thiele1**2 * D1) / (r_part**2)
k_2 = (thiele2**2 * D2) / (r_part**2)
Arr_coeff1 = k_1 / (math.exp(-Arr_num))
Arr_coeff2 = k_2 / (math.exp(-Arr_num))

# compute auxiliary variables
N = int(r_part / delta_r) 
beta1 = (D1 * delta_t) / delta_r**2
beta2 = (D2 * delta_t) / delta_r**2
gamma = (T_D * delta_t) / delta_r**2
Bi_m1 = (K_m * delta_r)/D1
Bi_m2 = (K_m * delta_r)/D2
Bi_T = (h_f * delta_r)/T_D

# construct production matrices
T_prev = numpy.ones([N,]) * T_0
k1 = numpy.ones([N,]) * k_1
k2 = numpy.ones([N,]) * k_2 
c_prev = numpy.ones([N,]) * c_0
c2_prev = numpy.ones([N,]) * c2_0
c_prod = numpy.ones([N,]) * c_0
c2_prod = numpy.ones([N,]) * c2_0
c_new = numpy.ones([N,]) * c_0
c2_new = numpy.ones([N,]) * c2_0
T_right = numpy.zeros([N,])
c_guess = numpy.ones([N,])
c_ite = numpy.ones([N,])
c_source = numpy.ones([N,])
chain_grow = numpy.ones([N,])
rate_CO = numpy.zeros([N,])
conv_cri = 1.0

# construct arrays
r = numpy.linspace(delta_r / 2, r_part - delta_r / 2, num=N)
c_ae = numpy.zeros([N,])
c_aw = numpy.zeros([N,])
c_ap = numpy.zeros([N,])
c2_ae = numpy.zeros([N,])
c2_aw = numpy.zeros([N,])
c2_ap = numpy.zeros([N,])
T_ae = numpy.zeros([N,])
T_aw = numpy.zeros([N,])
T_ap = numpy.zeros([N,])
A = numpy.zeros([N,N])
B = numpy.zeros([N,N])
C = numpy.zeros([N,N])
S_c1 = beta1 * Bi_m1 * (r_part**2 / r[N-1]**2)
S_c2 = beta2 * Bi_m2 * (r_part**2 / r[N-1]**2)
S_T = gamma * Bi_T * (r_part**2 / r[N-1]**2)
for i in range(0,N):
    if i > 0:
        c_aw[i] = beta1 * (0.5*(r[i-1]+r[i]))**2 / r[i]**2    # west side
        c2_aw[i] = beta2 * (0.5*(r[i-1]+r[i]))**2 / r[i]**2
        T_aw[i] = gamma * (0.5*(r[i-1]+r[i]))**2 / r[i]**2 
    if i < N-1:
         c_ae[i] = beta1 * (0.5*(r[i+1]+r[i]))**2 / r[i]**2    # east side
         c2_ae[i] = beta2 * (0.5*(r[i+1]+r[i]))**2 / r[i]**2
         T_ae[i] = gamma * (0.5*(r[i+1]+r[i]))**2 / r[i]**2 
    if i > 0 and i < N-1:
        c_ap[i] = 1 + c_aw[i] + c_ae[i]       # center
        c2_ap[i] = 1 + c2_aw[i] + c2_ae[i]
        T_ap[i] = 1 + T_aw[i] + T_ae[i]

# construct matrices
for i in range(1,N-1):
    A[i,i] = c_ap[i]
    A[i,i-1] = -c_aw[i]
    A[i,i+1] = -c_ae[i]
    B[i,i] = T_ap[i]
    B[i,i-1] = -T_aw[i]
    B[i,i+1] = -T_ae[i]
    C[i,i] = c2_ap[i]
    C[i,i-1] = -c2_aw[i]
    C[i,i+1] = -c2_ae[i]

# these follow from the boundary conditions
A[0,0] = 1 + c_ae[0] 
A[0,1] = -c_ae[0] 
A[N-1,N-1] = 1 + c_aw[N-1] + (1.333*S_c1)
A[N-1,N-2] = -c_aw[N-1] - (0.333*S_c1)

B[0,0] = 1 + T_ae[0] * 2
B[0,1] = -T_ae[0] * 2
B[N-1,N-1] = 1 + T_aw[N-1] + (1.333*S_T)
B[N-1,N-2] = -T_aw[N-1] - (0.333*S_T)

C[0,0] = 1 + c2_ae[0] 
C[0,1] = -c2_ae[0] 
C[N-1,N-1] = 1 + c2_aw[N-1] + (1.333*S_c2)
C[N-1,N-2] = -c2_aw[N-1] - (0.333*S_c2)

D = deepcopy(A)
E = deepcopy(C)
c_ratio = 0

# populate solution vectors
for i in range(0,100000):
    k1 = Arr_coeff1 * numpy.exp(-E_a1/(gas_const*T_prev))
    k2 = Arr_coeff2 * numpy.exp(-E_a2/(gas_const*T_prev))
    T_ratio = 1.0/493.15 - 1.0/T_prev
    k1_T = 0.0088533*numpy.exp(4494*T_ratio)*H_CO*H_H2
    k2_T = 2.226*numpy.exp(-1.0*8236*T_ratio)*H_CO
    c_T = numpy.exp((120400/gas_const)*T_ratio)
    ctr = 0
    flag = False
    while (flag == False):
        ctr = ctr + 1
        c_guess = c_new
        for j in range(0,N):
            c_ratio = c2_new[j]/c_new[j]
            chain_grow[j] = 1.0/(1.0 + 0.0567*(math.pow(c_ratio,1.76))*c_T[j])
            den = (1.0 + k2_T[j]*c_guess[j])*(1.0 + k2_T[j]*c_guess[j])*(1.0 + k2_T[j]*c_guess[j])
            numo = (1.0 - k2_T[j]*k2_T[j]*c_guess[j]*c_guess[j])*catalyst_den*k1_T[j]*c2_new[j]*delta_t
            c_prod[j] = (-2.0*catalyst_den*delta_t*k1_T[j]*k2_T[j]*c2_new[j]*c_guess[j]*c_guess[j])/den
            D[j,j] = A[j,j] + (numo/(den*(1.0 + k2_T[j]*c_guess[j])))
            numo2 = (catalyst_den*(3.0 - chain_grow[j])*k1_T[j]*c_new[j])
            E[j,j] = C[j,j] + (numo2*delta_t/((1.0 + k2_T[j]*c_new[j])*(1.0 + k2_T[j]*c_new[j])))
        c_prod[N-1] += (S_c1 * c_s)
        c_new = numpy.linalg.solve(D, c_prev+c_prod)
        resi2 = numpy.absolute(c_new-c_guess)
        conv_cri = resi2.max()
        if (conv_cri < 1e-8):
            flag = True
    print("Newtown-Raphson iterations = %i" %ctr)
    T_right = T_prev
    c2_prod = c2_prev.copy()
    c2_prod[N-1] += (S_c2 * c2_s)
    #T_prod = H * k1 * c_new * delta_t
    T_prod = H * (catalyst_den*k1_T*c_new*c2_new/((1.0 + k2_T*c_new)*(1.0 + k2_T*c_new))) * delta_t
    T_prod[N-1] += (S_T * T_s)
    T_new = numpy.linalg.solve(B,T_right + T_prod)
    c2_new = numpy.linalg.solve(E, c2_prod)
    print("Completed time-step %i" %i)
    #if numpy.linalg.norm(c2_prev - c2_new,2) < 1e-5:
    if numpy.linalg.norm(c2_prev - c2_new,2) < 1e-9 and numpy.linalg.norm(c_prev - c_new,2) < 1e-9:
        print("Convergence reached after %i steps" % i)
        break
    c_prev = c_new
    c2_prev = c2_new
    T_prev = T_new
    
#calculate the mass flux through the catalyst
vol_flux1 = 0.0
vol_flux2 = 0.0
numo3 = 0.0
deno3 = 0.0
temp_r = delta_r
for i in range(0,N):
    numo3 = catalyst_den*k1_T[i]*c_new[i]*c2_new[i]
    deno3 = (1.0 + k2_T[i]*c_new[i])*(1.0 + k2_T[i]*c_new[i])
    rate_CO[i] = numo3/deno3
    vol_flux1 += ((4./3.)*math.pi*(temp_r**3 - (temp_r-delta_r)**3))*rate_CO[i]
    temp_r = temp_r+delta_r

#calculate effectiveness factor
base_rate = (catalyst_den*iso_k1*c_0*c2_0)/((1.0 + iso_k2*c_0)*(1.0 + iso_k2*c_0))
W_flux1 = (4./3.)*math.pi*r_part*r_part*r_part*base_rate
eff_fac1 = vol_flux1/W_flux1
Biot_mass1 = (K_m*r_part)/D1
Biot_mass2 = (K_m *r_part)/D2

#printing answers
Biot_heat = (h_f*r_part)/T_D
Prater = (c_s*H*D1)/(T_s*T_D)
print("Mass Biot Number 1 = %f" % Biot_mass1)
print("Mass Biot Number 2 = %f" % Biot_mass2)
print("Value of parameter a = %f" % a)
print("Value of parameter b = %f" % b)
print("Heat Biot Number = %f" % Biot_heat)
print("Arrhenius Number = %f" % Arr_num)
print("Prater Number = %f" % Prater)
print("Isothermal Rate Constant = %f " % k_2)
print("Thiele Modulus for species 1 = %f " % thiele1)
print("Effectiveness Factor for species 1 = %f" % eff_fac1)
print(c2_new)

# plot results
plt.plot(r,c_new/c_s,'--o',label='CO')
plt.plot(r,c2_new/c2_s,'--o',label='H2')
plt.plot(r,chain_grow,'--o',label='alpha')
plt.plot(r,T_new,'--',label='Temperature')
#plt.axis((0,0.01,0,2))
plt.legend(loc=3)
plt.show()
