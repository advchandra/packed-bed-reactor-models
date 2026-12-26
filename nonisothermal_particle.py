# -*- coding: utf-8 -*-
"""
Created on Tue Apr 17 18:46:28 2018

@author: vchandra
"""

import numpy
import matplotlib.pyplot as plt
import math
from copy import copy, deepcopy

# define variables
r_part = 1  #Radius of particle
delta_t = 0.01
delta_r = 0.01

#Boundary and Initial Values
c_0 = 1.0
T_0 = 2.0
c_s = 1.0
T_s = 1.0

#System Paramters
D = 1.0
T_D = 1.0
Arr_num = 20.0
H = 0.8
thiele = 0.3

#Calculate the remaining parameters
E_a = Arr_num * T_s
k_0 = (thiele**2 * D) / (r_part**2)
Arr_coeff = k_0 / (math.exp(-Arr_num))
print("Isothermal Rate Constant = %f " % k_0)

# compute auxiliary variables
N = int(r_part / delta_r) 
beta = (D * delta_t) / delta_r**2
gamma = (T_D * delta_t) / delta_r**2

# construct arrays
r = numpy.linspace(delta_r / 2, r_part - delta_r / 2, num=N)
c_ae = numpy.zeros([N,])
c_aw = numpy.zeros([N,])
c_ap = numpy.zeros([N,])
T_ae = numpy.zeros([N,])
T_aw = numpy.zeros([N,])
T_ap = numpy.zeros([N,])
A = numpy.zeros([N,N])
B = numpy.zeros([N,N])
C = numpy.zeros([N,N])
D = numpy.zeros([N,N])
for i in range(0,N):
    if i > 0:
        c_aw[i] = beta * (0.5*(r[i-1]+r[i]))**2 / r[i]**2    # west side
        T_aw[i] = gamma * (0.5*(r[i-1]+r[i]))**2 / r[i]**2 
    if i < N-1:
         c_ae[i] = beta * (0.5*(r[i+1]+r[i]))**2 / r[i]**2    # east side
         T_ae[i] = gamma * (0.5*(r[i+1]+r[i]))**2 / r[i]**2 
    if i > 0 and i < N-1:
        c_ap[i] = 1 + c_aw[i] + c_ae[i]       # center
        T_ap[i] = 1 + T_aw[i] + T_ae[i]

# construct matrices
for i in range(1,N-1):
    A[i,i] = c_ap[i]
    A[i,i-1] = -c_aw[i]
    A[i,i+1] = -c_ae[i]
    B[i,i] = T_ap[i]
    B[i,i-1] = -T_aw[i]
    B[i,i+1] = -T_ae[i]

# these follow from the boundary conditions
A[0,0] = 1 + c_ae[0] * 2
A[0,1] = -c_ae[0] * 2
A[N-1,N-1] = 1 + c_aw[N-1] + 2 * beta * r_part**2 / r[N-1]**2
A[N-1,N-2] = -c_aw[N-1]

B[0,0] = 1 + T_ae[0] * 2
B[0,1] = -T_ae[0] * 2
B[N-1,N-1] = 1 + T_aw[N-1] + 2 * gamma * r_part**2 / r[N-1]**2
B[N-1,N-2] = -T_aw[N-1]

# construct production matrices
c_prev = numpy.ones([N,]) * c_0
T_prev = numpy.ones([N,]) * T_0
H1 = numpy.ones([N,])
H2 = numpy.ones([N,])
k = numpy.ones([N,]) * k_0
C = deepcopy(A)
D = deepcopy(B)

# populate solution vectors
for i in range(0,30000):
    k = Arr_coeff * numpy.exp(-E_a/T_prev)
    
    for j in range(0,N):
        C[j,j] = A[j,j] + (k[j] * delta_t)
    
    #c_prod = c_prev
    c_prod = c_prev.copy()
    c_prod[N-1] += 2 * beta * c_s * r_part**2 / r[N-1]**2
    c_new = numpy.linalg.solve(C, c_prod)
    
    T_ite = T_prev
    residue = 1.0
    ctr = 0
    
    while(residue >= 1e-7):
        T_guess = T_ite
        heat = H * Arr_coeff * numpy.exp(-E_a/T_guess) * c_new * delta_t
        H1 = heat * (E_a/T_guess)
        H2 = heat * (E_a/T_guess**2)
        T_prod = heat# + H1 
        T_prod[N-1] += 2 * gamma * T_s * r_part**2 / r[N-1]**2
    
        for k in range(0,N):
            D[j,j] = B[j,j]# + H2[j] 
    
        T_ite = numpy.linalg.solve(D,T_prev + T_prod)
        
        resi = numpy.absolute(T_ite - T_guess)
        #residue =  resi.max()
        residue = 1e-8
        ctr = ctr + 1
    print("Time Step = %d" %i)
    print("Iterations Required = %f" %ctr)
    T_new = T_ite
    if numpy.linalg.norm(c_prev - c_new,2) < 1e-6:
        print("Convergence reached after %i steps" % i)
        break
    c_prev = c_new
    T_prev = T_new

#calculate the mass flux throgh the catalyst
vol_flux = 0.0
temp_r = delta_r
k = Arr_coeff * numpy.exp(-E_a/T_new)
Rate = k * c_new
for i in range(0,N):
    vol_flux += ((4./3.)*math.pi*(temp_r**3 - (temp_r-delta_r)**3))*Rate[i]
    temp_r = temp_r+delta_r

#calculate effectiveness factor
W_flux = (4./3.)*math.pi*r_part*r_part*r_part*k_0*c_s
eff_fac = vol_flux/W_flux
eff_ana = (3./(thiele*thiele))*(thiele*(1./math.tanh(thiele))-1)

#printing answers

print("Thiele Modulus = %f " % thiele)
print("Calculated Effectiveness Factor = %f " % eff_fac)
print("Effectiveness Factor for isothermal case = %f" % eff_ana) 

# plot results
plt.plot(r,c_new,'--o',label='Concentration')
plt.plot(r,T_new,'--',label='Temperature')
plt.axis((0,1,0,5))
plt.legend(loc=2, prop={'size': 30})
plt.show()

# post-processing (added 3 Dec 2026)

inv = T_new + H*c_new
print("Spread of T + H*c across the particle = %e "% (inv.max() - inv.min()))
# Weisz and Hicks (1962) values printed from Fig. 4 of Chandra et al. (2020), CEJ
# Arr_num = 20, H = 0.8, Thiele 0.3: eta = 1.12 (T_0 = 1) and 138.05 (T_0 = 2)
# Arr_num = 20, H = 0.6, Thiele 0.4: eta = 1.16 (T_0 = 1) and 44.94 (T_0 = 2)
print("beta = %f, Arrhenius number = %f, T_0 = %f" % (H, Arr_num, T_0))
