# -*- coding: utf-8 -*-
"""
Created on Mon Jul 16 10:48:12 2018

@author: vchandra
"""

import numpy
import matplotlib.pyplot as plt
import math
from copy import copy, deepcopy

# define variables
r_part = 0.015  #Radius of particle
delta_t = 0.001
delta_r = 0.00015

#Boundary and Initial Values
c_0 = 1.0                       # change to 0.0 for second steady state
T_0 = 1.0
c_s = 1.0
T_s = 1.0

#System Paramters
D = 0.00002
T_D = 0.001
Arr_num = 20.0
H = 1.0
thiele = 5.0
K_m = 0.3
h_f = 0.3
Prater = (c_s * H * D)/(T_D * T_s)
Biot_m = (K_m * 2.0 * r_part)/(D)
Biot_h = (h_f * 2.0 * r_part)/(T_D)

#Calculate the remaining parameters
E_a = Arr_num * T_s
k_0 = (thiele**2 * D) / (r_part**2)
Arr_coeff = k_0 / (math.exp(-Arr_num))
print("Isothermal Rate Constant = %f " % k_0)
print("Prater Number = %f " % Prater)
print("Biot Mass = %f " % Biot_m)
print("Biot Heat = %f " % Biot_h)

# compute auxiliary variables
N = int(r_part / delta_r) 
beta = (D * delta_t) / delta_r**2
gamma = (T_D * delta_t) / delta_r**2
Bi_m = (K_m * delta_r)/D
Bi_T = (h_f * delta_r)/T_D

# construct production matrices
c_prev = numpy.ones([N,]) * c_0
T_prev = numpy.ones([N,]) * T_0
k = numpy.ones([N,]) * k_0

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
S_c = beta * Bi_m * (r_part**2 / r[N-1]**2)
S_T = gamma * Bi_T * (r_part**2 / r[N-1]**2)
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
#A[N-1,N-1] = 1 + c_aw[N-1] + 2 * beta * r_part**2 / r[N-1]**2
A[N-1,N-1] = 1 + c_aw[N-1] + (1.333*S_c)
#A[N-1,N-2] = -c_aw[N-1]
A[N-1,N-2] = -c_aw[N-1] - (0.333*S_c)

B[0,0] = 1 + T_ae[0] * 2
B[0,1] = -T_ae[0] * 2
#B[N-1,N-1] = 1 + T_aw[N-1] + 2 * gamma * r_part**2 / r[N-1]**2
B[N-1,N-1] = 1 + T_aw[N-1] + (1.333*S_T)
#B[N-1,N-2] = -T_aw[N-1]
B[N-1,N-2] = -T_aw[N-1] - (0.333*S_T)

C = deepcopy(A)

def write_output(T_output):
    f = open('particle.txt','w')
    f.write(str(T_output))
    f.write('\n')
    f.close()
    return

ctr = 0
# populate solution vectors
for i in range(0,500000):
    ctr = ctr+1
    k = Arr_coeff * numpy.exp(-E_a/T_prev)
    for j in range(0,N):
        C[j,j] = A[j,j] + (k[j] * delta_t)
    c_prod = c_prev
    #if (T_prev[N-1] > (T_s + H)):
     #   print "Temperature has increased greater than beta! %i" % i
    #c_prod[N-1] += 2 * beta * c_s * r_part**2 / r[N-1]**2
    c_prod[N-1] += (S_c * c_s)
    c_new = numpy.linalg.solve(C, c_prod)
    T_prod = H * k * c_new * delta_t
    #T_prod[N-1] += 2 * gamma * T_s * r_part**2 / r[N-1]**2
    T_prod[N-1] += (S_T * T_s)
    T_new = numpy.linalg.solve(B,T_prev + T_prod)
    print("Completed time-step %i" %i)
    if numpy.linalg.norm(c_prev - c_new,2) < 1e-3:
        print("Convergence reached after %i steps" % i)
        break
    c_prev = c_new
#    if(ctr == 100):
#        write_output(T_new)
#        ctr = 0
    T_prev = T_new

#calculate the mass flux throgh the catalyst
vol_flux = 0.0
temp_r = delta_r
for i in range(0,N):
    vol_flux += ((4./3.)*math.pi*(temp_r**3 - (temp_r-delta_r)**3))*k[i]*c_new[i]
    temp_r = temp_r+delta_r

#calculate effectiveness factor
W_flux = (4./3.)*math.pi*r_part*r_part*r_part*k_0*c_s
eff_fac = vol_flux/W_flux
eff_ana = (3./(thiele*thiele))*(thiele*(1./math.tanh(thiele))-1)

del_T = T_new[1]-T_s

#printing answers
write_output(T_new)

# post-processing 

inv = T_new + Prater*c_new
print("Spread of T + Prater*c across the particle = %e" % (inv.max() - inv.min()))
# c_s, T_s are the bulk values outside the film
# c_surf, T_surf are the particle surface values
# h_f (T_surf - T_s) = H K_m (c_s - c_surf)
c_surf = 1.333*c_new[N-1] - 0.333*c_new[N-2]
T_surf = 1.333*T_new[N-1] - 0.333*T_new[N-2]
print("temperature rise across film: T_surf - T_s = %f should equal: H K_m/h_f (c_s - c_surf) = %f" % (T_surf - T_s, H*K_m/h_f*(c_s - c_surf)))
print("Hatfield-Aris bound beta*Bi_m/Bi_h = %f" % (Prater*Biot_m/Biot_h))
print("bound observed: %f" % (T_new.max() - T_s))
print("Effectiveness factor = %f" % eff_fac)

# plot results
plt.plot(r,c_new,'--o',label='Concentration')
plt.plot(r,T_new,'--',label='Temperature')
plt.xlabel("Catalyst radius (m)")
plt.ylabel("Dimensionless C/T")
plt.rcParams.update({'font.size': 22})
#plt.axis((0,1,0,40))
plt.legend(loc=4)
plt.show()
