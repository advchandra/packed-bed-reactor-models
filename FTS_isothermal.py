# -*- coding: utf-8 -*-
"""
Created on Thu Mar 19 07:33:02 2020

@author: vchandra
"""

import numpy
import matplotlib.pyplot as plt
import math
from copy import copy, deepcopy

# define variables
r_part = 0.00075  #Radius of particle
delta_t = 1e-4
M = 75
delta_r = r_part/M

#Boundary and Initial Values
c_0 = 2.5
c2_0 = 0.5
c_s = 2.5
c2_s = 5.0

#System Parameters
#D1 = 3.5e-3
#D2 = 4.2e-3
D1 = 1.8595e-7
D2 = 3.616e-7
k1 = 260.75
k2 = 5.056
thiele1 = r_part * (math.sqrt(k1/D1))
thiele2 = r_part * (math.sqrt(k2/D2))

#FTS parameters
fts = False
gas_const = 8.3145
H_CO = 6.334
H_H2 = 6.664
temp_ratio = 1.0/493.15 - 1.0/490.0
a = 0.0088533*math.exp(4494*temp_ratio)
b = 2.226*math.exp(-1.0*8236*temp_ratio)
c = math.exp((120400/gas_const)*temp_ratio)
catalyst_den = 2500.0
iso_k1 = a*H_CO*H_H2
iso_k2 = b*H_CO

# compute auxiliary variables
N = int(r_part / delta_r) 
beta1 = (D1 * delta_t) / delta_r**2
beta2 = (D2 * delta_t) / delta_r**2

# construct production matrices
c_prev = numpy.ones([N,]) * c_0
c2_prev = numpy.ones([N,]) * c2_0
c_prod = numpy.ones([N,]) * c_0
c2_prod = numpy.ones([N,]) * c2_0
c_new = numpy.ones([N,]) * c_0
c2_new = numpy.ones([N,]) * c2_0

# N-R parameters
c_guess = numpy.ones([N,])
c_ite = numpy.ones([N,])
c_source = numpy.ones([N,])
chain_grow = numpy.ones([N,])
rate_CO = numpy.zeros([N,])
rate_H2 = numpy.zeros([N,])
dim_rate = numpy.zeros([N,])
conv_cri = 1.0

# construct arrays
r = numpy.linspace(delta_r / 2, r_part - delta_r / 2, num=N)
c_ae = numpy.zeros([N,])
c_aw = numpy.zeros([N,])
c_ap = numpy.zeros([N,])
c2_ae = numpy.zeros([N,])
c2_aw = numpy.zeros([N,])
c2_ap = numpy.zeros([N,])
A = numpy.zeros([N,N])
B = numpy.zeros([N,N])
C = numpy.zeros([N,N])

S_c1 = beta1 * (r_part**2 / r[N-1]**2)
S_c2 = beta2 * (r_part**2 / r[N-1]**2)

for i in range(0,N):
    if i > 0:
        c_aw[i] = beta1 * (0.5*(r[i-1]+r[i]))**2 / r[i]**2    # west side
        c2_aw[i] = beta2 * (0.5*(r[i-1]+r[i]))**2 / r[i]**2
    if i < N-1:
         c_ae[i] = beta1 * (0.5*(r[i+1]+r[i]))**2 / r[i]**2    # east side
         c2_ae[i] = beta2 * (0.5*(r[i+1]+r[i]))**2 / r[i]**2
    if i > 0 and i < N-1:
        c_ap[i] = 1 + c_aw[i] + c_ae[i]       # center
        c2_ap[i] = 1 + c2_aw[i] + c2_ae[i]

# construct matrices
for i in range(1,N-1):
    A[i,i] = c_ap[i]
    A[i,i-1] = -c_aw[i]
    A[i,i+1] = -c_ae[i]
    C[i,i] = c2_ap[i]
    C[i,i-1] = -c2_aw[i]
    C[i,i+1] = -c2_ae[i]

# these follow from the boundary conditions
A[0,0] = 1 + c_ae[0] 
A[0,1] = -c_ae[0] 
A[N-1,N-1] = 1 + c_aw[N-1] + (3.0*S_c1)
A[N-1,N-2] = -c_aw[N-1] - (0.333*S_c1)

C[0,0] = 1 + c2_ae[0] 
C[0,1] = -c2_ae[0] 
C[N-1,N-1] = 1 + c2_aw[N-1] + (3.0*S_c2)
C[N-1,N-2] = -c2_aw[N-1] - (0.333*S_c2)

D = deepcopy(A)
E = deepcopy(C)
c_ratio = 0.0
chain_length = 0.86
const1 = 0.0
numo3 = 0.0
deno3 = 0.0
chain_ave = 0.0
numo2 = 0.0
deno2 = 0.0

# populate solution vectors
for i in range(0,50000):
    for j in range(0,N):
        if (fts == True):
            c_ratio = c2_prev[j]/c_prev[j]
            const1 = c_ratio**1.76
            chain_grow[j] = 1.0/(1.0 + 0.0567*const1*c)
            numo3 = -1.0*catalyst_den*iso_k1*c_prev[j]*c2_prev[j]
            deno3 = (1.0 + iso_k2*c_prev[j])*(1.0 + iso_k2*c_prev[j])
            rate_CO[j] = numo3/deno3
            c_prod[j] = rate_CO[j]*delta_t
            numo2 = (-1.0*catalyst_den*(3.0 - chain_grow[j])*iso_k1*c_prev[j]*c2_prev[j])
            rate_H2[j] = numo2/deno3
            c2_prod[j] = rate_H2[j]*delta_t
        else :
            c_prod[j] = -1.0*k1*c_new[j]*delta_t
            c2_prod[j] = -1.0*k2*c2_new[j]*delta_t
    c_prod[N-1] += (2.666 * S_c1 * c_s)
    c_new = numpy.linalg.solve(A, c_prev + c_prod)
    c2_prod[N-1] += (2.666 * S_c2 * c2_s)
    c2_new = numpy.linalg.solve(C, c2_prev + c2_prod)
    print("Completed time-step %i" %i)
    if numpy.linalg.norm(c2_prev - c2_new,2) < 1e-7:
        print("Convergence reached after %i steps" % i)
        break
    c_prev = c_new
    c2_prev = c2_new
    
#calculate the mass flux throgh the catalyst
vol_flux1 = 0.0
vol_flux2 = 0.0
chain1 = 0.0
base_rate = (catalyst_den*iso_k1*c_s*c2_s)/((1.0 + iso_k2*c_s)*(1.0 + iso_k2*c_s))
temp_r = delta_r
for i in range(0,N):
    if (fts == True):
        numo3 = catalyst_den*iso_k1*c_new[i]*c2_new[i]
        deno3 = (1.0 + iso_k2*c_new[i])*(1.0 + iso_k2*c_new[i])
        rate_CO[i] = numo3/deno3
        vol_flux1 += ((4./3.)*math.pi*(temp_r**3 - (temp_r-delta_r)**3))*rate_CO[i]
        chain1 += ((4./3.)*math.pi*(temp_r**3 - (temp_r-delta_r)**3))*rate_CO[i]*chain_grow[i]
    else :
        vol_flux1 += ((4./3.)*math.pi*(temp_r**3 - (temp_r-delta_r)**3))*k1*c_new[i]
        vol_flux2 += ((4./3.)*math.pi*(temp_r**3 - (temp_r-delta_r)**3))*k2*c2_new[i]
    temp_r = temp_r+delta_r

#calculate effectiveness factor
if (fts == True):
    base_rate = (catalyst_den*iso_k1*c_0*c2_0)/((1.0 + iso_k2*c_0)*(1.0 + iso_k2*c_0))
    chain_ave = chain1/vol_flux1
    dim_rate = rate_CO/base_rate
    W_flux1 = (4./3.)*math.pi*r_part*r_part*r_part*base_rate
    eff_fac1 = vol_flux1/W_flux1
else :
    W_flux1 = (4./3.)*math.pi*r_part*r_part*r_part*k1*c_s
    eff_fac1 = vol_flux1/W_flux1
    W_flux2 = (4./3.)*math.pi*r_part*r_part*r_part*k2*c2_s
    eff_fac2 = vol_flux2/W_flux2
    eff_ana1 = (3./(thiele1*thiele1))*(thiele1*(1./math.tanh(thiele1))-1)
    Err1 = ((eff_ana1-eff_fac1)/eff_ana1)*100
    eff_ana2 = (3./(thiele2*thiele2))*(thiele2*(1./math.tanh(thiele2))-1)
    Err2 = ((eff_ana2-eff_fac2)/eff_ana2)*100


#construct analytical solution
if (fts == False):
    c_a1 = numpy.zeros([N,])
    c_a2 = numpy.zeros([N,])
    for i in range(1,N-1):
        c_a1[i] = c_s * (r_part / r[i]) * math.sinh(r[i]*math.sqrt(k1/D1)) / math.sinh(r_part * math.sqrt(k1/D1))
        c_a2[i] = c2_s * (r_part / r[i]) * math.sinh(r[i]*math.sqrt(k2/D2)) / math.sinh(r_part * math.sqrt(k2/D2))
    c_a1[N-1] = c_s
    c_a2[N-1] = c2_s
    c_a1[0] = c_a1[1]
    c_a2[0] = c_a2[1]

for p in range(0,N):
    #weight = r[p]/r_part
    dim_rate[p] = rate_CO[p]/base_rate

#printing answers
if (fts == True):
    print("Value of parameter a = %f" % a)
    print("Value of parameter b = %f" % b)
    print("Value of parameter k1 = %f" % iso_k1)
    print("Value of parameter k2 = %f" % iso_k2)
    print("Effectiveness Factor for species 1 = %f" % eff_fac1)
    print("Average chain length = %f" % chain_ave)
else :
    print("Thiele Modulus for species 1 = %f " % thiele1)
    print("Thiele Modulus for species 2 = %f " % thiele2)
    print("Effectiveness Factor for species 1 = %f" % eff_fac1)
    print("Analytical value effectiveness factor = %f" % eff_ana1)
    print("Error = %f" % Err1)
    print("Effectiveness Factor for species 2 = %f" % eff_fac2)
    print("Analytical value effectiveness factor = %f" % eff_ana2)
    print("Error = %f" % Err2)

f = open('reactor_profile.txt','w')
f.write(str(c_new))
f.write('\n')
f.write(str(c2_new))
f.write('\n')
f.write(str(chain_grow))
f.write('\n')
f.write(str(dim_rate))
f.close()

# plot results
plt.plot(r/r_part,c_new/c_s,'--o',label='CO')
plt.plot(r/r_part,c2_new/c2_s,'--o',label='H2')
if (fts == False):
    plt.plot(r/r_part,c_a1/c_s,'--o',label='CO-ana')
    plt.plot(r/r_part,c_a2/c2_s,'--o',label='H2-ana')
else :
    plt.plot(r/r_part,chain_grow,'--o',label='alpha')
    plt.plot(r/r_part,dim_rate,'--o',label='rate')
#plt.axis((0,0.01,0,2))
plt.legend(loc=3)
plt.show()

# post-processing 
if (fts == False):
    c_ex1 = c_s*(r_part/r)*numpy.sinh(thiele1*r/r_part)/math.sinh(thiele1)
    c_ex2 = c2_s*(r_part/r)*numpy.sinh(thiele2*r/r_part)/math.sinh(thiele2)
    rms1 = numpy.sqrt(numpy.mean((c_new - c_ex1)**2))/c_s
    rms2 = numpy.sqrt(numpy.mean((c2_new - c_ex2)**2))/c2_s
    print("RMS error of the profile: CO = %e, H2 = %e" % (rms1, rms2))
