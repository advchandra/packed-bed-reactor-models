# -*- coding: utf-8 -*-
"""
Created on Tue Mar 10 16:43:59 2020

@author: vchandra
"""

import numpy
import matplotlib.pyplot as plt
import math
from copy import copy, deepcopy

# define variables
#r_part = 7.5e-4  #Radius of particle
r_part = 1.5e-3
delta_t = 0.001
N = 30
delta_r = r_part/N
catalyst_den = 2500.0

#Boundary and Initial Values
c_s = 2.5
c2_s = 5.0
T_s = 490.0
c_0 = c_s
c2_0 = c2_s
T_0 = T_s

#Solid phase paramters
D1 = 1.85947e-7
D2 = 3.613e-7
T_D = 1.7
gas_const = 8.3145
#H_CO = 4.1905
#H_H2 = 3.8457
#H = 0.6
H = 1.52e+5
H_CO = 0.19615
H_H2 = 0.26992

#Fluid phase parameters
#vel = 0.4
vel = 0.12
rho_f = 1.0
Cp_f = 1500.0
visc_f = 4e-6
D1_f = 5.584e-7
D2_f = 1.085e-6
k_f = 0.16
porosity = 0.60
Re = (vel*2.0*r_part)/(visc_f)
Sc1 = visc_f/(rho_f*D1_f)
Sc2 = visc_f/(rho_f*D2_f)
Pr = (Cp_f*visc_f)/k_f
Sh1 = (7.0 - 10.0*(1.0-porosity) + 5.0*(1.0-porosity)*(1.0-porosity))*(1.0 + 0.7*(Re**0.2)*(Sc1**0.333)) + (1.33 - 2.4*(1.0-porosity) + 1.2*((1.0-porosity)**2.0))*(Re**0.7)*(Sc1**0.333)
Sh2 = (7.0 - 10.0*(1.0-porosity) + 5.0*(1.0-porosity)*(1.0-porosity))*(1.0 + 0.7*(Re**0.2)*(Sc2**0.333)) + (1.33 - 2.4*(1.0-porosity) + 1.2*((1.0-porosity)**2.0))*(Re**0.7)*(Sc2**0.333)
Nu = (7.0 - 10.0*(1.0-porosity) + 5.0*(1.0-porosity)*(1.0-porosity))*(1.0 + 0.7*(Re**0.2)*(Pr**0.333)) + (1.33 - 2.4*(1.0-porosity) + 1.2*((1.0-porosity)**2.0))*(Re**0.7)*(Pr**0.333)
Sh1 = 2.0 + 0.6*(Re**0.5)*(Sc1**0.333)
Sh2 = 2.0 + 0.6*(Re**0.5)*(Sc2**0.333)
Nu = 2.0 + 0.6*(Re**0.5)*(Pr**0.333)
K_m1 = (Sh1*D1_f)/(2.0*r_part)
K_m2 = (Sh2*D2_f)/(2.0*r_part)
h_f = (Nu*k_f)/(2.0*r_part)

# compute auxiliary variables 
beta1 = (D1 * delta_t) / delta_r**2
beta2 = (D2 * delta_t) / delta_r**2
gamma = (T_D * delta_t) / delta_r**2
Bi_m1 = (K_m1 * delta_r)/D1
Bi_m2 = (K_m2 * delta_r)/D2
Bi_T = (h_f * delta_r)/T_D

# construct production matrices
T_prev = numpy.ones([N,]) * T_0
T_prod = numpy.ones([N,]) * T_0
T_new = numpy.ones([N,]) * T_0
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
dim_rate = numpy.zeros([N,])
c_CO = numpy.zeros([N,])
c_H2 = numpy.zeros([N,])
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
#S_c1 = beta1 * (r_part**2 / r[N-1]**2)
S_c2 = beta2 * Bi_m2 * (r_part**2 / r[N-1]**2)
#S_c2 = beta2 * (r_part**2 / r[N-1]**2)
S_T = gamma * Bi_T * (r_part**2 / r[N-1]**2)
#S_T = gamma * (r_part**2 / r[N-1]**2)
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
#A[N-1,N-1] = 1 + c_aw[N-1] + (2.0*S_c1)
A[N-1,N-2] = -c_aw[N-1] - (0.333*S_c1)
#A[N-1,N-2] = -c_aw[N-1]

B[0,0] = 1 + T_ae[0] * 2
B[0,1] = -T_ae[0] * 2
B[N-1,N-1] = 1 + T_aw[N-1] + (1.333*S_T)
#B[N-1,N-1] = 1 + T_aw[N-1] + (2.0*S_T)
B[N-1,N-2] = -T_aw[N-1] - (0.333*S_T)
#B[N-1,N-2] = -T_aw[N-1] 

C[0,0] = 1 + c2_ae[0] 
C[0,1] = -c2_ae[0] 
C[N-1,N-1] = 1 + c2_aw[N-1] + (1.333*S_c2)
#C[N-1,N-1] = 1 + c2_aw[N-1] + (2.0*S_c2)
C[N-1,N-2] = -c2_aw[N-1] - (0.333*S_c2)
#C[N-1,N-2] = -c2_aw[N-1]

D = deepcopy(A)
E = deepcopy(C)
c_ratio = 0.0
chain_length = 0.86
const1 = 0.0
source1 = 0.0
rate1 = 0.0
rate2 = 0.0
rate3 = 0.0

def Calc_rate_a(T_ratio):
    absorp = 0.0088533*math.exp(4494.41*T_ratio)
    return absorp

def Calc_rate_b(T_ratio):
    Arr_coe = 2.226*math.exp(-1.0*8236.0*T_ratio)
    return Arr_coe

def Calc_rate_c(T_ratio):
    Arr_c = math.exp((120400.0/gas_const)*T_ratio)
    return Arr_c

# populate solution vectors
for i in range(0,6000):
    ctr = 0
    flag = False
    while (flag == False):
        ctr = ctr + 1
        c_guess = c_new
        for j in range(0,N):
            temp_ratio = 1.0/493.15 - 1.0/T_new[j]
            a = Calc_rate_a(temp_ratio)
            b = Calc_rate_b(temp_ratio)
            iso_k1 = a*H_CO*H_H2
            iso_k2 = b*H_CO
            den = (1.0 + iso_k2*c_guess[j])*(1.0 + iso_k2*c_guess[j])*(1.0 + iso_k2*c_guess[j])
            num = -2.0*catalyst_den*iso_k1*iso_k2*c2_new[j]*c_guess[j]*c_guess[j]
            source1 = num/den
            numo = (1.0 - iso_k2*iso_k2*c_guess[j]*c_guess[j])*catalyst_den*iso_k1*c2_new[j]
            rate1 = (numo/(den*(1.0 + iso_k2*c_guess[j])))
            c_prod[j] = source1*delta_t
            D[j,j] = A[j,j] + (rate1*delta_t)
        c_prod[N-1] += (S_c1 * c_s)
        c_new = numpy.linalg.solve(D, c_guess + c_prod)
        resi2 = numpy.absolute(c_new-c_guess)
        conv_cri = resi2.max()
        if (conv_cri < 1e-5):
            flag = True
    print "Newtown-Raphson iterations = %i" %ctr
    for p in range(0,N):
        temp_ratio = 1.0/493.15 - 1.0/T_new[p]
        a = Calc_rate_a(temp_ratio)
        b = Calc_rate_b(temp_ratio)
        c = Calc_rate_c(temp_ratio)
        iso_k1 = a*H_CO*H_H2
        iso_k2 = b*H_CO
        c_ratio = c2_new[p]/c_new[p]
        const1 = c_ratio**1.76
        chain_grow[p] = 1.0/(1.0 + 0.0567*const1*c)
        numo2 = catalyst_den*(3.0 - chain_grow[p])*iso_k1*c_new[p]
        rate2 = numo2/((1.0 + iso_k2*c_new[p])*(1.0 + iso_k2*c_new[p]))
        E[p,p] = C[p,p] + (rate2*delta_t)
    c2_prod = c2_prev
    c2_prod[N-1] += (S_c2 * c2_s)
    c2_new = numpy.linalg.solve(E, c2_prod)
    for q in range(0,N):
        temp_ratio = 1.0/493.15 - 1.0/T_new[q]
        a = Calc_rate_a(temp_ratio)
        b = Calc_rate_b(temp_ratio)
        c = Calc_rate_c(temp_ratio)
        iso_k1 = a*H_CO*H_H2
        iso_k2 = b*H_CO
        rate3 = (catalyst_den*iso_k1*c_new[q]*c2_new[q])/((1.0 + iso_k2*c_new[q])*(1.0 + iso_k2*c_new[q]))
        T_prod[q] = H * rate3 * delta_t
    T_right = T_prev
    T_prod[N-1] += (S_T * T_s)
    T_new = numpy.linalg.solve(B,T_right + T_prod)
    print "Completed time-step %i" %i
    if numpy.linalg.norm(c2_prev - c2_new,2) < 1e-6:
        print "Convergence reached after %i steps" % i
        break
    c_prev = c_new
    c2_prev = c2_new
    T_prev = T_new
    
#calculate the mass flux throgh the catalyst
vol_flux1 = 0.0
vol_flux2 = 0.0
catalyst_vol = 0.0
chain1 = 0.0
chain_ave = 0.0
numo3 = 0.0
deno3 = 0.0
selectivity = 0.0
temp_ratio = 1.0/493.15 - 1.0/490.0
a = 0.0088533*math.exp(4494*temp_ratio)
b = 2.226*math.exp(-1.0*8236*temp_ratio)
iso_k1 = a*H_CO*H_H2
iso_k2 = b*H_CO
base_rate = (catalyst_den*iso_k1*c_s*c2_s)/((1.0 + iso_k2*c_s)*(1.0 + iso_k2*c_s))
temp_r = delta_r
for i in range(0,N):
    temp_ratio = 1.0/493.15 - 1.0/T_new[i]
    a = Calc_rate_a(temp_ratio)
    b = Calc_rate_b(temp_ratio)
    iso_k1 = a*H_CO*H_H2
    iso_k2 = b*H_CO
    d = math.pow(chain_grow[i],4)
    numo3 = catalyst_den*iso_k1*c_new[i]*c2_new[i]
    deno3 = (1.0 + iso_k2*c_new[i])*(1.0 + iso_k2*c_new[i])
    rate_CO[i] = numo3/deno3
    vol_flux1 += ((4./3.)*math.pi*(temp_r**3 - (temp_r-delta_r)**3))*rate_CO[i]
    chain1 += ((4./3.)*math.pi*(temp_r**3 - (temp_r-delta_r)**3))*rate_CO[i]*chain_grow[i]
    selectivity += ((4./3.)*math.pi*(temp_r**3 - (temp_r-delta_r)**3))*rate_CO[i]*(d*(5.0 - 4.0*chain_grow[i]))
    catalyst_vol += ((4./3.)*math.pi*(temp_r**3 - (temp_r-delta_r)**3))
    temp_r = temp_r+delta_r

#for j in range(1,5):
#    p=j-1
#    selectivity += j*((1.0 - chain_ave)**2)*(chain_ave**p)

for i in range(0,N):
    weight = r[i]/r_part
    dim_rate[i] = (rate_CO[i]/base_rate)
    c_CO[i] = (c_new[i]/c_s)*weight
    c_H2[i] = (c2_new[i]/c2_s)*weight

#calculate effectiveness factor
W_flux1 = (4./3.)*math.pi*r_part*r_part*r_part*base_rate
eff_fac1 = vol_flux1/W_flux1
chain_ave = chain1/vol_flux1
Biot_mass1 = (K_m1*r_part)/D1
Biot_mass2 = (K_m2*r_part)/D2
Biot_heat = (h_f*r_part)/T_D
Prater = (c_s*H*D1)/(T_D*T_s)
sc5 = selectivity/vol_flux1
#sc5 = 1.0 - selectivity
r_total = (eff_fac1/catalyst_den)*base_rate

#printing answers
print "Effectiveness factor for species 1 = %f" % eff_fac1
print "Average chain length = %f" % chain_ave
print "Selectivity = %f" % sc5
print "Schmidt number CO = %f  Schmidt number H2 = %f Prandtl number = %f Prater number = %f" % (Sc1, Sc2, Pr, Prater) 
print("Sh_CO = %f Sh_H2 = %f Nu = %f Bi_CO = %f Bi_H2 = %f Bi_T = %f" %(Sh1, Sh2, Nu, Biot_mass1, Biot_mass2, Biot_heat))
print("MT1 = %f MT2 = %f HT = %f" %(K_m1, K_m2,h_f))

f = open('particle_profile.txt','w')
f.write(str(c_new))
f.write('\n')
f.write(str(c2_new))
f.write('\n')
f.write(str(chain_grow))
f.write('\n')
f.write(str(dim_rate))
f.write('\n')
f.write(str(T_new))
f.close()

# plot results
plt.plot(r/r_part,c_new/c_s,'--o',label='CO')
plt.plot(r/r_part,c2_new/c2_s,'--o',label='H2')
plt.plot(r/r_part,chain_grow,'--o',label='alpha')
plt.plot(r/r_part,dim_rate,'--o',label='rate')
#plt.plot(r/r_part,T_new/T_s,'--o',label='Temperature')
#plt.axis((0,0.01,0,2))
plt.legend(loc=3)
plt.show()