# -*- coding: utf-8 -*-
"""
Created on Fri Apr 13 15:21:35 2018

@author: vchandra
"""

import numpy
import matplotlib.pyplot as plt
import math

# define variables
r_part = 1  #Radius of particle
delta_t = 0.01
delta_r = 0.05
D = 1
c_0 = 0
c_s = 1
k = 4.0
K_m = 10.0
c_b = 1.0

# compute auxiliary variables
N = int(r_part / delta_r) 
beta = (D * delta_t) / delta_r**2

# construct arrays
r = numpy.linspace(delta_r / 2, r_part - delta_r / 2, num=N)
ae = numpy.zeros([N,])
aw = numpy.zeros([N,])
ap = numpy.zeros([N,])
A = numpy.zeros([N,N])
for i in range(0,N):
    if i > 0:
        aw[i] = beta * (0.5*(r[i-1]+r[i]))**2 / r[i]**2    # west side
    if i < N-1:
         ae[i] = beta * (0.5*(r[i+1]+r[i]))**2 / r[i]**2    # east side
    if i > 0 and i < N-1:
        ap[i] = 1 + aw[i] + ae[i] + k*delta_t       # center

# construct matrices
for i in range(1,N-1):
    A[i,i] = ap[i]
    A[i,i-1] = -aw[i]
    A[i,i+1] = -ae[i]

# construct production matrices
c_prev = numpy.ones([N,]) * c_0
B = (K_m * delta_r)/D
S_c = beta * B * (r_part**2 / r[N-1]**2) 

# these follow from the boundary conditions
A[0,0] = 1 + k*delta_t + ae[0]
A[0,1] = -ae[0]
A[N-1,N-1] = 1 + k*delta_t + aw[N-1] + (1.5*S_c)
A[N-1,N-2] = -aw[N-1] - (0.5*S_c)

# populate solution vectors
for i in range(0,1000):
    c_prod = c_prev.copy()
    c_prod[N-1] += (S_c * c_s)
    c_new = numpy.linalg.solve(A, c_prod)
    if numpy.linalg.norm(c_prev - c_new,2) < 1e-9:
        print("Convergence reached after %i steps" % i)
        break
    c_prev = c_new

# construct analytical solution
Thiele = r_part*math.sqrt(k/D)
Biot = (K_m *r_part)/D
c_a = c_s*(r_part/r)*numpy.sinh(Thiele*r/r_part)/(math.sinh(Thiele) + (Thiele*math.cosh(Thiele) - math.sinh(Thiele))/Biot)

#calculate the volume integral
vol_flux = 0.0
temp_r = delta_r
for i in range(0,N):
    vol_flux += ((4./3.)*math.pi*(temp_r**3 - (temp_r-delta_r)**3))*k*c_new[i]
    temp_r = temp_r+delta_r

#calculate effectiveness factor
c_grad = (3*c_new[N-1]-(1./3.)*c_new[N-2]-(8./3.)*c_s)/delta_r
M_flux = -4*math.pi*r_part*r_part*D*c_grad
W_flux = (4./3.)*math.pi*r_part*r_part*r_part*k*c_s
eff_fac = vol_flux/W_flux

numer = (1/math.tanh(Thiele) - 1.0/Thiele)
denom = 1.0 + ((Thiele/(Biot))*numer)
eff_ana = (3/Thiele)*(numer/denom)
Acc = ((eff_ana-eff_fac)/eff_ana)*100

#printing answers
rms_err = numpy.sqrt(numpy.mean((c_new - c_a)**2))
print("RMS error of the profile = %e" % rms_err)
print("Thiele Modulus = %f " % Thiele)
print("Biot Number = %f" % Biot)
print("Numerical Effectiveness Factor = %f " % eff_fac)
print("Analytical Effectiveness Factor = %f" % eff_ana)
print("Error of effectiveness factor = %f " % Acc) 

# plot results
plt.plot(r,c_new,'--o',label='Numerical')
plt.plot(r,c_a,'--',label='Analytical')
plt.axis((0,1,0,1))
plt.legend(loc=4)
plt.show()
