# -*- coding: utf-8 -*-
"""
Created on Mon Feb 25 18:28:28 2019

@author: vchandra
"""
import numpy
import matplotlib.pyplot as plt
import math
from copy import copy, deepcopy

# define reactor variables
length = 0.5      
radius = 0.075       
delta_t = 0.01
delta_x = 0.01
delta_r = 0.0025
porosity = 0.60
poro = 0.40
poro_min = 0.32
D_f = 1e-4
k_f = 1e-4

#define the input variables
vel = 0.333
T_0 = 0.0
c_0 = 0.0
T_in = 1.0
c_in = 1.0
T_wall = 1.0

# define the solid phase variables
r_part = 0.015
del_rs = 0.00075
T_s_init = 0.0
c_s_init = 0.0
D_s = 2e-5
k_s = 1e-3
Arr_num = 20.0
Prater = 0.02
H = (Prater*k_s*T_in)/(c_in*D_s)
thiele = 2.0
E_a = Arr_num * T_in
k_0 = (thiele**2 * D_s) / (r_part**2)
Arr_coeff = k_0 / (math.exp(-Arr_num))

# fluid phase auxiliary variables
M = int(length / delta_x)
R = int(radius / delta_r)

l = numpy.linspace(delta_x / 2, length - delta_x / 2, M)
r = numpy.linspace(delta_r / 2, radius - delta_r / 2, R)
r_s = numpy.linspace(0, radius - delta_r, R)
r_n = numpy.linspace(delta_r, radius, R)

D_rad = numpy.ones([R,]) * 0.001
k_rad = numpy.ones([R,]) * 0.007

#Empirical Values
Re = (vel*2.0*r_part)/(D_f)
Sh = (7 - 10*(1-porosity) + 5*(1-porosity)*(1-porosity))*(1 + 0.7*(Re**0.2)) + (1.33 - 2.4*(1-porosity) + 1.2*((1-porosity)**2))*(Re**0.7)
Nu_wall = 0.0
if Re<40.0:
    Nu_wall = 0.6*(Re**0.5)
else:
    Nu_wall = 0.2*(Re**0.8)
h_wall = (Nu_wall*k_f)/(2.0*r_part)
D_ax = 0.73*D_f + (0.5*vel*2.0*r_part)/(1+(9.7*D_f)/(vel*2*r_part))
T_ax = D_ax
K_m = (Sh*D_f)/(2.0*r_part)
h_f = (Sh*k_f)/(2.0*r_part)

print("Isothermal Rate Constant = %f  Thiele Modulus = %f Arrhenius coefficient = %f" % (k_0, thiele, Arr_coeff)) 
print("Reynolds = %f Sherwood = %f htc/mtc = %f wall_nusselt = %f wall_htc = %f" %(Re,Sh,h_f,Nu_wall,h_wall))

rad_poro = numpy.zeros([R,])
rad_z = (radius-r)/(r_part) - 1.0
C1 = numpy.square(rad_z)
C2 = numpy.cos(rad_z*(math.pi/0.876))
C3 = numpy.exp(-rad_z/4.0)

#Martin (1977) correlation for radial porosity distribution
for i in range(0,R):
    if rad_z[i] < 0:
        rad_poro[i] = poro_min + (1.0 - poro_min)*C1[i]
    else:
        rad_poro[i] = poro + (poro_min-poro)*C3[i]*C2[i]
#Zehner-Schlunder correlation for radial dispersion
Z_S = 1.25 * numpy.power((1.0-rad_poro)/rad_poro, 1.111)
k_1 = 1.0 - (k_f*Z_S)/k_s
k_2 = Z_S * (1.0 - k_f/k_s)
k_3 = numpy.square(k_1)
k_4 = numpy.log(k_s/(k_f*Z_S))
k_5 = (Z_S + 1.0)/2.0
k_6 = (Z_S - 1.0)/k_1
k_7 = (2.0/k_1) * ((k_2 * k_4)/k_3 - k_5 - k_6)
k_8 = numpy.sqrt(1.0 - rad_poro)
k_stagnant = k_7 * k_8
k_9 = (0.08765*2.0*r_part*vel)/k_f
k_10 = 1.0 - numpy.sqrt(1.0 - rad_poro)
k_eff = k_10 + k_stagnant + k_9

#k_rad = k_eff * k_f  #Radial thermal dispersion coefficient
#D_rad = (vel*2.0*r_part)/8.0

D_radial = k_10*D_f + D_rad 
k_radial = k_rad
D_radial = D_rad

#Discretization variables
alpha = (vel * delta_t)/(delta_x)
beta_c = (D_ax * delta_t) / (delta_x**2)
beta_T = (T_ax * delta_t) / (delta_x**2)
a_wall = (radius * delta_t * h_wall)/(r[R-1] * delta_r)
nodes = M*R
print("M = %i R = %i, Nodes (M*R) %i"%(M,R,nodes))

#solid phase auxiliary variables
N = int(r_part / del_rs)
n = numpy.linspace(del_rs/2, r_part - del_rs/2, N)
beta_cs = (D_s * delta_t) / del_rs**2
gamma_Ts = (k_s * delta_t) / del_rs**2
Bi_m = (K_m * del_rs)/D_s
Bi_T = (h_f * del_rs)/k_s
mu = (porosity*K_m)*(3.0/r_part)

# construct fluid phase arrays
T_f_ap = numpy.ones([nodes,])
T_f_ae = numpy.zeros([nodes,])
T_f_aw = numpy.zeros([nodes,])
T_f_an = numpy.zeros([nodes,])
T_f_as = numpy.zeros([nodes,])
T_f_bc = numpy.zeros([nodes,])

c_f_ap = numpy.ones([nodes,])
c_f_ae = numpy.zeros([nodes,])
c_f_aw = numpy.zeros([nodes,])
c_f_an = numpy.zeros([nodes,])
c_f_as = numpy.zeros([nodes,])
c_f_bc = numpy.zeros([nodes,])

A = numpy.zeros([nodes,nodes])
B = numpy.zeros([nodes,nodes])

#construct the solid phase arrays
cs_ae = numpy.zeros([N,])
cs_aw = numpy.zeros([N,])
cs_ap = numpy.zeros([N,])

Ts_ae = numpy.zeros([N,])
Ts_aw = numpy.zeros([N,])
Ts_ap = numpy.zeros([N,])

C = numpy.zeros([N,N])
D = numpy.zeros([N,N])
S_c = beta_cs * Bi_m * (r_part**2 / n[N-1]**2)
S_T = gamma_Ts * Bi_T * (r_part**2 / n[N-1]**2)

#fill the neighboring coefficients for fluid phase
CV = 0
for i in range(0,R):
    for j in range(0,M):
        T_f_aw[CV] = alpha + beta_T
        T_f_ae[CV] = beta_T
        T_f_as[CV] = (k_radial[i] * delta_t * r_s[i])/(delta_r**2 * r[i])
        T_f_an[CV] = (k_radial[i] * delta_t * r_n[i])/(delta_r**2 * r[i])
        c_f_aw[CV] = alpha + beta_c
        c_f_ae[CV] = beta_c
        c_f_as[CV] = (D_radial[i] * delta_t * r_s[i])/(delta_r**2 * r[i])
        c_f_an[CV] = (D_radial[i] * delta_t * r_s[i])/(delta_r**2 * r[i])
        if i > 0 and i < R-1:
            T_f_ap[CV] = T_f_ap[CV] + T_f_an[CV] + T_f_as[CV]
            c_f_ap[CV] = c_f_ap[CV] + c_f_an[CV] + c_f_as[CV]
        if j > 0 and j < M-1:
            T_f_ap[CV] = T_f_ap[CV] + T_f_aw[CV] + T_f_ae[CV]
            c_f_ap[CV] = c_f_ap[CV] + c_f_aw[CV] + c_f_ae[CV]
        if j == 0:
            T_f_ap[CV] = T_f_ap[CV] + T_f_aw[CV] + 2.0*beta_T
            T_f_bc[CV] = T_f_bc[CV] + T_f_aw[CV]*T_in + beta_T*T_in
            c_f_ap[CV] = c_f_ap[CV] + c_f_aw[CV] + 2.0*beta_c
            c_f_bc[CV] = c_f_bc[CV] + c_f_aw[CV]*c_in + beta_c*c_in
        if j == M-1:
            T_f_ap[CV] = T_f_ap[CV] + T_f_aw[CV]
            c_f_ap[CV] = c_f_ap[CV] + c_f_aw[CV]
        if i == 0:
            T_f_ap[CV] = T_f_ap[CV] + T_f_an[CV]
            c_f_ap[CV] = c_f_ap[CV] + c_f_an[CV]
        if i == R-1:
            T_f_ap[CV] = T_f_ap[CV] + T_f_as[CV] + 1.333*a_wall
            T_f_as[CV] = T_f_as[CV] + 0.333*a_wall
            T_f_bc[CV] = T_f_bc[CV] + a_wall*T_wall
            c_f_ap[CV] = c_f_ap[CV] + c_f_as[CV]
        CV = CV + 1

# construct the fluid phase matrices
CV = 0
for i in range(0,R):
    for j in range(0,M):
        A[CV,CV] = T_f_ap[CV]
        B[CV,CV] = c_f_ap[CV]
        if j > 0:
            A[CV,CV-1] = -T_f_aw[CV]
            B[CV,CV-1] = -c_f_aw[CV]
        if j < M-1:
            A[CV,CV+1] = -T_f_ae[CV]
            B[CV,CV+1] = -c_f_ae[CV]
        if i > 0:
            A[CV,CV-M] = -T_f_as[CV]
            B[CV,CV-M] = -c_f_as[CV]
        if i < R-1:
            A[CV,CV+M] = -T_f_an[CV]
            B[CV,CV+M] = -c_f_an[CV]
        CV = CV+1

#fill the solid phase coefficients
for i in range(0,N):
    if i > 0:
        cs_aw[i] = beta_cs * (0.5*(n[i-1]+n[i]))**2 / n[i]**2    # west side
        Ts_aw[i] = gamma_Ts * (0.5*(n[i-1]+n[i]))**2 / n[i]**2 
    if i < N-1:
         cs_ae[i] = beta_cs * (0.5*(n[i+1]+n[i]))**2 / n[i]**2    # east side
         Ts_ae[i] = gamma_Ts * (0.5*(n[i+1]+n[i]))**2 / n[i]**2 
    if i > 0 and i < N-1:
        cs_ap[i] = 1 + cs_aw[i] + cs_ae[i]       # center
        Ts_ap[i] = 1 + Ts_aw[i] + Ts_ae[i]

#fill the solid phase matrix
for i in range(1,N-1):
    C[i,i] = cs_ap[i]
    C[i,i-1] = -cs_aw[i]
    C[i,i+1] = -cs_ae[i]
    D[i,i] = Ts_ap[i]
    D[i,i-1] = -Ts_aw[i]
    D[i,i+1] = -Ts_ae[i]

C[0,0] = 1 + cs_ae[0]
C[0,1] = -cs_ae[0]
C[N-1,N-1] = 1 + cs_aw[N-1] + (1.333*S_c)
C[N-1,N-2] = -cs_aw[N-1] - (0.333*S_c)

D[0,0] = 1 + Ts_ae[0]
D[0,1] = -Ts_ae[0]
D[N-1,N-1] = 1 + Ts_aw[N-1] + (1.333*S_T)
D[N-1,N-2] = -Ts_aw[N-1] - (0.333*S_T)

# create fluid phase production matrices
c_f_prev = numpy.ones([nodes,]) * c_0
T_f_prev = numpy.ones([nodes,]) * T_0
c_prod = numpy.ones([nodes,])
T_prod = numpy.ones([nodes,])
c_Sc = numpy.ones([nodes,])
T_Sc = numpy.ones([nodes,])
c_new = numpy.ones([nodes,]) * c_0
T_new = numpy.ones([nodes,]) * T_0

Temp = numpy.zeros([R,M])
Conc = numpy.zeros([R,M])
bulk_T = numpy.zeros([M,])
bulk_C = numpy.zeros([M,])

#create solid phase matrices
Ts_prev = numpy.ones([N,nodes]) *T_s_init
cs_prev = numpy.ones([N,nodes]) * c_s_init
Ts_latest = numpy.ones([N,nodes]) * T_s_init
cs_latest = numpy.ones([N,nodes]) * c_s_init
k = numpy.ones([N,nodes]) * k_0

T_right = numpy.zeros([N,])
cs_prod = numpy.ones([N,])
Ts_prod = numpy.ones([N,])
cs_new = numpy.ones([N,])
Ts_new = numpy.ones([N,])
eff_factor = numpy.ones([nodes,])

E = deepcopy(C)
F = deepcopy(B)

def calc_effectiveness():
    eff_fac = numpy.zeros([nodes,])
    for i in range(0,nodes):
        c_Sc[i] = mu*delta_t*(1.3333*cs_latest[N-1,i] - 0.333*cs_latest[N-2,i])
        T_Sc[i] = (-3.0*delta_t)*(porosity/r_part)*h_f*(T_new[i] - 1.3333*Ts_latest[N-1,i] + 0.333*Ts_latest[N-2,i])
    return eff_fac

# populate solution vectors
for i in range(0,100000):
    #solid phase solver
    k = Arr_coeff * numpy.exp(-E_a/Ts_prev)
    for j in range(0,nodes):
        for p in range(0,N):
            E[p,p] = C[p,p] + (k[p,j] * delta_t)
            T_right[p] = Ts_prev[p,j]
        cs_prod = cs_prev[:,j]
        cs_prod[N-1] += (S_c * c_new[j])
        cs_new = numpy.linalg.solve(E, cs_prod) #solving the solid phase C
        Ts_prod = H * k[:,j] * cs_new * delta_t
        Ts_prod[N-1] += (S_T * T_new[j])
        Ts_new = numpy.linalg.solve(D,T_right + Ts_prod)    #solving solid phase T
        cs_latest[:,j] = cs_new[:]
        Ts_latest[:,j] = Ts_new[:]
    cs_prev = cs_latest
    Ts_prev = Ts_latest
    eff_factor = calc_effectiveness()  
    for j in range(0,nodes):
        F[j,j] = B[j,j] + (mu*delta_t)
        c_prod[j] = c_f_prev[j] + c_f_bc[j] + c_Sc[j]
        T_prod[j] = T_f_prev[j] + T_f_bc[j] + T_Sc[j]
    c_new = numpy.linalg.solve(F, c_prod)
    T_new = numpy.linalg.solve(A, T_prod)
    print("Completed time-step %i" %i)
    if numpy.linalg.norm(T_f_prev - T_new,2) < 1e-4:
        print("Convergence reached after %i steps" %i)
        break
    c_f_prev = c_new
    T_f_prev = T_new

#Generate the solution matrix
CV = 0
for i in range(0,R):
    for j in range(0,M):
        Temp[i,j] = T_new[CV]
        Conc[i,j] = c_new[CV]
        bulk_T[j] = bulk_T[j] + Temp[i,j]
        bulk_C[j] = bulk_C[j] + Conc[i,j]
        CV = CV+1
bulk_T = bulk_T/R
bulk_C = bulk_C/R
# plot results
#plt.plot(r,Temp[:,1],'--o',label='first')
#plt.plot(r,Temp[:,10],'--',label='middle')
#plt.plot(r,Temp[:,M-1],'-x',label='last')
#plt.plot(l,Temp[1,:],'--o',label='first')
#plt.plot(l,Temp[10,:],'--',label='middle')
#plt.plot(l,Temp[R-1,:],'-x',label='last')
plt.plot(l,bulk_T,'--',label='T - bulk')
#plt.plot(l,bulk_C,'--',label='C - bulk')
#plt.axis((0,1,0,1))
plt.legend(loc=4)
plt.show()
f = open('cyl2D_temp.txt','w')
f.write(str(Temp[10,:]))
f.close()
f = open('cyl2D_conc.txt','w')
f.write(str(Conc[10,:]))
f.close()
f = open('Matrix_A.txt','w')
for i in range(0,nodes):
	f.write(str(A[i,1]))
	f.write("\n")
f.close()

