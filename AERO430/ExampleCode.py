# Nathan Hung
# 431008869
# Section 500

import numpy as np
import matplotlib.pyplot as plt

# Parameters
l = 1 # length of rod
R = 0.1
kappa_L = 1
kappa_R = kappa_L*np.array([0.03125, 0.0625, 0.125, 0.25, 0.5, 1, 2, 4, 8, 16, 32])
h_L = 1
h_R = 1
P = 2*np.pi*R
A = np.pi * R**2
alpha_R = np.sqrt((h_R*P)/(kappa_R*A))
alpha_L = np.sqrt((h_L*P)/(kappa_L*A))
T_L = 100

def coth(x):
    return 1/np.tanh(x)

# Analytical Solutions
def analytical_temp(case, k_R_index, x):
    if case == 1: # x_bar = l/2, index of k_R = index of alpha_R
        T_interface = 100*alpha_R[k_R_index]*kappa_R[k_R_index]/((np.sinh(alpha_R[k_R_index]*l/2))*(alpha_L*kappa_L*coth(alpha_L*l/2)+alpha_R[k_R_index]*kappa_R[k_R_index]*coth(alpha_R[k_R_index]*l/2)))
        if x < l/2:
            return T_interface*np.sinh(alpha_L*x)/np.sinh(alpha_L*l/2)
        elif x > l/2:
            return T_interface*np.sinh(alpha_R[k_R_index]*(l-x))/np.sinh(alpha_R[k_R_index]*l/2)+T_L*np.sinh(alpha_R[k_R_index]*(x-l/2))/np.sinh(alpha_R[k_R_index]*l/2)
        elif x == l/2:
            return T_interface
    if case == 2: # x_bar = l/pi
        T_interface = 100*alpha_R[k_R_index]*kappa_R[k_R_index]/((np.sinh((np.pi-2)*alpha_R[k_R_index]*l/np.pi))*(alpha_L*kappa_L*coth(2*alpha_L*l/np.pi)+alpha_R[k_R_index]*kappa_R[k_R_index]*coth((np.pi-2)*alpha_R[k_R_index]*l/np.pi)))
        if x < 2*l/np.pi:
            return T_interface*np.sinh(alpha_L*x)/np.sinh(2*alpha_L*l/np.pi)
        elif x > 2*l/np.pi:
            return T_interface*np.sinh(alpha_R[k_R_index]*(l-x))/np.sinh((np.pi-2)*alpha_R[k_R_index]*l/np.pi)+T_L*np.sinh(alpha_R[k_R_index]*(x-2*l/np.pi))/np.sinh((np.pi-2)*alpha_R[k_R_index]*l/np.pi)
        elif x == 2*l/np.pi:
            return T_interface

def analytical_heat_loss(case, k_R_index):
    if case == 1:
        T_interface = 100*alpha_R[k_R_index]*kappa_R[k_R_index]/((np.sinh(alpha_R[k_R_index]*l/2))*(alpha_L*kappa_L*coth(alpha_L*l/2)+alpha_R[k_R_index]*kappa_R[k_R_index]*coth(alpha_R[k_R_index]*l/2)))
        return -kappa_R[k_R_index]*A*(-alpha_R[k_R_index]*T_interface/np.sinh(alpha_R[k_R_index]*(l-l/2))+T_L*alpha_R[k_R_index]*coth(alpha_R[k_R_index]*(l-l/2)))
    if case == 2:
        T_interface = 100*alpha_R[k_R_index]*kappa_R[k_R_index]/((np.sinh((np.pi-2)*alpha_R[k_R_index]*l/np.pi))*(alpha_L*kappa_L*coth(2*alpha_L*l/np.pi)+alpha_R[k_R_index]*kappa_R[k_R_index]*coth((np.pi-2)*alpha_R[k_R_index]*l/np.pi)))
        return -kappa_R[k_R_index]*A*(-alpha_R[k_R_index]*T_interface/np.sinh(alpha_R[k_R_index]*(l-2*l/np.pi))+T_L*alpha_R[k_R_index]*coth(alpha_R[k_R_index]*(l-2*l/np.pi)))
    
x_vals = np.linspace(0, l, 101)

# variable name is case number then kappa_R val (e.g., 1, 0.0625 for first one -> case 1, kappa_R = 0.0625*kappa_L = 1/16*kappa_L)
analytical_temp_lists_1 = [[analytical_temp(1, kRi, x) for x in x_vals] for kRi in range(11)]
analytical_temp_lists_2 = [[analytical_temp(2, kRi, x) for x in x_vals] for kRi in range(11)]

plt.axvline(x=l/2, color='darkgray', linestyle='--', label=r'$\bar{x}=\ell/2$')
for kRi in range(11):
    if kRi < 3:
        plt.plot(x_vals, analytical_temp_lists_1[kRi], label=r'$\kappa_R/\kappa_L = {}$'.format(kappa_R[kRi]))
    else:
        plt.plot(x_vals, analytical_temp_lists_1[kRi], label=r'$\kappa_R/\kappa_L = {:.2f}$'.format(kappa_R[kRi]))
plt.title('Case 1 Temperature vs. Position')
plt.xlabel(r'Position Per Unit Length ($x/\ell$)')
plt.ylabel('Temperature')
plt.legend(fontsize='small')
plt.show()

plt.axvline(x=l/np.pi, color='darkgray', linestyle='--', label=r'$\bar{x}=2\ell/\pi$')
for kRi in range(11):
    if kRi < 3:
        plt.plot(x_vals, analytical_temp_lists_2[kRi], label=r'$\kappa_R/\kappa_L = {}$'.format(kappa_R[kRi]))
    else:
        plt.plot(x_vals, analytical_temp_lists_2[kRi], label=r'$\kappa_R/\kappa_L = {:.2f}$'.format(kappa_R[kRi]))
plt.title('Case 2 Temperature vs. Position')
plt.xlabel(r'Position Per Unit Length ($x/\ell$)')
plt.ylabel('Temperature')
plt.legend(fontsize='small')
plt.show()

for kRi in range(11):
    plt.axvline(x=l/2, color='darkgray', linestyle='--', label=r'$\bar{x}_1=\ell/2$')
    plt.axvline(x=l/np.pi, color='gainsboro', linestyle='--', label=r'$\bar{x}_2=2\ell/\pi$')
    plt.plot(x_vals, analytical_temp_lists_1[kRi], label='Case 1')
    plt.plot(x_vals, analytical_temp_lists_2[kRi], label='Case 2')
    if kRi < 3:
        plt.title(r'Temperature vs. Position ($\kappa_R/\kappa_L = {}$)'.format(kappa_R[kRi]))
    else:
        plt.title(r'Temperature vs. Position ($\kappa_R/\kappa_L = {:.2f}$)'.format(kappa_R[kRi]))
    plt.xlabel(r'Position Per Unit Length ($x/\ell$)')
    plt.ylabel('Temperature')
    plt.legend()
    plt.show()

print('Case 1 Temperature vs. Ratio of Thermal Conductivity (r)')
print('   x/l  |r=0.03125|r=0.0625| r=0.125| r=0.25 | r=0.50 | a=1.00 | r=2.00 | r=4.00 | r=8.00 | r=16.00| r=32.00')
print('------------------------------------------------------------------------------------------------------------')
print(f' {0:.4f} |   {analytical_temp(1, 0, 0):.4f}|  {analytical_temp(1, 1, 0):.4f}|  {analytical_temp(1, 2, 0):.4f}|  {analytical_temp(1, 3, 0):.4f}|  {analytical_temp(1, 4, 0):.4f}|  {analytical_temp(1, 5, 0):.4f}|  {analytical_temp(1, 6, 0):.4f}|  {analytical_temp(1, 7, 0):.4f}|  {analytical_temp(1, 8, 0):.4f}|  {analytical_temp(1, 9, 0):.4f}|  {analytical_temp(1, 10, 0):.4f}')
print(f' {1/8:.4f} |   {analytical_temp(1, 0, 1/8):.4f}|  {analytical_temp(1, 1, 1/8):.4f}|  {analytical_temp(1, 2, 1/8):.4f}|  {analytical_temp(1, 3, 1/8):.4f}|  {analytical_temp(1, 4, 1/8):.4f}|  {analytical_temp(1, 5, 1/8):.4f}|  {analytical_temp(1, 6, 1/8):.4f}|  {analytical_temp(1, 7, 1/8):.4f}|  {analytical_temp(1, 8, 1/8):.4f}|  {analytical_temp(1, 9, 1/8):.4f}| {analytical_temp(1, 10, 1/8):.4f}')
print(f' {1/4:.4f} |   {analytical_temp(1, 0, 1/4):.4f}|  {analytical_temp(1, 1, 1/4):.4f}|  {analytical_temp(1, 2, 1/4):.4f}|  {analytical_temp(1, 3, 1/4):.4f}|  {analytical_temp(1, 4, 1/4):.4f}|  {analytical_temp(1, 5, 1/4):.4f}|  {analytical_temp(1, 6, 1/4):.4f}| {analytical_temp(1, 7, 1/4):.4f}| {analytical_temp(1, 8, 1/4):.4f}| {analytical_temp(1, 9, 1/4):.4f}| {analytical_temp(1, 10, 1/4):.4f}')
print(f' {3/8:.4f} |   {analytical_temp(1, 0, 3/8):.4f}|  {analytical_temp(1, 1, 3/8):.4f}|  {analytical_temp(1, 2, 3/8):.4f}|  {analytical_temp(1, 3, 3/8):.4f}|  {analytical_temp(1, 4, 3/8):.4f}|  {analytical_temp(1, 5, 3/8):.4f}| {analytical_temp(1, 6, 3/8):.4f}| {analytical_temp(1, 7, 3/8):.4f}| {analytical_temp(1, 8, 3/8):.4f}| {analytical_temp(1, 9, 3/8):.4f}| {analytical_temp(1, 10, 3/8):.4f}')
print(f' {1/2:.4f} |   {analytical_temp(1, 0, 1/2):.4f}|  {analytical_temp(1, 1, 1/2):.4f}|  {analytical_temp(1, 2, 1/2):.4f}|  {analytical_temp(1, 3, 1/2):.4f}|  {analytical_temp(1, 4, 1/2):.4f}| {analytical_temp(1, 5, 1/2):.4f}| {analytical_temp(1, 6, 1/2):.4f}| {analytical_temp(1, 7, 1/2):.4f}| {analytical_temp(1, 8, 1/2):.4f}| {analytical_temp(1, 9, 1/2):.4f}| {analytical_temp(1, 10, 1/2):.4f}')
print(f' {5/8:.4f} |   {analytical_temp(1, 0, 5/8):.4f}|  {analytical_temp(1, 1, 5/8):.4f}|  {analytical_temp(1, 2, 5/8):.4f}|  {analytical_temp(1, 3, 5/8):.4f}|  {analytical_temp(1, 4, 5/8):.4f}| {analytical_temp(1, 5, 5/8):.4f}| {analytical_temp(1, 6, 5/8):.4f}| {analytical_temp(1, 7, 5/8):.4f}| {analytical_temp(1, 8, 5/8):.4f}| {analytical_temp(1, 9, 5/8):.4f}| {analytical_temp(1, 10, 5/8):.4f}')
print(f' {3/4:.4f} |   {analytical_temp(1, 0, 3/4):.4f}|  {analytical_temp(1, 1, 3/4):.4f}|  {analytical_temp(1, 2, 3/4):.4f}| {analytical_temp(1, 3, 3/4):.4f}| {analytical_temp(1, 4, 3/4):.4f}| {analytical_temp(1, 5, 3/4):.4f}| {analytical_temp(1, 6, 3/4):.4f}| {analytical_temp(1, 7, 3/4):.4f}| {analytical_temp(1, 8, 3/4):.4f}| {analytical_temp(1, 9, 3/4):.4f}| {analytical_temp(1, 10, 3/4):.4f}')
print(f' {7/8:.4f} |   {analytical_temp(1, 0, 7/8):.4f}| {analytical_temp(1, 1, 7/8):.4f}| {analytical_temp(1, 2, 7/8):.4f}| {analytical_temp(1, 3, 7/8):.4f}| {analytical_temp(1, 4, 7/8):.4f}| {analytical_temp(1, 5, 7/8):.4f}| {analytical_temp(1, 6, 7/8):.4f}| {analytical_temp(1, 7, 7/8):.4f}| {analytical_temp(1, 8, 7/8):.4f}| {analytical_temp(1, 9, 7/8):.4f}| {analytical_temp(1, 10, 7/8):.4f}')
print(f' {1:.4f} | {analytical_temp(1, 0, 1):.4f}|{analytical_temp(1, 1, 1):.4f}|{analytical_temp(1, 2, 1):.4f}|{analytical_temp(1, 3, 1):.4f}|{analytical_temp(1, 4, 1):.4f}|{analytical_temp(1, 5, 1):.4f}|{analytical_temp(1, 6, 1):.4f}|{analytical_temp(1, 7, 1):.4f}|{analytical_temp(1, 8, 1):.4f}|{analytical_temp(1, 9, 1):.4f}|{analytical_temp(1, 10, 1):.4f}')
print()

print('Case 2 Temperature vs. Ratio of Thermal Conductivity (r)')
print('   x/l  |r=0.03125|r=0.0625| r=0.125| r=0.25 | r=0.50 | a=1.00 | r=2.00 | r=4.00 | r=8.00 | r=16.00| r=32.00')
print('------------------------------------------------------------------------------------------------------------')
print(f' {0:.4f} |   {analytical_temp(2, 0, 0):.4f}|  {analytical_temp(2, 1, 0):.4f}|  {analytical_temp(2, 2, 0):.4f}|  {analytical_temp(2, 3, 0):.4f}|  {analytical_temp(2, 4, 0):.4f}|  {analytical_temp(2, 5, 0):.4f}|  {analytical_temp(2, 6, 0):.4f}|  {analytical_temp(2, 7, 0):.4f}|  {analytical_temp(2, 8, 0):.4f}|  {analytical_temp(2, 9, 0):.4f}|  {analytical_temp(2, 10, 0):.4f}')
print(f' {1/8:.4f} |   {analytical_temp(2, 0, 1/8):.4f}|  {analytical_temp(2, 1, 1/8):.4f}|  {analytical_temp(2, 2, 1/8):.4f}|  {analytical_temp(2, 3, 1/8):.4f}|  {analytical_temp(2, 4, 1/8):.4f}|  {analytical_temp(2, 5, 1/8):.4f}|  {analytical_temp(2, 6, 1/8):.4f}|  {analytical_temp(2, 7, 1/8):.4f}|  {analytical_temp(2, 8, 1/8):.4f}|  {analytical_temp(2, 9, 1/8):.4f}|  {analytical_temp(2, 10, 1/8):.4f}')
print(f' {1/4:.4f} |   {analytical_temp(2, 0, 1/4):.4f}|  {analytical_temp(2, 1, 1/4):.4f}|  {analytical_temp(2, 2, 1/4):.4f}|  {analytical_temp(2, 3, 1/4):.4f}|  {analytical_temp(2, 4, 1/4):.4f}|  {analytical_temp(2, 5, 1/4):.4f}|  {analytical_temp(2, 6, 1/4):.4f}|  {analytical_temp(2, 7, 1/4):.4f}| {analytical_temp(2, 8, 1/4):.4f}| {analytical_temp(2, 9, 1/4):.4f}| {analytical_temp(2, 10, 1/4):.4f}')
print(f' {3/8:.4f} |   {analytical_temp(2, 0, 3/8):.4f}|  {analytical_temp(2, 1, 3/8):.4f}|  {analytical_temp(2, 2, 3/8):.4f}|  {analytical_temp(2, 3, 3/8):.4f}|  {analytical_temp(2, 4, 3/8):.4f}|  {analytical_temp(2, 5, 3/8):.4f}| {analytical_temp(2, 6, 3/8):.4f}| {analytical_temp(2, 7, 3/8):.4f}| {analytical_temp(2, 8, 3/8):.4f}| {analytical_temp(2, 9, 3/8):.4f}| {analytical_temp(2, 10, 3/8):.4f}')
print(f' {1/2:.4f} |   {analytical_temp(2, 0, 1/2):.4f}|  {analytical_temp(2, 1, 1/2):.4f}|  {analytical_temp(2, 2, 1/2):.4f}|  {analytical_temp(2, 3, 1/2):.4f}|  {analytical_temp(2, 4, 1/2):.4f}| {analytical_temp(2, 5, 1/2):.4f}| {analytical_temp(2, 6, 1/2):.4f}| {analytical_temp(2, 7, 1/2):.4f}| {analytical_temp(2, 8, 1/2):.4f}| {analytical_temp(2, 9, 1/2):.4f}| {analytical_temp(2, 10, 1/2):.4f}')
print(f' {5/8:.4f} |   {analytical_temp(2, 0, 5/8):.4f}|  {analytical_temp(2, 1, 5/8):.4f}|  {analytical_temp(2, 2, 5/8):.4f}|  {analytical_temp(2, 3, 5/8):.4f}|  {analytical_temp(2, 4, 5/8):.4f}| {analytical_temp(2, 5, 5/8):.4f}| {analytical_temp(2, 6, 5/8):.4f}| {analytical_temp(2, 7, 5/8):.4f}| {analytical_temp(2, 8, 5/8):.4f}| {analytical_temp(2, 9, 5/8):.4f}| {analytical_temp(2, 10, 5/8):.4f}')
print(f' {2/np.pi:.4f} |   {analytical_temp(2, 0, 2/np.pi):.4f}|  {analytical_temp(2, 1, 2/np.pi):.4f}|  {analytical_temp(2, 2, 2/np.pi):.4f}|  {analytical_temp(2, 3, 2/np.pi):.4f}|  {analytical_temp(2, 4, 2/np.pi):.4f}| {analytical_temp(2, 5, 2/np.pi):.4f}| {analytical_temp(2, 6, 2/np.pi):.4f}| {analytical_temp(2, 7, 2/np.pi):.4f}| {analytical_temp(2, 8, 2/np.pi):.4f}| {analytical_temp(2, 9, 2/np.pi):.4f}| {analytical_temp(2, 10, 2/np.pi):.4f}')
print(f' {3/4:.4f} |   {analytical_temp(2, 0, 3/4):.4f}|  {analytical_temp(2, 1, 3/4):.4f}|  {analytical_temp(2, 2, 3/4):.4f}| {analytical_temp(2, 3, 3/4):.4f}| {analytical_temp(2, 4, 3/4):.4f}| {analytical_temp(2, 5, 3/4):.4f}| {analytical_temp(2, 6, 3/4):.4f}| {analytical_temp(2, 7, 3/4):.4f}| {analytical_temp(2, 8, 3/4):.4f}| {analytical_temp(2, 9, 3/4):.4f}| {analytical_temp(2, 10, 3/4):.4f}')
print(f' {7/8:.4f} |   {analytical_temp(2, 0, 7/8):.4f}| {analytical_temp(2, 1, 7/8):.4f}| {analytical_temp(2, 2, 7/8):.4f}| {analytical_temp(2, 3, 7/8):.4f}| {analytical_temp(2, 4, 7/8):.4f}| {analytical_temp(2, 5, 7/8):.4f}| {analytical_temp(2, 6, 7/8):.4f}| {analytical_temp(2, 7, 7/8):.4f}| {analytical_temp(2, 8, 7/8):.4f}| {analytical_temp(2, 9, 7/8):.4f}| {analytical_temp(2, 10, 7/8):.4f}')
print(f' {1:.4f} | {analytical_temp(2, 0, 1):.4f}|{analytical_temp(2, 1, 1):.4f}|{analytical_temp(2, 2, 1):.4f}|{analytical_temp(2, 3, 1):.4f}|{analytical_temp(2, 4, 1):.4f}|{analytical_temp(2, 5, 1):.4f}|{analytical_temp(2, 6, 1):.4f}|{analytical_temp(2, 7, 1):.4f}|{analytical_temp(2, 8, 1):.4f}|{analytical_temp(2, 9, 1):.4f}|{analytical_temp(2, 10, 1):.4f}')
print()

print('Heat Loss vs Ratio of Thermal Conductivity')
print('  kR/kL | Case 1 | Case 2')
print('--------------------------')
print(f' {kappa_R[0]:.5f}| {analytical_heat_loss(1, 0):.4f}| {analytical_heat_loss(2, 0):.4f}')
print(f' {kappa_R[1]:.4f} | {analytical_heat_loss(1, 1):.4f}| {analytical_heat_loss(2, 1):.4f}')
print(f' {kappa_R[2]:.4f} | {analytical_heat_loss(1, 2):.4f}| {analytical_heat_loss(2, 2):.4f}')
print(f' {kappa_R[3]:.4f} | {analytical_heat_loss(1, 3):.4f}| {analytical_heat_loss(2, 3):.4f}')
print(f' {kappa_R[4]:.4f} | {analytical_heat_loss(1, 4):.4f}| {analytical_heat_loss(2, 4):.4f}')
print(f' {kappa_R[5]:.4f} |{analytical_heat_loss(1, 5):.4f}|{analytical_heat_loss(2, 5):.4f}')
print(f' {kappa_R[6]:.4f} |{analytical_heat_loss(1, 6):.4f}|{analytical_heat_loss(2, 6):.4f}')
print(f' {kappa_R[7]:.4f} |{analytical_heat_loss(1, 7):.4f}|{analytical_heat_loss(2, 7):.4f}')
print(f' {kappa_R[8]:.4f} |{analytical_heat_loss(1, 8):.4f}|{analytical_heat_loss(2, 8):.4f}')
print(f'{kappa_R[9]:.4f} |{analytical_heat_loss(1, 9):.4f}|{analytical_heat_loss(2, 9):.4f}')
print(f'{kappa_R[10]:.4f} |{analytical_heat_loss(1, 10):.4f}|{analytical_heat_loss(2, 10):.4f}')
print()


##############################################


# FDM Example
# N = 4, kappa_R/kappa_L = 4.00
N = 4

# Case 1
x_bar = l/2
delta_x_L = x_bar/(N/2)
delta_x_R = (l-x_bar)/(N/2)
k_L = 2+alpha_L**2*delta_x_L**2
k_R = 2+alpha_R[7]**2*delta_x_R**2
k21_L = -kappa_L*A/delta_x_L
k22_L = kappa_L*A/delta_x_L+h_L*P*delta_x_L/2
k11_R = kappa_R[7]*A/delta_x_R+h_R*P*delta_x_R/2
k12_R = -kappa_R[7]*A/delta_x_R

FDM_1_T_vec = np.linalg.inv(np.matrix([[k_L, -1, 0], [k21_L, k22_L+k11_R, k12_R], [0, -1, k_R]]))@np.matrix([[0], [0], [100]])
FDM_1_T = [0, FDM_1_T_vec.item((0, 0)), FDM_1_T_vec.item((1, 0)), FDM_1_T_vec.item((2, 0)), 100]

print('Case 1 FDM Temperature vs Position (kR/kL = 4.00, delta_x = l/4)')
print('   x/l  | FDM T  | Exact T')
print('--------------------------')
print(f' {0:.4f} |  {FDM_1_T[0]:.4f}|  {analytical_temp(1, 7, 0):.4f}')
print(f' {1/4:.4f} | {FDM_1_T[1]:.4f}| {analytical_temp(1, 7, 1/4):.4f}')
print(f' {1/2:.4f} | {FDM_1_T[2]:.4f}| {analytical_temp(1, 7, 1/2):.4f}')
print(f' {3/4:.4f} | {FDM_1_T[3]:.4f}| {analytical_temp(1, 7, 3/4):.4f}')
print(f' {1:.4f} |{FDM_1_T[4]:.4f}|{analytical_temp(1, 7, 1):.4f}')
print()

plt.plot(x_vals, analytical_temp_lists_1[7], label='Exact Solution')
plt.plot([0, 1/4, 1/2, 3/4, 1], FDM_1_T, label='FDM Solution')
plt.title(r'Case 1 FDM and Exact Temperature vs. Position ($\kappa_R/\kappa_L = 4.00, \Delta x = \ell/4$)')
plt.xlabel(r'Position Per Unit Length ($x/\ell$)')
plt.ylabel('Temperature')
plt.legend()
plt.show()

# Case 2
x_bar = l/np.pi
delta_x_L = x_bar/(N/2)
delta_x_R = (l-x_bar)/(N/2)
k_L = 2+alpha_L**2*delta_x_L**2
k_R = 2+alpha_R[7]**2*delta_x_R**2
k21_L = -kappa_L*A/delta_x_L
k22_L = kappa_L*A/delta_x_L+h_L*P*delta_x_L/2
k11_R = kappa_R[7]*A/delta_x_R+h_R*P*delta_x_R/2
k12_R = -kappa_R[7]*A/delta_x_R

FDM_2_T_vec = np.linalg.inv(np.matrix([[k_L, -1, 0], [k21_L, k22_L+k11_R, k12_R], [0, -1, k_R]]))@np.matrix([[0], [0], [100]])
FDM_2_T = [0, FDM_2_T_vec.item((0, 0)), FDM_2_T_vec.item((1, 0)), FDM_2_T_vec.item((2, 0)), 100]

print('Case 2 FDM Temperature vs Position (kR/kL = 4.00, delta_x_L = l/pi)')
print('   x/l  | FDM T  | Exact T')
print('--------------------------')
print(f' {0:.4f} |  {FDM_2_T[0]:.4f}|  {analytical_temp(2, 7, 0):.4f}')
print(f' {delta_x_L:.4f} | {FDM_2_T[1]:.4f}| {analytical_temp(2, 7, delta_x_L):.4f}')
print(f' {x_bar:.4f} | {FDM_2_T[2]:.4f}| {analytical_temp(2, 7, x_bar):.4f}')
print(f' {x_bar+delta_x_R:.4f} | {FDM_2_T[3]:.4f}| {analytical_temp(2, 7, x_bar+delta_x_R):.4f}')
print(f' {1:.4f} |{FDM_2_T[4]:.4f}|{analytical_temp(2, 7, 1):.4f}')
print()

plt.plot(x_vals, analytical_temp_lists_2[7], label='Exact Solution')
plt.plot([0, delta_x_L, x_bar, x_bar+delta_x_R, 1], FDM_2_T, label='FDM Solution')
plt.title(r'Case 2 FDM and Exact Temperature vs. Position ($\kappa_R/\kappa_L = 4.00, \Delta x_L = \ell/\pi$)')
plt.xlabel(r'Position Per Unit Length ($x/\ell$)')
plt.ylabel('Temperature')
plt.legend()
plt.show()


##############################################


# FEM Example
# N = 4, kappa_R/kappa_L = 4.00
N = 4

# Case 1
x_bar = l/2
delta_x_L = x_bar/(N/2)
delta_x_R = (l-x_bar)/(N/2)
k_L = (2 + 2/3*alpha_L**2*delta_x_L**2) / (1 - 1/6*alpha_L**2*delta_x_L**2)
k_R = (2 + 2/3*alpha_R[7]**2*delta_x_R**2) / (1 - 1/6*alpha_R[7]**2*delta_x_R**2)
k21_L = -kappa_L*A/delta_x_L+h_L*P*delta_x_L/6
k22_L = kappa_L*A/delta_x_L+h_L*P*delta_x_L/3
k11_R = kappa_R[7]*A/delta_x_R+h_R*P*delta_x_R/3
k12_R = -kappa_R[7]*A/delta_x_R+h_R*P*delta_x_R/6

FEM_1_T_vec = np.linalg.inv(np.matrix([[k_L, -1, 0], [k21_L, k22_L+k11_R, k12_R], [0, -1, k_R]]))@np.matrix([[0], [0], [100]])
FEM_1_T = [0, FEM_1_T_vec.item((0, 0)), FEM_1_T_vec.item((1, 0)), FEM_1_T_vec.item((2, 0)), 100]

print('Case 1 FEM Temperature vs Position (kR/kL = 4.00, delta_x = l/4)')
print('   x/l  | FEM T  | Exact T')
print('--------------------------')
print(f' {0:.4f} |  {FEM_1_T[0]:.4f}|  {analytical_temp(1, 7, 0):.4f}')
print(f' {1/4:.4f} | {FEM_1_T[1]:.4f}| {analytical_temp(1, 7, 1/4):.4f}')
print(f' {1/2:.4f} | {FEM_1_T[2]:.4f}| {analytical_temp(1, 7, 1/2):.4f}')
print(f' {3/4:.4f} | {FEM_1_T[3]:.4f}| {analytical_temp(1, 7, 3/4):.4f}')
print(f' {1:.4f} |{FEM_1_T[4]:.4f}|{analytical_temp(1, 7, 1):.4f}')
print()

plt.plot(x_vals, analytical_temp_lists_1[7], label='Exact Solution')
plt.plot([0, 1/4, 1/2, 3/4, 1], FEM_1_T, label='FEM Solution')
plt.title(r'Case 1 FEM and Exact Temperature vs. Position ($\kappa_R/\kappa_L = 4.00, \Delta x = \ell/4$)')
plt.xlabel(r'Position Per Unit Length ($x/\ell$)')
plt.ylabel('Temperature')
plt.legend()
plt.show()

# Case 2
x_bar = l/np.pi
delta_x_L = x_bar/(N/2)
delta_x_R = (l-x_bar)/(N/2)
k_L = (2 + 2/3*alpha_L**2*delta_x_L**2) / (1 - 1/6*alpha_L**2*delta_x_L**2)
k_R = (2 + 2/3*alpha_R[7]**2*delta_x_R**2) / (1 - 1/6*alpha_R[7]**2*delta_x_R**2)
k21_L = -kappa_L*A/delta_x_L+h_L*P*delta_x_L/6
k22_L = kappa_L*A/delta_x_L+h_L*P*delta_x_L/3
k11_R = kappa_R[7]*A/delta_x_R+h_R*P*delta_x_R/3
k12_R = -kappa_R[7]*A/delta_x_R+h_R*P*delta_x_R/6

FEM_2_T_vec = np.linalg.inv(np.matrix([[k_L, -1, 0], [k21_L, k22_L+k11_R, k12_R], [0, -1, k_R]]))@np.matrix([[0], [0], [100]])
FEM_2_T = [0, FEM_2_T_vec.item((0, 0)), FEM_2_T_vec.item((1, 0)), FEM_2_T_vec.item((2, 0)), 100]

print('Case 2 FEM Temperature vs Position (kR/kL = 4.00, delta_x_L = l/pi)')
print('   x/l  | FEM T  | Exact T')
print('--------------------------')
print(f' {0:.4f} |  {FEM_2_T[0]:.4f}|  {analytical_temp(2, 7, 0):.4f}')
print(f' {delta_x_L:.4f} | {FEM_2_T[1]:.4f}| {analytical_temp(2, 7, delta_x_L):.4f}')
print(f' {x_bar:.4f} | {FEM_2_T[2]:.4f}| {analytical_temp(2, 7, x_bar):.4f}')
print(f' {x_bar+delta_x_R:.4f} | {FEM_2_T[3]:.4f}| {analytical_temp(2, 7, x_bar+delta_x_R):.4f}')
print(f' {1:.4f} |{FEM_2_T[4]:.4f}|{analytical_temp(2, 7, 1):.4f}')
print()

plt.plot(x_vals, analytical_temp_lists_2[7], label='Exact Solution')
plt.plot([0, delta_x_L, x_bar, x_bar+delta_x_R, 1], FEM_2_T, label='FEM Solution')
plt.title(r'Case 2 FEM and Exact Temperature vs. Position ($\kappa_R/\kappa_L = 4.00, \Delta x_L = \ell/\pi$)')
plt.xlabel(r'Position Per Unit Length ($x/\ell$)')
plt.ylabel('Temperature')
plt.legend()
plt.show()


##############################################


# General FDM Solutions
def FDM(case, k_R_index, n):
    # precalculations
    if case == 1:
        x_bar = l/2
    elif case == 2:
        x_bar = l/np.pi
    delta_x_L = x_bar/(2**n)
    delta_x_R = (l-x_bar)/(2**n)
    k_L = 2+alpha_L**2*delta_x_L**2
    k_R = 2+alpha_R[k_R_index]**2*delta_x_R**2
    k21_L = -kappa_L*A/delta_x_L
    k22_L = kappa_L*A/delta_x_L+h_L*P*delta_x_L/2
    k11_R = kappa_R[k_R_index]*A/delta_x_R+h_R*P*delta_x_R/2
    k12_R = -kappa_R[k_R_index]*A/delta_x_R
    
    # make the stiffness matrix
    stiffness_matrix = np.zeros((2**(n+1)-1, 2**(n+1)-1))
    stiffness_matrix[0][0:2] = [k_L, -1]
    row_FDM_L = [-1, k_L, -1]
    row_FDM_interface = [k21_L, k22_L+k11_R, k12_R]
    row_FDM_R = [-1, k_R, -1]
    for i in range(1, 2**(n+1)-2):
        if i < 2**n-1:
            stiffness_matrix[i][i-1:i+2] = row_FDM_L
        elif i == 2**n-1:
            stiffness_matrix[i][i-1:i+2] = row_FDM_interface
        elif i > 2**n-1:
            stiffness_matrix[i][i-1:i+2] = row_FDM_R
    stiffness_matrix[2**(n+1)-2][2**(n+1)-3:2**(n+1)-1] = [-1, k_R]
    
    # make the load vector
    load_vector = np.zeros((2**(n+1)-1, 1))
    load_vector[2**(n+1)-2, 0] = 100
    
    # find solution vector
    solution_vector = np.linalg.inv(stiffness_matrix)@load_vector
    
    # find answer
    FDM_answer = [0]
    for i in range(np.shape(solution_vector)[0]):
        FDM_answer.append(solution_vector.item((i, 0)))
    FDM_answer.append(100)
    
    return FDM_answer

FDM_1_first_order_list = []
FDM_1_second_order_list = []
FDM_1_interface_temp_list = []
FDM_2_first_order_list = []
FDM_2_second_order_list = []
FDM_2_interface_temp_list = []

for kRi in range(11):
    first_order_1_list = []
    second_order_1_list = []
    interface_temp_1_list = []
    first_order_2_list = []
    second_order_2_list = []
    interface_temp_2_list = []
    
    for num_nested_sub in range(1, 8):
        answer_1 = FDM(1, kRi, num_nested_sub)
        answer_2 = FDM(2, kRi, num_nested_sub)
        
        delta_x_R_1 = l/(2**(num_nested_sub+1))
        delta_x_R_2 = l*(np.pi-2)/(np.pi*2**num_nested_sub)
        
        first_order_1_list.append(-kappa_R[kRi]*A*(answer_1[-1]-answer_1[-2])/delta_x_R_1)
        first_order_2_list.append(-kappa_R[kRi]*A*(answer_2[-1]-answer_2[-2])/delta_x_R_2)
        
        second_order_1_list.append(-kappa_R[kRi]*A*((answer_1[-1]-answer_1[-2])/delta_x_R_1+50*alpha_R[kRi]**2*delta_x_R_1))
        second_order_2_list.append(-kappa_R[kRi]*A*((answer_2[-1]-answer_2[-2])/delta_x_R_2+50*alpha_R[kRi]**2*delta_x_R_2))
        
        interface_temp_1_list.append(answer_1[2**num_nested_sub])
        interface_temp_2_list.append(answer_2[2**num_nested_sub])
    
    FDM_1_first_order_list.append(first_order_1_list)
    FDM_1_second_order_list.append(second_order_1_list)
    FDM_1_interface_temp_list.append(interface_temp_1_list)
    FDM_2_first_order_list.append(first_order_2_list)
    FDM_2_second_order_list.append(second_order_2_list)
    FDM_2_interface_temp_list.append(interface_temp_2_list)

delta_x_1_list = [l/(2**(n+1)) for n in range(1, 8)] # for case 1, delta_x on both sides of the same -> can take either
delta_x_L_2_list = [l/(np.pi*2**(n-1)) for n in range(1, 8)] # for case 2, delta_x on the left side is larger, so take delta_x_L

for kRi in range(11):
    print(f'Case 1 FDM Heat Loss (kR/kL = {kappa_R[kRi]})')
    print('delta_x/l|1st-Order|2nd-Order')
    print('-----------------------------')
    for i in range(7):
        print(f'{delta_x_1_list[i]:^9.4f}|{FDM_1_first_order_list[kRi][i]:^9.4f}|{FDM_1_second_order_list[kRi][i]:^9.4f}')
    print()

print(f'Case 1 FDM Interface Temperature vs. kR/kL')
line = "|".join([f"{kappa_R[i]:^8}" for i in range(11)])
print('delta_x/l|' + line)
print('-'*107)
for i in range(7):
    line = "|".join([f"{FDM_1_interface_temp_list[kRi][i]:^8.4f}" for kRi in range(11)])
    print(f'{delta_x_1_list[i]:^9.4f}|{line}')
print()

for kRi in range(11):
    print(f'Case 2 FDM Heat Loss (kR/kL = {kappa_R[kRi]})')
    print('delta_x_L/l|1st-Order|2nd-Order')
    print('-------------------------------')
    for i in range(7):
        print(f'{delta_x_L_2_list[i]:^11.4f}|{FDM_2_first_order_list[kRi][i]:^9.4f}|{FDM_2_second_order_list[kRi][i]:^9.4f}')
    print()

print(f'Case 2 FDM Interface Temperature vs. kR/kL')
line = "|".join([f"{kappa_R[i]:^8}" for i in range(11)])
print('delta_x_L/l|' + line)
print('-'*109)
for i in range(7):
    line = "|".join([f"{FDM_2_interface_temp_list[kRi][i]:^8.4f}" for kRi in range(11)])
    print(f'{delta_x_L_2_list[i]:^11.4f}|{line}')
print()


##############################################


# General FEM Solutions
def FEM(case, k_R_index, n):
    # precalculations
    if case == 1:
        x_bar = l/2
    elif case == 2:
        x_bar = l/np.pi
    delta_x_L = x_bar/(2**n)
    delta_x_R = (l-x_bar)/(2**n)    
    k_L = (2 + 2/3*alpha_L**2*delta_x_L**2) / (1 - 1/6*alpha_L**2*delta_x_L**2)
    k_R = (2 + 2/3*alpha_R[k_R_index]**2*delta_x_R**2) / (1 - 1/6*alpha_R[k_R_index]**2*delta_x_R**2)
    k21_L = -kappa_L*A/delta_x_L+h_L*P*delta_x_L/6
    k22_L = kappa_L*A/delta_x_L+h_L*P*delta_x_L/3
    k11_R = kappa_R[k_R_index]*A/delta_x_R+h_R*P*delta_x_R/3
    k12_R = -kappa_R[k_R_index]*A/delta_x_R+h_R*P*delta_x_R/6
    
    # make the stiffness matrix
    stiffness_matrix = np.zeros((2**(n+1)-1, 2**(n+1)-1))
    stiffness_matrix[0][0:2] = [k_L, -1]
    row_FEM_L = [-1, k_L, -1]
    row_FEM_interface = [k21_L, k22_L+k11_R, k12_R]
    row_FEM_R = [-1, k_R, -1]
    for i in range(1, 2**(n+1)-2):
        if i < 2**n-1:
            stiffness_matrix[i][i-1:i+2] = row_FEM_L
        elif i == 2**n-1:
            stiffness_matrix[i][i-1:i+2] = row_FEM_interface
        elif i > 2**n-1:
            stiffness_matrix[i][i-1:i+2] = row_FEM_R
    stiffness_matrix[2**(n+1)-2][2**(n+1)-3:2**(n+1)-1] = [-1, k_R]
    
    # make the load vector
    load_vector = np.zeros((2**(n+1)-1, 1))
    load_vector[2**(n+1)-2, 0] = 100
    
    # find solution vector
    solution_vector = np.linalg.inv(stiffness_matrix)@load_vector
    
    # find answer
    FEM_answer = [0]
    for i in range(np.shape(solution_vector)[0]):
        FEM_answer.append(solution_vector.item((i, 0)))
    FEM_answer.append(100)
    
    return FEM_answer

FEM_1_first_order_list = []
FEM_1_second_order_list = []
FEM_1_weak_form_list = []
FEM_1_interface_temp_list = []
FEM_2_first_order_list = []
FEM_2_second_order_list = []
FEM_2_interface_temp_list = []
FEM_2_weak_form_list = []

for kRi in range(11):
    first_order_1_list = []
    second_order_1_list = []
    weak_form_1_list = []
    interface_temp_1_list = []
    first_order_2_list = []
    second_order_2_list = []
    interface_temp_2_list = []
    weak_form_2_list = []
    
    for num_nested_sub in range(1, 8):
        answer_1 = FEM(1, kRi, num_nested_sub)
        answer_2 = FEM(2, kRi, num_nested_sub)
        
        delta_x_R_1 = l/(2**(num_nested_sub+1))
        delta_x_R_2 = l*(np.pi-2)/(np.pi*2**num_nested_sub)
        
        first_order_1_list.append(-kappa_R[kRi]*A*(answer_1[-1]-answer_1[-2])/delta_x_R_1)
        first_order_2_list.append(-kappa_R[kRi]*A*(answer_2[-1]-answer_2[-2])/delta_x_R_2)
        
        second_order_1_list.append(-kappa_R[kRi]*A*((answer_1[-1]-answer_1[-2])/delta_x_R_1+50*alpha_R[kRi]**2*delta_x_R_1))
        second_order_2_list.append(-kappa_R[kRi]*A*((answer_2[-1]-answer_2[-2])/delta_x_R_2+50*alpha_R[kRi]**2*delta_x_R_2))
        
        weak_form_1_list.append((kappa_R[kRi]*A/delta_x_R_1-h_R*P*delta_x_R_1/6)*answer_1[-2]-T_L*(kappa_R[kRi]*A/delta_x_R_1+h_R*P*delta_x_R_1/3))
        weak_form_2_list.append((kappa_R[kRi]*A/delta_x_R_2-h_R*P*delta_x_R_2/6)*answer_2[-2]-T_L*(kappa_R[kRi]*A/delta_x_R_2+h_R*P*delta_x_R_2/3))
        
        interface_temp_1_list.append(answer_1[2**num_nested_sub])
        interface_temp_2_list.append(answer_2[2**num_nested_sub])
    
    FEM_1_first_order_list.append(first_order_1_list)
    FEM_1_second_order_list.append(second_order_1_list)
    FEM_1_weak_form_list.append(weak_form_1_list)
    FEM_1_interface_temp_list.append(interface_temp_1_list)
    FEM_2_first_order_list.append(first_order_2_list)
    FEM_2_second_order_list.append(second_order_2_list)
    FEM_2_interface_temp_list.append(interface_temp_2_list)
    FEM_2_weak_form_list.append(weak_form_2_list)

for kRi in range(11):
    print(f'Case 1 FEM Heat Loss (kR/kL = {kappa_R[kRi]})')
    print('delta_x/l|1st-Order|2nd-Order|WeakForm')
    print('--------------------------------------')
    for i in range(7):
        print(f'{delta_x_1_list[i]:^9.4f}|{FEM_1_first_order_list[kRi][i]:^9.4f}|{FEM_1_second_order_list[kRi][i]:^9.4f}|{FEM_1_weak_form_list[kRi][i]:^9.4f}')
    print()

print(f'Case 1 FEM Interface Temperature vs. kR/kL')
line = "|".join([f"{kappa_R[i]:^8}" for i in range(11)])
print('delta_x/l|' + line)
print('-'*107)
for i in range(7):
    line = "|".join([f"{FEM_1_interface_temp_list[kRi][i]:^8.4f}" for kRi in range(11)])
    print(f'{delta_x_1_list[i]:^9.4f}|{line}')
print()

for kRi in range(11):
    print(f'Case 2 FEM Heat Loss (kR/kL = {kappa_R[kRi]})')
    print('delta_x_L/l|1st-Order|2nd-Order|WeakForm')
    print('----------------------------------------')
    for i in range(7):
        print(f'{delta_x_L_2_list[i]:^11.4f}|{FEM_2_first_order_list[kRi][i]:^9.4f}|{FEM_2_second_order_list[kRi][i]:^9.4f}|{FEM_2_weak_form_list[kRi][i]:^9.4f}')
    print()

print(f'Case 2 FEM Interface Temperature vs. kR/kL')
line = "|".join([f"{kappa_R[i]:^8}" for i in range(11)])
print('delta_x_L/l|' + line)
print('-'*109)
for i in range(7):
    line = "|".join([f"{FEM_2_interface_temp_list[kRi][i]:^8.4f}" for kRi in range(11)])
    print(f'{delta_x_L_2_list[i]:^11.4f}|{line}')
print()


##############################################

# Convergence Analysis

# Exact Values
exact_heat_loss_1 = [analytical_heat_loss(1, i) for i in range(11)]
exact_interface_temp_1 = [analytical_temp(1, i, l/2) for i in range(11)]
exact_heat_loss_2 = [analytical_heat_loss(2, i) for i in range(11)]
exact_interface_temp_2 = [analytical_temp(2, i, 2*l/np.pi) for i in range(11)]

# Creating Error Lists
FDM_1_error_first_order_list = [[abs(exact_heat_loss_1[kRi]-FDM_1_first_order_list[kRi][i]) for i in range(7)] for kRi in range(11)]
FDM_1_error_second_order_list = [[abs(exact_heat_loss_1[kRi]-FDM_1_second_order_list[kRi][i]) for i in range(7)] for kRi in range(11)]
FDM_1_error_interface_temp_list = [[abs(exact_interface_temp_1[kRi]-FDM_1_interface_temp_list[kRi][i]) for i in range(7)] for kRi in range(11)]
FDM_2_error_first_order_list = [[abs(exact_heat_loss_2[kRi]-FDM_2_first_order_list[kRi][i]) for i in range(7)] for kRi in range(11)]
FDM_2_error_second_order_list = [[abs(exact_heat_loss_2[kRi]-FDM_2_second_order_list[kRi][i]) for i in range(7)] for kRi in range(11)]
FDM_2_error_interface_temp_list = [[abs(exact_interface_temp_2[kRi]-FDM_2_interface_temp_list[kRi][i]) for i in range(7)] for kRi in range(11)]
FEM_1_error_first_order_list = [[abs(exact_heat_loss_1[kRi]-FEM_1_first_order_list[kRi][i]) for i in range(7)] for kRi in range(11)]
FEM_1_error_second_order_list = [[abs(exact_heat_loss_1[kRi]-FEM_1_second_order_list[kRi][i]) for i in range(7)] for kRi in range(11)]
FEM_1_error_weak_form_list = [[abs(exact_heat_loss_1[kRi]-FEM_1_weak_form_list[kRi][i]) for i in range(7)] for kRi in range(11)]
FEM_1_error_interface_temp_list = [[abs(exact_interface_temp_1[kRi]-FEM_1_interface_temp_list[kRi][i]) for i in range(7)] for kRi in range(11)]
FEM_2_error_first_order_list = [[abs(exact_heat_loss_2[kRi]-FEM_2_first_order_list[kRi][i]) for i in range(7)] for kRi in range(11)]
FEM_2_error_second_order_list = [[abs(exact_heat_loss_2[kRi]-FEM_2_second_order_list[kRi][i]) for i in range(7)] for kRi in range(11)]
FEM_2_error_weak_form_list = [[abs(exact_heat_loss_2[kRi]-FEM_2_weak_form_list[kRi][i]) for i in range(7)] for kRi in range(11)]
FEM_2_error_interface_temp_list = [[abs(exact_interface_temp_2[kRi]-FEM_2_interface_temp_list[kRi][i]) for i in range(7)] for kRi in range(11)]

# Creating Percent Error Lists
FDM_1_percent_error_first_order_list = [[abs(FDM_1_error_first_order_list[kRi][i]/exact_heat_loss_1[kRi])*100 for i in range(7)] for kRi in range(11)]
FDM_1_percent_error_second_order_list = [[abs(FDM_1_error_second_order_list[kRi][i]/exact_heat_loss_1[kRi])*100 for i in range(7)] for kRi in range(11)]
FDM_1_percent_error_interface_temp_list = [[abs(FDM_1_error_interface_temp_list[kRi][i]/exact_interface_temp_1[kRi])*100 for i in range(7)] for kRi in range(11)]
FDM_2_percent_error_first_order_list = [[abs(FDM_2_error_first_order_list[kRi][i]/exact_heat_loss_2[kRi])*100 for i in range(7)] for kRi in range(11)]
FDM_2_percent_error_second_order_list = [[abs(FDM_2_error_second_order_list[kRi][i]/exact_heat_loss_2[kRi])*100 for i in range(7)] for kRi in range(11)]
FDM_2_percent_error_interface_temp_list = [[abs(FDM_2_error_interface_temp_list[kRi][i]/exact_interface_temp_2[kRi])*100 for i in range(7)] for kRi in range(11)]
FEM_1_percent_error_first_order_list = [[abs(FEM_1_error_first_order_list[kRi][i]/exact_heat_loss_1[kRi])*100 for i in range(7)] for kRi in range(11)]
FEM_1_percent_error_second_order_list = [[abs(FEM_1_error_second_order_list[kRi][i]/exact_heat_loss_1[kRi])*100 for i in range(7)] for kRi in range(11)]
FEM_1_percent_error_weak_form_list = [[abs(FEM_1_error_weak_form_list[kRi][i]/exact_heat_loss_1[kRi])*100 for i in range(7)] for kRi in range(11)]
FEM_1_percent_error_interface_temp_list = [[abs(FEM_1_error_interface_temp_list[kRi][i]/exact_interface_temp_1[kRi])*100 for i in range(7)] for kRi in range(11)]
FEM_2_percent_error_first_order_list = [[abs(FEM_2_error_first_order_list[kRi][i]/exact_heat_loss_2[kRi])*100 for i in range(7)] for kRi in range(11)]
FEM_2_percent_error_second_order_list = [[abs(FEM_2_error_second_order_list[kRi][i]/exact_heat_loss_2[kRi])*100 for i in range(7)] for kRi in range(11)]
FEM_2_percent_error_weak_form_list = [[abs(FEM_2_error_weak_form_list[kRi][i]/exact_heat_loss_2[kRi])*100 for i in range(7)] for kRi in range(11)]
FEM_2_percent_error_interface_temp_list = [[abs(FEM_2_error_interface_temp_list[kRi][i]/exact_interface_temp_2[kRi])*100 for i in range(7)] for kRi in range(11)]

# Creating Convergence Lists
# usually use np.polynomial.Polynomial.fit(log_delta_x_L, error, deg=1).convert().coef[1] finds the slope of the log(delta_x_L) vs log(error)
# different slope at beginning of plots + last two points are when convergence graph has settled on a linear slope, so just take slope between points
FDM_1_convergence_first_order_list = [(np.log(FDM_1_error_first_order_list[kRi][-2])-np.log(FDM_1_error_first_order_list[kRi][-1]))/(np.log(delta_x_1_list[-2])-np.log(delta_x_1_list[-1])) for kRi in range(11)]
FDM_1_convergence_second_order_list = [(np.log(FDM_1_error_second_order_list[kRi][-2])-np.log(FDM_1_error_second_order_list[kRi][-1]))/(np.log(delta_x_1_list[-2])-np.log(delta_x_1_list[-1])) for kRi in range(11)]
FDM_1_convergence_interface_temp_list = [(np.log(FDM_1_error_interface_temp_list[kRi][-2])-np.log(FDM_1_error_interface_temp_list[kRi][-1]))/(np.log(delta_x_1_list[-2])-np.log(delta_x_1_list[-1])) for kRi in range(11)]
FDM_2_convergence_first_order_list = [(np.log(FDM_2_error_first_order_list[kRi][-2])-np.log(FDM_2_error_first_order_list[kRi][-1]))/(np.log(delta_x_L_2_list[-2])-np.log(delta_x_L_2_list[-1])) for kRi in range(11)]
FDM_2_convergence_second_order_list = [(np.log(FDM_2_error_second_order_list[kRi][-2])-np.log(FDM_2_error_second_order_list[kRi][-1]))/(np.log(delta_x_L_2_list[-2])-np.log(delta_x_L_2_list[-1])) for kRi in range(11)]
FDM_2_convergence_interface_temp_list = [(np.log(FDM_2_error_interface_temp_list[kRi][-2])-np.log(FDM_2_error_interface_temp_list[kRi][-1]))/(np.log(delta_x_L_2_list[-2])-np.log(delta_x_L_2_list[-1])) for kRi in range(11)]
FEM_1_convergence_first_order_list = [(np.log(FEM_1_error_first_order_list[kRi][-2])-np.log(FEM_1_error_first_order_list[kRi][-1]))/(np.log(delta_x_1_list[-2])-np.log(delta_x_1_list[-1])) for kRi in range(11)]
FEM_1_convergence_second_order_list = [(np.log(FEM_1_error_second_order_list[kRi][-2])-np.log(FEM_1_error_second_order_list[kRi][-1]))/(np.log(delta_x_1_list[-2])-np.log(delta_x_1_list[-1])) for kRi in range(11)]
FEM_1_convergence_weak_form_list = [(np.log(FEM_1_error_weak_form_list[kRi][-2])-np.log(FEM_1_error_weak_form_list[kRi][-1]))/(np.log(delta_x_1_list[-2])-np.log(delta_x_1_list[-1])) for kRi in range(11)]
FEM_1_convergence_interface_temp_list = [(np.log(FEM_1_error_interface_temp_list[kRi][-2])-np.log(FEM_1_error_interface_temp_list[kRi][-1]))/(np.log(delta_x_1_list[-2])-np.log(delta_x_1_list[-1])) for kRi in range(11)]
FEM_2_convergence_first_order_list = [(np.log(FEM_2_error_first_order_list[kRi][-2])-np.log(FEM_2_error_first_order_list[kRi][-1]))/(np.log(delta_x_L_2_list[-2])-np.log(delta_x_L_2_list[-1])) for kRi in range(11)]
FEM_2_convergence_second_order_list = [(np.log(FEM_2_error_second_order_list[kRi][-2])-np.log(FEM_2_error_second_order_list[kRi][-1]))/(np.log(delta_x_L_2_list[-2])-np.log(delta_x_L_2_list[-1])) for kRi in range(11)]
FEM_2_convergence_weak_form_list = [(np.log(FEM_2_error_weak_form_list[kRi][-2])-np.log(FEM_2_error_weak_form_list[kRi][-1]))/(np.log(delta_x_L_2_list[-2])-np.log(delta_x_L_2_list[-1])) for kRi in range(11)]
FEM_2_convergence_interface_temp_list = [(np.log(FEM_2_error_interface_temp_list[kRi][-2])-np.log(FEM_2_error_interface_temp_list[kRi][-1]))/(np.log(delta_x_L_2_list[-2])-np.log(delta_x_L_2_list[-1])) for kRi in range(11)]

# Plot Convergence Graphs
heat_loss_title_list = ["FDM First-Order Extraction", "FDM Second-Order Extraction", "FEM First-Order Extraction", "FEM Second-Order Extraction", "FEM Weak Formulation"]
# Case 1 Heat Loss
# By Method
for kRi in range(11):
    plt.loglog(delta_x_1_list, FDM_1_percent_error_first_order_list[kRi], label='FDM First-Order Extraction')
    plt.loglog(delta_x_1_list, FDM_1_percent_error_second_order_list[kRi], label='FDM Second-Order Extraction')
    plt.loglog(delta_x_1_list, FEM_1_percent_error_first_order_list[kRi], label='FEM First-Order Extraction')
    plt.loglog(delta_x_1_list, FEM_1_percent_error_second_order_list[kRi], label='FEM Second-Order Extraction')
    plt.loglog(delta_x_1_list, FEM_1_percent_error_weak_form_list[kRi], label='FEM Weak Formulation')
    plt.gca().invert_xaxis()
    if kRi < 3:
        plt.title(r'Rate of Convergence for Case 1 Heat Loss $\dot{Q}(\ell)$ ($\kappa_R/\kappa_L=$'+f'{kappa_R[kRi]})')
    else:
        plt.title(r'Rate of Convergence for Case 1 Heat Loss $\dot{Q}(\ell)$ ($\kappa_R/\kappa_L=$'+f'{kappa_R[kRi]:.2f})')
    plt.xlabel(r'Mesh Size Per Unit Length ($\Delta x/\ell$)')
    plt.ylabel('Percent Error (%)')
    plt.legend()
    plt.show()

# By kappa_R/kappa_L
FDM_1_heat_loss_list_list = [FDM_1_percent_error_first_order_list, FDM_1_percent_error_second_order_list, FEM_1_percent_error_first_order_list, FEM_1_percent_error_second_order_list, FEM_1_percent_error_weak_form_list]
for list_idx in range(5):
    for kRi in range(11):
        if kRi < 3:
            plt.loglog(delta_x_1_list, FDM_1_heat_loss_list_list[list_idx][kRi], label=r'$\kappa_R/\kappa_L = {}$'.format(kappa_R[kRi]))
        else:
            plt.loglog(delta_x_1_list, FDM_1_heat_loss_list_list[list_idx][kRi], label=r'$\kappa_R/\kappa_L = {:.2f}$'.format(kappa_R[kRi]))
    plt.gca().invert_xaxis()
    plt.title('Rate of Convergence for Case 1 '+ heat_loss_title_list[list_idx] + r' Heat Loss $\dot{Q}(\ell)$')
    plt.xlabel(r'Mesh Size Per Unit Length ($\Delta x/\ell$)')
    plt.ylabel('Percent Error (%)')
    plt.legend(fontsize=6)
    plt.show()

# Case 2 Heat Loss
# By Method
for kRi in range(11):
    plt.loglog(delta_x_L_2_list, FDM_2_percent_error_first_order_list[kRi], label='FDM First-Order Extraction')
    plt.loglog(delta_x_L_2_list, FDM_2_percent_error_second_order_list[kRi], label='FDM Second-Order Extraction')
    plt.loglog(delta_x_L_2_list, FEM_2_percent_error_first_order_list[kRi], label='FEM First-Order Extraction')
    plt.loglog(delta_x_L_2_list, FEM_2_percent_error_second_order_list[kRi], label='FEM Second-Order Extraction')
    plt.loglog(delta_x_L_2_list, FEM_2_percent_error_weak_form_list[kRi], label='FEM Weak Formulation')
    plt.gca().invert_xaxis()
    if kRi < 3:
        plt.title(r'Rate of Convergence for Case 2 Heat Loss $\dot{Q}(\ell)$ ($\kappa_R/\kappa_L=$'+f'{kappa_R[kRi]})')
    else:
        plt.title(r'Rate of Convergence for Case 2 Heat Loss $\dot{Q}(\ell)$ ($\kappa_R/\kappa_L=$'+f'{kappa_R[kRi]:.2f})')
    plt.xlabel(r'Left Mesh Size Per Unit Length ($\Delta x_L/\ell$)')
    plt.ylabel('Percent Error (%)')
    plt.legend()
    plt.show()

# By kappa_R/kappa_L
FDM_2_heat_loss_list_list = [FDM_2_percent_error_first_order_list, FDM_2_percent_error_second_order_list, FEM_2_percent_error_first_order_list, FEM_2_percent_error_second_order_list, FEM_2_percent_error_weak_form_list]
for list_idx in range(5):
    for kRi in range(11):
        if kRi < 3:
            plt.loglog(delta_x_L_2_list, FDM_2_heat_loss_list_list[list_idx][kRi], label=r'$\kappa_R/\kappa_L = {}$'.format(kappa_R[kRi]))
        else:
            plt.loglog(delta_x_L_2_list, FDM_2_heat_loss_list_list[list_idx][kRi], label=r'$\kappa_R/\kappa_L = {:.2f}$'.format(kappa_R[kRi]))
    plt.gca().invert_xaxis()
    plt.title('Rate of Convergence for Case 2 '+ heat_loss_title_list[list_idx] + r' Heat Loss $\dot{Q}(\ell)$')
    plt.xlabel(r'Left Mesh Size Per Unit Length ($\Delta x_L/\ell$)')
    plt.ylabel('Percent Error (%)')
    plt.legend(fontsize=6)
    plt.show()

# Case 1 Interface Temperature
# By Method
for kRi in range(11):
    plt.loglog(delta_x_1_list, FDM_1_percent_error_interface_temp_list[kRi], label='FDM')
    plt.loglog(delta_x_1_list, FEM_1_percent_error_interface_temp_list[kRi], label='FEM')
    plt.gca().invert_xaxis()
    if kRi < 3:
        plt.title(r'Rate of Convergence for Case 1 Interface Temperature $T(\ell/2)$ ($\kappa_R/\kappa_L = {}$)'.format(kappa_R[kRi]))
    else:
        plt.title(r'Rate of Convergence for Case 1 Interface Temperature $T(\ell/2)$ ($\kappa_R/\kappa_L = {:.2f}$)'.format(kappa_R[kRi]))
    plt.xlabel(r'Mesh Size Per Unit Length ($\Delta x/\ell$)')
    plt.ylabel('Percent Error (%)')
    plt.legend()
    plt.show()

# By kappa_R/kappa_L
for kRi in range(11):
    if kRi < 3:
        plt.loglog(delta_x_1_list, FDM_1_percent_error_interface_temp_list[kRi], label=r'$\kappa_R/\kappa_L = {}$'.format(kappa_R[kRi]))
    else:
        plt.loglog(delta_x_1_list, FDM_1_percent_error_interface_temp_list[kRi], label=r'$\kappa_R/\kappa_L = {:.2f}$'.format(kappa_R[kRi]))
plt.gca().invert_xaxis()
plt.title(r'Rate of Convergence for Case 1 FDM Interface Temperature $T(\ell/2)$')
plt.xlabel(r'Mesh Size Per Unit Length ($\Delta x/\ell$)')
plt.ylabel('Percent Error (%)')
plt.legend(fontsize=5)
plt.show()
for kRi in range(11):
    if kRi < 3:
        plt.loglog(delta_x_1_list, FEM_1_percent_error_interface_temp_list[kRi], label=r'$\kappa_R/\kappa_L = {}$'.format(kappa_R[kRi]))
    else:
        plt.loglog(delta_x_1_list, FEM_1_percent_error_interface_temp_list[kRi], label=r'$\kappa_R/\kappa_L = {:.2f}$'.format(kappa_R[kRi]))
plt.gca().invert_xaxis()
plt.title(r'Rate of Convergence for Case 1 FEM Interface Temperature $T(\ell/2)$')
plt.xlabel(r'Mesh Size Per Unit Length ($\Delta x/\ell$)')
plt.ylabel('Percent Error (%)')
plt.legend(fontsize=6)
plt.show()

# Case 2 Interface Temperature
# By Method
for kRi in range(11):
    plt.loglog(delta_x_L_2_list, FDM_2_percent_error_interface_temp_list[kRi], label='FDM')
    plt.loglog(delta_x_L_2_list, FEM_2_percent_error_interface_temp_list[kRi], label='FEM')
    plt.gca().invert_xaxis()
    if kRi < 3:
        plt.title(r'Rate of Convergence for Case 2 Interface Temperature $T(2\ell/\pi)$ ($\kappa_R/\kappa_L = {}$)'.format(kappa_R[kRi]))
    else:
        plt.title(r'Rate of Convergence for Case 2 Interface Temperature $T(2\ell/\pi)$ ($\kappa_R/\kappa_L = {:.2f}$)'.format(kappa_R[kRi]))
    plt.xlabel(r'Left Mesh Size Per Unit Length ($\Delta x_L/\ell$)')
    plt.ylabel('Percent Error (%)')
    plt.legend()
    plt.show()

# By kappa_R/kappa_L
for kRi in range(11):
    if kRi < 3:
        plt.loglog(delta_x_L_2_list, FDM_2_percent_error_interface_temp_list[kRi], label=r'$\kappa_R/\kappa_L = {}$'.format(kappa_R[kRi]))
    else:
        plt.loglog(delta_x_L_2_list, FDM_2_percent_error_interface_temp_list[kRi], label=r'$\kappa_R/\kappa_L = {:.2f}$'.format(kappa_R[kRi]))
plt.gca().invert_xaxis()
plt.title(r'Rate of Convergence for Case 2 FDM Interface Temperature $T(2\ell/\pi)$')
plt.xlabel(r'Left Mesh Size Per Unit Length ($\Delta x_L/\ell$)')
plt.ylabel('Percent Error (%)')
plt.legend(fontsize=5)
plt.show()
for kRi in range(11):
    if kRi < 3:
        plt.loglog(delta_x_L_2_list, FEM_2_percent_error_interface_temp_list[kRi], label=r'$\kappa_R/\kappa_L = {}$'.format(kappa_R[kRi]))
    else:
        plt.loglog(delta_x_L_2_list, FEM_2_percent_error_interface_temp_list[kRi], label=r'$\kappa_R/\kappa_L = {:.2f}$'.format(kappa_R[kRi]))
plt.gca().invert_xaxis()
plt.title(r'Rate of Convergence for Case 2 FEM Interface Temperature $T(2\ell/\pi)$')
plt.xlabel(r'Left Mesh Size Per Unit Length ($\Delta x_L/\ell$)')
plt.ylabel('Percent Error (%)')
plt.legend(fontsize=6)
plt.show()

# Rate of Convergence Values
print('Rate of Convergence')
print('         ' + '-'*126 + ' ')
print('         |                         FDM                         |                                  FEM                                  |')
print('         ' + '-'*126 + '|')
print('         |          Case 1          |          Case 2          |               Case 1              |               Case 2              |')
print(' ' + '-'*134 + '|')
print('| kR/kL ||1stOrder|2ndOrder| T(l/2) |1stOrder|2ndOrder|T(2l/pi)|1stOrder|2ndOrder|WeakForm| T(l/2) |1stOrder|2ndOrder|WeakForm|T(2l/pi)|')
print('|' + '-'*134 + '|')
print('|' + '-'*134 + '|')
for kRi in range(11):
    print(f'|{kappa_R[kRi]:^7}||{FDM_1_convergence_first_order_list[kRi]:^8.4f}|{FDM_1_convergence_second_order_list[kRi]:^8.4f}|', end='')
    print(f'{FDM_1_convergence_interface_temp_list[kRi]:^8.4f}|{FDM_2_convergence_first_order_list[kRi]:^8.4f}|{FDM_2_convergence_second_order_list[kRi]:^8.4f}|', end='')
    print(f'{FDM_2_convergence_interface_temp_list[kRi]:^8.4f}|{FEM_1_convergence_first_order_list[kRi]:^8.4f}|{FEM_1_convergence_second_order_list[kRi]:^8.4f}|', end='')
    print(f'{FEM_1_convergence_weak_form_list[kRi]:^8.4f}|{FEM_1_convergence_interface_temp_list[kRi]:^8.4f}|{FEM_2_convergence_first_order_list[kRi]:^8.4f}|', end='')
    print(f'{FEM_2_convergence_second_order_list[kRi]:^8.4f}|{FEM_2_convergence_weak_form_list[kRi]:^8.4f}|{FEM_2_convergence_interface_temp_list[kRi]:^8.4f}|')
    if kRi < 10:
        print('|' + '-'*134 + '|')
    else:
        print(' ' + '-'*134 + ' ')
