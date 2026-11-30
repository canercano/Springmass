import numpy as np
from matplotlib import pyplot as plt
from scipy.optimize import curve_fit
from scipy.signal import find_peaks     


# Constants
g = 9.81
data_dir = "C:/Users/caner/Desktop/freechoicelab2/Springmass/data/"

file_names = ["data0.txt", "data100.txt", "data201.txt", "data301.txt"]
masses     = np.array([0, 0.100, 0.201, 0.301])  
err_masses = 0.00005                              

positions = []
err_positions = []

for i in range(len(file_names)):
    t, x, xerr = np.loadtxt(data_dir + file_names[i], skiprows=3, unpack=True)

    mean_position = np.mean(x)/100
    err_position = np.sqrt(np.mean(xerr)**2 + np.std(x)**2)/100

    positions.append(mean_position)
    err_positions.append(err_position)
    print(file_names[i], "Mean Position:", mean_position, "±", err_position)

Force = masses*g
err_F = err_masses*g

def model(x,k,b):
    return -k*x + b

popt, pcov = curve_fit(model, positions, Force, sigma=err_F,absolute_sigma = True)
k_stat, b = popt
err_k, err_b = np.sqrt(np.diag(pcov))
print("Fitted parameters: k =", k_stat, "±", err_k, ", b =", b, "±", err_b)

x_fit = np.linspace(min(positions), max(positions), 100)
plt.errorbar(positions, Force, xerr=err_positions, yerr=err_F, 
             fmt='o', label='Equilibrium Points', capsize=5)
plt.plot(x_fit, model(x_fit, *popt), 'r-', label=f'Best Fit Line with parameters k={k_stat:.3f}±{err_k:.3f}')
plt.xlabel('Position (m)')
plt.ylabel('Force (N)')
plt.title('Force vs Position')
plt.legend()
plt.show()

#Making Simulation of an Undamped Oscillatory Motion
#Constants
k_dynamicc = 10.759                 
m = 0.100
x0 = 0.0176
v0 = 0.0
dt = 0.001

t = np.arange(0, 20, dt) 
n = len(t)
x = np.zeros(n)
v = np.zeros(n)

x[0] = x0
v[0] = v0

for i in range (n-1):
    a = -k_dynamicc/m * x[i]
    v[i + 1] = v[i] + a * dt
    x[i + 1] = x[i] + v[i + 1] * dt

plt.plot(t, x, label='Simulation with k_dynamic', color='red')
plt.xlabel('Time (s)')
plt.ylabel('Position (m)')
plt.title('Undamped Oscillatory Motion')
plt.legend()

oscillation_extension = np.loadtxt(data_dir + "r1-extension.txt", skiprows=2, unpack=True)
oscillation_baseline = np.loadtxt(data_dir + "r1-baseline.txt", skiprows=2, unpack=True)

tt, xx, xxerr = oscillation_extension
tt_1, xx_1, xxerr_1 = oscillation_baseline


baseline = np.mean(xx_1)
oscillation_position = (xx - baseline)/100

err_baseline = np.sqrt(np.mean(xxerr_1)**2 + np.std(xx_1)**2)
oscillation_err_position = np.sqrt(xxerr**2 + err_baseline**2) / 100



print(oscillation_position[0])


plt.errorbar(tt, oscillation_position, yerr=oscillation_err_position, fmt='.', label='Oscillation Position of a 100 gram Mass', color="#00A8E8", capsize=1, alpha = 0.1)
plt.xlabel('Time (s)')
plt.ylabel('Position (m)')
plt.title('Oscillation Position of a 100 gram Mass vs Time')
plt.legend()
plt.show()



x_model = np.interp(tt, t, x)

# Residuals
residuals = oscillation_position - x_model

# Reduced chi-squared
chi2 = np.sum((residuals / oscillation_err_position)**2)
dof = len(tt) 
chi2_black = chi2 / dof
print("Reduced chi-squared:", chi2_black)

plt.errorbar(tt, residuals, yerr=oscillation_err_position, fmt='.', label=f'Residuals with Reduced Chi-squared = {chi2_black:.2f}', color = 'black',ecolor = 'red' ,capsize=1)
plt.xlabel('Time (s)')
plt.ylabel('Residuals')
plt.title('Residuals vs Time')
plt.legend()
plt.show()


#Comparison
#Real Data
peaks, _ = find_peaks(oscillation_position, distance = 20)
peak_times = tt[peaks]
periods = np.diff(peak_times)
T_meas = np.mean(periods)
err_T_meas = np.std(periods) / np.sqrt(len(periods))
f_meas = 1 / T_meas

#Simulation Data
sim_peaks, _ = find_peaks(x_model, distance = 20)
peak_times_sim = tt[sim_peaks]
periods_sim = np.diff(peak_times_sim)   
T_meas_sim = np.mean(periods_sim)
err_T_meas_sim = np.std(periods_sim) / np.sqrt(len(periods_sim))
f_meas_sim = 1 / T_meas_sim


k_dynamic = m * (2 * np.pi / T_meas)**2
k_dynamic_err = 2 * k_dynamic * err_T_meas / T_meas

angular_frequency = 2 * np.pi / T_meas
angular_frequency_err = 2 * np.pi * err_T_meas / T_meas**2

print("w_0 =", angular_frequency, "±", angular_frequency_err, "rad/s")
print("k_dynamic =", k_dynamic, "±", k_dynamic_err, "N/m")
print("T =", T_meas, "±", err_T_meas, "s")
print("f =", f_meas, "Hz")
print("T (Simulation) =", T_meas_sim, "±", err_T_meas_sim, "s")
print("f (Simulation) =", f_meas_sim, "Hz")

#Mechanical Energy of the System
E = 0.5 * m * v**2 + 0.5 * k_dynamic * x**2

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

# Energy vs time
ax1.plot(t, E)
ax1.axhline(E[0], color='k', linestyle='--', label='Initial Energy')
ax1.set_xlabel('Time (s)')
ax1.set_ylabel('Total mechanical energy (J)')
ax1.set_title('Energy of the simulation')
ax1.legend()

# Phase plane: velocity vs position
ax2.plot(x, v)
ax2.set_xlabel('Position (m)')
ax2.set_ylabel('Velocity (m/s)')
ax2.set_title('Phase-space trajectory')

plt.tight_layout()
plt.show()


print(positions)
print(err_positions)

