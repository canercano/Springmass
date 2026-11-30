import numpy as np
from matplotlib import pyplot as plt
from scipy.optimize import curve_fit
from scipy.signal import find_peaks

g = 9.81
data_dir = "C:/Users/caner/Desktop/freechoicelab2/Springmass/data/"


m = 0.100
dt = 0.001
k_dynamics = []
k_dynamics_err = []
gammas = []
gamma_errs = []
chi2_total = 0
n_total = 0

for i in range(1, 6):
    oscillation_extension = np.loadtxt(data_dir + f"sec3-r{i}-extension.txt", skiprows=2, unpack=True)
    oscillation_baseline = np.loadtxt(data_dir + f"sec3-r{i}-baseline.txt", skiprows=2, unpack=True)

    tt, xx, xxerr = oscillation_extension
    tt_1, xx_1, xxerr_1 = oscillation_baseline

    baseline = np.mean(xx_1)
    oscillation_position = (xx - baseline)/100

    err_baseline = np.sqrt(np.mean(xxerr_1)**2 + np.std(xx_1)**2)
    oscillation_err_position = np.sqrt(xxerr**2 + err_baseline**2) / 100

    sample_dt = tt[1]- tt[0]
    peaks, _ = find_peaks(oscillation_position, distance=(0.35/sample_dt))

    peak_t = tt[peaks]
    peak_A = oscillation_position[peaks]
    sigma_A = oscillation_err_position[0]

    periods = np.diff(tt[peaks])
    T_meas = np.mean(periods)
    err_T_meas = np.std(periods) / np.sqrt(len(periods))

    omega_d = 2 * np.pi / T_meas                       
    omega_d_err = 2 * np.pi * err_T_meas / T_meas**2

    def line(t, lnA0, slope):
        return lnA0 + slope * t

    popt, pcov = curve_fit(line, peak_t, np.log(peak_A), sigma=sigma_A / peak_A, absolute_sigma=True)
    gamma = -popt[1]
    gamma_err = np.sqrt(pcov[1, 1])
    b = 2 * m * gamma
    
    err_b = 2 * m * gamma_err
    gammas.append(gamma)
    gamma_errs.append(gamma_err)

    print(f"Run {i}: b = {b:.4f} ± {err_b:.4f} kg/s")
    print(f"Run {i}: damping coefficient = {gamma:.4f} ± {gamma_err:.4f} 1/s")
    
    k_dynamic = m * (omega_d**2 + gamma**2)         
    k_dynamic_err = 2 * m * np.sqrt((omega_d * omega_d_err)**2 + (gamma * gamma_err)**2)
    k_dynamics.append(k_dynamic)
    k_dynamics_err.append(k_dynamic_err)
    print(f"Run {i}: T = {T_meas:.4f} ± {err_T_meas:.4f} s, k = {k_dynamic:.3f} ± {k_dynamic_err:.3f} N/m")



    t_start = tt[peaks[0]]
    x0, v0 = oscillation_position[peaks[0]], 0.0

    t = np.arange(t_start, tt[-1], dt)
    n = len(t)
    x = np.zeros(n)
    v = np.zeros(n)
    x[0] = x0
    v[0] = v0   
    
    for j in range(n - 1):                       
        a = -(k_dynamic / m) * x[j] - (b / m) * v[j]
        v[j + 1] = v[j] + a * dt
        x[j + 1] = x[j] + v[j + 1] * dt

    plt.errorbar(tt, oscillation_position, yerr=oscillation_err_position, fmt='.', label='Oscillation Position of a 100 gram Mass Damped', color="#00A8E8", capsize=1, alpha = 0.1)
    plt.plot(t, x, label='Simulation of Damped Motion', color='red')
    plt.xlabel('Time (s)')
    plt.ylabel('Oscillation Position of Damped 100 gram Mass')
    plt.title('Overlapped Oscillation Position and Damped Simulation of a 100g Mass')
    plt.legend()
    plt.tight_layout()
    plt.show()

    #Residuals
    mask = tt >= t_start
    x_model = np.interp(tt[mask], t, x)
    residuals = oscillation_position[mask] - x_model

    chi2 = np.sum((residuals / oscillation_err_position[mask])**2)
    chi2_total += chi2
    n_total += len(residuals)
    print(f"Run {i}: reduced chi-squared = {chi2 / len(residuals):.2f}")

    plt.errorbar(tt[mask], residuals, yerr=oscillation_err_position[mask], fmt='.', capsize=1, label= f'Residuals of Run{i} with Reduced Chi ={chi2 / len(residuals):.2f}', color = 'black', ecolor = 'red')
    plt.xlabel('Time (s)')
    plt.ylabel('Residuals (m)')
    plt.title(f'Residuals vs Time (Run {i})')
    plt.legend()
    plt.show()

k_dynamic_final = np.mean(k_dynamics)
k_dynamic_final_err = np.sqrt(k_dynamics_err[0]**2 + k_dynamics_err[1]**2 + k_dynamics_err[2]**2 + k_dynamics_err[3]**2+ k_dynamics_err[4]**2 )/ 5

gamma_mean = np.mean(gammas)
gamma_mean_err = np.sqrt(gamma_errs[0]**2 + gamma_errs[1]**2 + gamma_errs[2]**2 + gamma_errs[3]**2+ gamma_errs[4]**2 )/ 5
dof = n_total 
chi2_red_total = chi2_total / dof
print("Combined reduced chi-squared:", chi2_red_total)
print("Average damping coefficient =", gamma_mean, "±", gamma_mean_err, "1/s")
print("k_dynamic_mean =", k_dynamic_final, "±", k_dynamic_final_err,"N/m")
#Mechanical Energy of the System
E = 0.5 * m * v**2 + 0.5 * k_dynamic_final * x**2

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


