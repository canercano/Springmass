import numpy as np
from matplotlib import pyplot as plt
from scipy.optimize import curve_fit
from scipy.signal import find_peaks

m = 0.100
g = 9.81
data_dir = "C:/Users/caner/Desktop/freechoicelab2/Springmass/data/"

w0 = []
w0_err = []


for i in range(1, 6):
    oscillation_extension = np.loadtxt(data_dir + f"r{i}-extension.txt", skiprows=2, unpack=True)
    oscillation_baseline = np.loadtxt(data_dir + f"r{i}-baseline.txt", skiprows=2, unpack=True)

    tt, xx, xxerr = oscillation_extension
    tt_1, xx_1, xxerr_1 = oscillation_baseline

    baseline = np.mean(xx_1)
    oscillation_position = (xx - baseline)/100

    err_baseline = np.sqrt(np.mean(xxerr_1)**2 + np.std(xx_1)**2)
    oscillation_err_position = np.sqrt(xxerr**2 + err_baseline**2) / 100

    
    plt.errorbar(tt, oscillation_position, yerr=oscillation_err_position, fmt='.', label=f'Oscillation Position of a 100 gram Mass (Run {i})', capsize=1)
    plt.xlabel('Time (s)')
    plt.ylabel('Position (m)')
    plt.title(f'Oscillation Position of a 100 gram Mass vs Time (Run {i})')
    plt.legend()
    plt.show()
    
    peaks, _ = find_peaks(oscillation_position, distance = 20)
    peak_times = tt[peaks]
    periods = np.diff(peak_times)

    T_meas = np.mean(periods)
    err_T_meas = np.std(periods) / np.sqrt(len(periods))

    f_meas = 1 / T_meas
    f_meas_err = err_T_meas / T_meas**2

    k_dynamic = m * (2 * np.pi / T_meas)**2
    k_dynamic_err = 2 * k_dynamic * err_T_meas / T_meas

    angular_frequency = 2 * np.pi / T_meas
    angular_frequency_err = 2 * np.pi * err_T_meas / T_meas**2
    w0.append(angular_frequency)
    w0_err.append(angular_frequency_err)

    print("w_0 =", angular_frequency, "±", angular_frequency_err, "rad/s")
    print("k_dynamic =", k_dynamic, "±", k_dynamic_err, "N/m")
    print("T =", T_meas, "±", err_T_meas, "s")
    print("f =", f_meas, "Hz ±", f_meas_err, "Hz")


w0_mean = np.mean(w0)
w0_err_propagated = np.sqrt(w0_err[0]**2 + w0_err[1]**2 + w0_err[2]**2 + w0_err[3]**2+ w0_err[4]**2 )/ 5
print("Mean w_0 =", w0_mean, "±", w0_err_propagated, "rad/s")
