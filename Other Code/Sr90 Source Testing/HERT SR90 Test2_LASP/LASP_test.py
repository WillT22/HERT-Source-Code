#%% Import Libraries
from matplotlib import ticker
import numpy as np
import scipy.io
import matplotlib.pyplot as plt
import pandas as pd
import scipy.constants as sc
from scipy.special import gamma
import scipy.integrate as integrate
from scipy.io import loadmat

FONT_SIZE = 20
plt.rcParams.update({
    'font.size': FONT_SIZE,          # Base font size
    'axes.titlesize': FONT_SIZE + 2, # Subplot titles
    'axes.labelsize': FONT_SIZE,     # Axis labels (L*, Time, Flux)
    'xtick.labelsize': FONT_SIZE,    # X-axis tick numbers
    'ytick.labelsize': FONT_SIZE,    # Y-axis tick numbers
    'legend.fontsize': FONT_SIZE,    # Legend text
    'figure.titlesize': FONT_SIZE + 4, # Main suptitle
    'legend.markerscale': 1.0
})


#%% Creating and Calculating Geometric Factors and Scale Factor for each insturment
# Data extracted and stripped of units/symbols
Inst_data = {
    'HERT': [33, 1.8, 6.00, 6.559],
    'REPTile': [52, 1.8, 3.70, 4.159],
    'REPTile-2': [51, 1.8, 3.70, 4.209],
    'MEET': [76, 0.6, 0.80, 1.059],
    'DART': [86.5, 0.75, 2.00, 2.259],
    'REPTile-3': [102, 1.626, 1.50, 2.159]
}

# Row indices with units strictly in the titles
index_labels = [
    'FOV (deg)',
    'Last tooth inner dia b (cm)',
    'Collimator length l (cm)',
    'Dist to source l* (cm)'
]

# Create the DataFrame
Inst_info = pd.DataFrame(Inst_data, index=index_labels)

# Create source parameters
source_diameter = 0.3 # cm
source_radius = source_diameter / 2 # cm
source_area = np.pi * source_radius**2 # cm^2

# Calculate the geometric factor for each instrument in cm^2 sr
a = Inst_info.loc['Last tooth inner dia b (cm)'] / 2.0
l = Inst_info.loc['Dist to source l* (cm)']
term1 = (l**2 + source_radius**2 + a**2)
term2 = np.sqrt(term1**2 - 4 * (source_radius**2) * (a**2))
Inst_info.loc['Geometric Factor (cm^2 sr)'] = (np.pi**2 / 2) * (term1 - term2)

# Calculate the relative scale factor (to HERT) for each instrument
Inst_info.loc['Relative Scale Factor'] = Inst_info.loc['Geometric Factor (cm^2 sr)'] / Inst_info.loc['Geometric Factor (cm^2 sr)']['HERT']

#%% Import effective energies for DART Be window
# Load MAT file
#mat_path = r"C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\DARTBe_Results_1000_new.mat"
#mat_path = r"C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\DARTBe_Results_1000_echannelv1.mat"
#mat_path = r"C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\DARTBe_Results_1000_025.mat"
#mat_path = r"C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\DARTBe_Results_1000_0385_DARTup.mat"
#mat_path = r"C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\DARTBe_Results_1000_0440_DARTdown.mat"
#mat_path = r"C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\electron_FS_31000_v2_noback_peakBowTie_DEff.mat"
mat_path = r"C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\HERTBe_Results_1000.mat"
#mat_path = r"C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\REPTile2Be_Results_1000_01.mat"
#mat_path = r"C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\REPTile3Be_Results_1000_01.mat"
mat_data = loadmat(mat_path)

# Extract 1D vectors
energy_edges = mat_data['energy_edges'].squeeze()
energy_midpoints = mat_data['energy_midpoints'].squeeze()
energy_channels = mat_data['energy_channels'].squeeze()
channel_width = energy_channels[:,1]-energy_channels[:,0]
detector_efficiency = mat_data['detector_efficiency'].squeeze()#/0.2*Inst_info['HERT']['Geometric Factor (cm^2 sr)']
detector_efficiency[np.isnan(detector_efficiency)] = 0

E_eff_DART = mat_data['E_eff'].squeeze()
differences = np.diff(E_eff_DART)
try:
    # We add 1 because np.diff shrinks the array by 1.
    break_index = np.where(differences <= 0)[0][0] + 1
except IndexError:
    # If the array is fully sorted, there is no negative difference.
    break_index = len(E_eff_DART)


# Extract geometric factor as guaranteed 2D matrix
channel_efficiency_LASP = np.atleast_2d(mat_data['geo_EC'])#/0.2*Inst_info['HERT']['Geometric Factor (cm^2 sr)']
channel_efficiency_LASP[np.isnan(channel_efficiency_LASP)] = 0
channel_efficiency_total_LASP = np.sum(channel_efficiency_LASP, axis=0)

bins_LASP = channel_efficiency_LASP.shape[-1]
bin_width = np.diff(energy_edges)

del mat_data  # Clean up memory

# Plot detector efficiency
# plt.figure(figsize=(12, 6))
# for detector in range(detector_efficiency.shape[0]):
#     plt.plot(energy_midpoints, detector_efficiency[detector, :], label=f'Detector {detector + 1}', linewidth=2)
# plt.xlim(0, 2.5)
# plt.xlabel("Kinetic Energy (MeV)")
# plt.ylabel("Detector Efficiency")
# plt.title("Detector Efficiency for DART Be Window")
# plt.legend(fontsize=16)
# plt.show()


#%% Import LASP test2 data and plot
# Load the file
USE_CTRL = False
mat_ctrl = scipy.io.loadmat(r"C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\HERTSR90Test2_CTRL.mat")
#mat = scipy.io.loadmat(r"C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\HERTSR90Test2.mat")
mat = scipy.io.loadmat(r"C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\HERT_SR90_No_RejectChan.mat")

# Flatten the (130, 1) matrix into a 1D 130-element array
counts_ctrl = mat_ctrl['SummedBinCounts'].flatten()
counts_raw = mat['SummedBinCounts'].flatten()
dt = counts_raw[-1]  # Last index is test time in seconds

# Extract requested variables
test_EC_counts_raw = counts_raw[:41]            # First 41 bins are energy channel counts per second
test_detector_counts_raw = counts_raw[-(2+8):-2]  # Bins 121–128 are counts per detector
duration_raw = counts_raw[-1]                       # Last index is test time in seconds

test_EC_counts_raw_error = np.sqrt(test_EC_counts_raw)
test_EC_countrate_raw = test_EC_counts_raw / dt
test_EC_countrate_raw_error = test_EC_counts_raw_error / dt

test_detector_counts_raw_error = np.sqrt(test_detector_counts_raw)
test_detector_countrate_raw = test_detector_counts_raw / dt
test_detector_countrate_raw_error = test_detector_counts_raw_error / dt

if USE_CTRL:
    test_EC_counts_ctrl = counts_ctrl[:41]            # First 41 bins are energy channel counts per second
    test_detector_counts_ctrl = counts_ctrl[-(2+8):-2]  # Bins 121–128 are counts per detector
    duration_ctrl = counts_ctrl[-1]                       # Last index is test time in seconds

    test_EC_counts_ctrl_error = np.sqrt(test_EC_counts_ctrl)
    test_EC_countrate_ctrl = test_EC_counts_ctrl / dt
    test_EC_countrate_ctrl_error = test_EC_counts_ctrl_error / dt

    test_detector_counts_ctrl_error = np.sqrt(test_detector_counts_ctrl)
    test_detector_countrate_ctrl = test_detector_counts_ctrl / dt
    test_detector_countrate_ctrl_error = test_detector_counts_ctrl_error / dt

    test_EC_countrate = (test_EC_counts_raw - test_EC_counts_ctrl) / dt
    test_EC_countrate[test_EC_countrate<0] = 0
    test_EC_countrate_error = np.sqrt(test_EC_counts_raw_error**2 + test_EC_counts_ctrl_error**2) / dt

    test_detector_countrate = (test_detector_counts_raw - test_detector_counts_ctrl) / dt
    test_detector_countrate[test_detector_countrate<0] = 0
    test_detector_countrate_error = np.sqrt(test_detector_counts_raw_error**2 + test_detector_counts_ctrl_error**2) / dt
else:
    test_EC_countrate = test_EC_countrate_raw
    #test_EC_countrate = test_EC_countrate / np.sum(test_EC_countrate)
    test_EC_countrate_error = test_EC_countrate_raw_error

    test_detector_countrate = test_detector_countrate_raw
    #test_detector_countrate = test_detector_countrate / test_detector_countrate[0]
    test_detector_countrate_error = test_detector_countrate_raw_error

print('Total count rate for test:', test_detector_countrate[0])


#%%
'''

        FERMI'S THEORY OF BETA DECAY SPECTRUM GENERATION

'''

#%% Fermi's Theory of Beta Decay
def fermi_theory(KE, Emax, Z, A, first_forbidden):
    """
    Calculates the Fermi theory prediction for the beta decay spectrum.

    Args:
        KE (numpy.ndarray): 1D array of kinetic energy range (MeV).
        Emax (float): Endpoint energy (MeV).  Maximum kinetic energy of the emitted beta particle.
        Z (int): Atomic number of the daughter nucleus.
        A (int): Atomic mass number of the daughter nucleus.
        first_forbidden (float): First forbidden shape factor coefficient (dimensionless, experimentally determined).
            Used to correct the spectrum shape for forbidden transitions.

    Returns:
        tuple:
            - N (numpy.ndarray): 1D array of the probability distribution as a function of KE.
              Has the same shape as KE.  Values are NaN where KE > Emax.
            - debug_vars (dict): A dictionary containing all local variables calculated within the function,
              useful for debugging and analysis.
    """
    # Electron mass in MeV:  Conversion from kg*m^2/s^2 (Joules) to MeV.
    e_E0 = sc.electron_mass * sc.c**2 / (sc.electron_volt * 1e6)

    N = np.zeros_like(KE)  # Initialize N with NaN values, same shape as KE.

    # Create a boolean mask for valid KE values.
    valid_ke_mask = (KE > 0) & (KE <= Emax)
    KE_valid = KE[valid_ke_mask]

    # Calculate values only for valid KE
    p = np.sqrt((KE_valid + e_E0)**2 - e_E0**2) / sc.c # Relativistic momentum of the electron.
    E = KE_valid + e_E0**2 # Relativistic energy of the electron.
    
    alpha = 1/137 # Fine-structure constant (dimensionless).
    S = np.sqrt(1 - alpha**2 * Z**2) # Relativistic correction factor.
    R = 1.2E-15 * A**(1/3) # Nuclear radius (meters).  Empirical formula.
    g = R / sc.hbar # dimensionless
    eta = (alpha * Z * E) / (p * sc.c) # Coulomb parameter (dimensionless).

    gamma_top = gamma(S + 1j * eta)
    gamma_bot = gamma(2 * S + 1)
    gamma_ratio = (gamma_top / gamma_bot)**2 # Fermi function related term.

    F = 2 * (1 + S) * (2 * p * g)**(2 * S - 2) * np.exp(sc.pi * eta) * (gamma_ratio * np.conj(gamma_ratio)) # Fermi function (dimensionless).
    #  Describes the Coulomb interaction between the emitted electron and the daughter nucleus.

    shape_factor = 1 + first_forbidden * E # Shape factor (dimensionless).
    #  Corrects the spectrum for first-forbidden transition

    N[valid_ke_mask] = p * E * (Emax - KE_valid)**2 * F * shape_factor
    #  Calculates the Fermi theory prediction for the beta spectrum.
    
    # Normalize N so that the integral over the valid KE range is 1
    integral_N = integrate.trapezoid(N[valid_ke_mask], KE_valid)  # Integrate only over valid KE
    N[valid_ke_mask] /= integral_N

    # Store local variables in a dictionary for debugging
    debug_vars = {'N': N, 'p': p, 'E': E, 'S': S, 'R': R, 'g': g, 'eta': eta, 
                  'gamma_ratio': gamma_ratio, 'Fermi': F, 'shape_factor': shape_factor, 'norm': integral_N}

    return N, debug_vars  # Return the dictionary

#%% Generate spectra
Beta_theory = {} # Dictionary to hold generated spectra data

# Create electron kinetic energy range
Beta_theory['KE'] = energy_midpoints

# Find probability distribution for Sr90 decay
Beta_theory['Sr90'], Beta_theory['sr90_debug_vars'] = fermi_theory(Beta_theory['KE'], 0.5459, 38, 90, -54E-3)
# Find probability distribution for Y90 decay
Beta_theory['Y90'], Beta_theory['y90_debug_vars'] = fermi_theory(Beta_theory['KE'], 2.2785, 39, 90, -7.2E-3)

Beta_theory['combined_spectrum'] = Beta_theory['Sr90'] + Beta_theory['Y90']

# Normalize probabilities according to combined spectrum
Beta_theory['norm_combined'] = integrate.trapezoid(Beta_theory['combined_spectrum'], Beta_theory['KE'])

Beta_theory['Sr90_normalized'] = Beta_theory['Sr90'] / Beta_theory['norm_combined'] 
Beta_theory['Y90_normalized'] = Beta_theory['Y90'] / Beta_theory['norm_combined'] 
Beta_theory['combined_normalized'] = Beta_theory['combined_spectrum'] / Beta_theory['norm_combined']

Beta_theory['Sr90_mean'] = np.sum(Beta_theory['KE'] * Beta_theory['Sr90']) / np.sum(Beta_theory['Sr90'])
Beta_theory['Sr90_mean_diff'] = np.abs((Beta_theory['Sr90_mean'] - 0.196) / 0.196) * 100
Beta_theory['Y90_mean'] = np.sum(Beta_theory['KE'] * Beta_theory['Y90']) / np.sum(Beta_theory['Y90'])
Beta_theory['Y90_mean_diff'] = np.abs((Beta_theory['Y90_mean'] - 0.933) / 0.933) * 100


# Plot Sr90 and Y90
fig, ax = plt.subplots(figsize=(12, 4))

Sr90_scatter = ax.scatter(Beta_theory['KE'], Beta_theory['Sr90'], label=r"Sr$^{90}$", color='C9')
Y90_scatter = ax.scatter(Beta_theory['KE'], Beta_theory['Y90'], label=r"Y$^{90}$", color='C4')

# Plot the sum, making it more prominent
combined_scatter = ax.scatter(Beta_theory['KE'], Beta_theory['combined_spectrum'], label="Combined", color='C1')

ax.set_xlim(0, 2.3)
plt.ylim(10**-2,10**1)
plt.yscale('log')
ax.set_xlabel("Kinetic Energy (MeV)")
ax.set_ylabel(f"Probability Distribution\n(Log Scale)", labelpad=6)
#ax.set_yticklabels([])
ax.set_title(r"Relative Beta Decay Spectra Contributions of Sr$^{90}$ and Y$^{90}$")
plt.grid(True)

# Add vertical lines for mean energies
plt.axvline(x=0.196, color='C9', linestyle='--', linewidth=3, label=r'$\text{Sr}^{90}$ Mean: 0.196 MeV')
plt.axvline(x=0.933, color='C4', linestyle='--', linewidth=3, label=r'$\text{Y}^{90}$ Mean: 0.933 MeV')
ax.legend(loc='upper right')
plt.show()

#%%
'''

        IMPORT THEORETICAL LASP BETA SPECTRUM DATA

'''

#%% Import LASP spectra
LASP_spectrum = {} # Dictionary to hold LASP data
LASP_spectrum['csv_data'] = np.genfromtxt('C:/Users/wzt0020/Box/HERT_Box/Sr90 Testing/Sr90Y90.csv', delimiter=',', filling_values=0)

# Original CSV Data (0.02 MeV bins)
LASP_spectrum['KE_orig'] = LASP_spectrum['csv_data'][:, 0]
LASP_spectrum['Sr90_flux_orig'] = LASP_spectrum['csv_data'][:, 1]
LASP_spectrum['Y90_flux_orig'] = LASP_spectrum['csv_data'][:, 2]
LASP_spectrum['combined_flux_orig'] = LASP_spectrum['csv_data'][:, 3]

total_counts_LASP = np.sum(LASP_spectrum['combined_flux_orig'])
LASP_norm_factor = integrate.trapezoid(LASP_spectrum['combined_flux_orig'], LASP_spectrum['KE_orig'])

LASP_spectrum['Sr90_flux_norm'] = LASP_spectrum['Sr90_flux_orig']/LASP_norm_factor
LASP_spectrum['Y90_flux_norm'] = LASP_spectrum['Y90_flux_orig']/LASP_norm_factor
LASP_spectrum['combined_flux_norm'] = LASP_spectrum['combined_flux_orig']/LASP_norm_factor

#%% Interpolate onto new logarithmic midpoints
LASP_spectrum['combined_flux_interp'] = np.interp(
    energy_midpoints,
    LASP_spectrum['KE_orig'],
    LASP_spectrum['combined_flux_norm'],
    left=0.0,
    right=0.0
)

LASP_spectrum['Sr90_flux_interp'] = np.interp(
    energy_midpoints,
    LASP_spectrum['KE_orig'],
    LASP_spectrum['Sr90_flux_norm'],
    left=0.0,
    right=0.0
)

LASP_spectrum['Y90_flux_interp'] = np.interp(
    energy_midpoints,
    LASP_spectrum['KE_orig'],
    LASP_spectrum['Y90_flux_norm'],
    left=0.0,
    right=0.0
)

#%% Combined Sr-90 / Y-90 PDFs with Toggleable Bowtie & GNLSM Overlays
mat_path = r"C:\Users\wzt0020\Box\My_Box\Fall 26\AGU26\custom_flux_model_export_plot_data.mat"
data = loadmat(mat_path)

# p2: Bowtie Analysis
bowtie_E    = data['bowtie_E'].ravel()
bowtie_j    = data['bowtie_j'].ravel()
bowtie_yneg = data['bowtie_yneg'].ravel()
bowtie_ypos = data['bowtie_ypos'].ravel()

# p3: GNLSM Fit
gnlsm_E     = data['gnlsm_E'].ravel()
gnlsm_flux  = data['gnlsm_flux'].ravel()
gnlsm_jsig  = data['gnlsm_jsig'].ravel()

del data

SHOW_BOWTIE      = True
SHOW_GNLSM       = True
NORMALIZE_TO_PDF = True   # Scales imported flux arrays to match the PDF y-axis

fig, ax = plt.subplots(figsize=(16, 4.5), layout='constrained') # 13,5 for beta decay PDFs, 

# Put thicker solid curves underneath and thinner/dashed curves on top
# ax.plot(
#     Beta_theory['KE'], Beta_theory['Sr90_normalized'],
#     linewidth=4, alpha=0.85, linestyle=':', color='C9', zorder=2, label=r'Sr$^{90}$ (Theory)'
# )
# ax.plot(
#     Beta_theory['KE'], Beta_theory['Y90_normalized'],
#     linewidth=4, alpha=0.85, linestyle=':', color='C4', zorder=2, label=r'Y$^{90}$ (Theory)'
# )
ax.plot(
    Beta_theory['KE'], Beta_theory['combined_normalized'],
    linewidth=5.5, alpha=0.9, color='C1', zorder=3, label=f'Sr-90/Y-90 \nBeta-Decay Theory'
)
ax.plot(
    energy_midpoints, LASP_spectrum['combined_flux_interp'],
    linewidth=5.5, alpha=0.9, linestyle='-.', color='C2', zorder=4, label='Measured Reference'
)

# Compute shared normalization factor if scaling flux inversions to PDF units
norm_factor = integrate.trapezoid(gnlsm_flux, gnlsm_E) if NORMALIZE_TO_PDF else 1.0

# Optional: GNLSM Fit (Crimson line + translucent 1-sigma confidence band)
if SHOW_GNLSM:
    g_flux = gnlsm_flux / norm_factor
    g_sig  = gnlsm_jsig / norm_factor
    g_low  = np.maximum(g_flux - g_sig, 1e-5)  # Prevent log-scale underflow

    ax.plot(
        gnlsm_E, g_flux,
        color='#D62728', linewidth=2.5, linestyle='-', zorder=6, label='GNLSM Reconstruction'
    )
    ax.fill_between(
        gnlsm_E, g_low, g_flux + g_sig,
        color='#D62728', alpha=0.18, zorder=5, label=f'GNLSM Reconstruction \n Error'
    )

# Optional: Bowtie Analysis (Discrete black-edged navy diamonds with error bars)
if SHOW_BOWTIE:
    b_j    = bowtie_j / norm_factor
    b_yneg = bowtie_yneg / norm_factor
    b_ypos = bowtie_ypos / norm_factor

    ax.errorbar(
        bowtie_E, b_j, yerr=[b_yneg, b_ypos],
        fmt='D', color='#003366', markerfacecolor='white',
        markeredgecolor='#003366', markeredgewidth=1.8, markersize=6.5,
        ecolor='black', elinewidth=1.6, capsize=4, capthick=1.6,
        zorder=7, label='Bowtie Reconstruction'
    )

# Vertical reference lines for mean beta energies
# ax.axvline(
#     x=0.196, color='C9', linestyle='--', linewidth=2.5, alpha=0.7, zorder=1,
#     label=r'Sr$^{90}$ Mean: 0.196 MeV'
# )
# ax.axvline(
#     x=0.933, color='C4', linestyle='--', linewidth=2.5, alpha=0.7, zorder=1,
#     label=r'Y$^{90}$ Mean: 0.933 MeV'
# )

ax.set_xlim(0.5, 2.5)
ax.set_ylim(1e-3, 1e1)

# Font size & put axes/grid layer on top of plotted lines
ax.tick_params(axis='both', which='both')
ax.set_axisbelow(False)

# Log-log scaling
#ax.set_xscale('log')
ax.set_yscale('log')

# Custom x-ticks formatted as plain numbers (0.5, 1, 1.5, ...) instead of 10^x
xticks = [0.5, 1, 1.5, 2, 2.5]
ax.set_xticks(xticks)
ax.xaxis.set_major_formatter(ticker.ScalarFormatter())
ax.xaxis.set_minor_formatter(plt.NullFormatter())  # Prevents overlapping minor tick labels

# Major grid on both axes; minor grid off on y-axis
ax.grid(True, which='major', axis='both')
ax.grid(True, which='minor', axis='x')
ax.grid(False, which='minor', axis='y')


ax.set_xlabel("Kinetic Energy (MeV)")
ax.set_ylabel(r"Probability Density ($\mathrm{MeV}^{-1}$)", labelpad=6)
ax.set_title(r"Beta Decay Probability Density Functions of Sr$^{90}$ and Y$^{90}$", pad=20)
ax.grid(True, which='both', linestyle='--', alpha=0.4)

ax.legend(loc='center left', bbox_to_anchor=(1.01, 0.5), frameon=True)
plt.show()

#%% Calculate Expected LASP Flux
lda = np.log(2) / 28.91  # Decay constant for Sr90 in years
decay_ratio = np.exp(-lda * (2026 - 2022))

LASP_rate_EC = np.zeros(channel_efficiency_LASP.shape[0])
for channel in range(channel_efficiency_LASP.shape[0]):
    LASP_rate_EC[channel] = np.sum(channel_efficiency_LASP[channel,:]*Beta_theory['combined_normalized']*bin_width)

Beta_scale_factor = 765 # REPTile: 900, REPTile-2: 100/5000, DART Up: 340, DART down: 246, MEET: 400, REPTile-3 = 255
print(f"Beta Decay Theory Scale Factor: {int(Beta_scale_factor)}")
Beta_theory['Sr90_today'] = Beta_theory['Sr90_normalized'] * Beta_scale_factor
Beta_theory['Y90_today'] = Beta_theory['Y90_normalized'] * Beta_scale_factor
Beta_theory['combined_today'] = Beta_theory['combined_normalized'] * Beta_scale_factor

scale_factor = Beta_scale_factor # / 0.02  # Khoo2022: 5000, Hogan2024: 20000, energy bin width dependent
print(f"LASP Scale Factor: {int(scale_factor)}")
LASP_spectrum['Sr90_today'] = LASP_spectrum['Sr90_flux_interp'] * scale_factor
LASP_spectrum['Y90_today'] = LASP_spectrum['Y90_flux_interp'] * scale_factor
LASP_spectrum['combined_today'] = LASP_spectrum['combined_flux_interp'] * scale_factor

# Plot Today scaled Sr90 and Y90
fig, ax = plt.subplots(figsize=(14, 4)) 
theory_scatter = ax.plot(energy_midpoints, Beta_theory['combined_today'], 
                        linewidth=5, label=f"Theory x{int(Beta_scale_factor)}", color='C1')
# theory_throughHERT = ax.plot(energy_midpoints, Beta_theory['combined_today']*channel_efficiency_total_LASP, 
#                         linestyle='--', linewidth=5, label="HERT Response", color='C1')
combined_scatter = ax.plot(energy_midpoints, LASP_spectrum['combined_today'],
                        linewidth=5, label=f"LASP x{int(scale_factor)}", color='C2')

ax.set_xlim(0, 2.5)
ax.set_xlabel("Kinetic Energy (MeV)")
ax.set_ylabel(r'Source Activity ($\# / \text{s} / \text{ MeV}$)')
ax.tick_params(axis='both', which='both')
#ax.set_title("Today's LASP Beta Decay Spectra of Sr90 and Y90")
ax.grid(True)

plt.ylim(10**-2,10**5)
plt.yscale('log')
major_ticks = 10**np.arange(np.log10(10**-2), np.log10(10**5) + 1)
ax.set_yticks(major_ticks)
ax.legend(fontsize=20)
ax.set_title(r"Beta Decay Spectra of Sr$^{90}$ and Y$^{90}$", pad=12)
plt.show()


#%% Compare theoretical and measured counts for each energy channel
LASP_count_rate_EC = np.zeros(channel_efficiency_LASP.shape[0])
for channel in range(channel_efficiency_LASP.shape[0]):
    LASP_count_rate_EC[channel] = np.sum(channel_efficiency_LASP[channel,:]*LASP_spectrum['combined_today']*bin_width)

# normalize to total counts
total_counts = np.sum(LASP_count_rate_EC)
#LASP_count_rate_EC /= total_counts

print(f"Total Count Rate: {int(np.ceil(np.sum(LASP_count_rate_EC)))} #/s")

channels = np.arange(1, channel_efficiency_LASP.shape[0] + 1, dtype=int)
last_channel = 26
channel_counts = LASP_count_rate_EC * dt
channel_counts_error = np.sqrt(channel_counts)
channel_countrate = channel_counts / dt
channel_countrate_error = channel_counts_error / dt

width = 0.38  # Width of each bar
capsize = 6   # Proportional capsize for side-by-side bars

fig, ax1 = plt.subplots(figsize=(12, 5))

# 1. Plot Theoretical Counts (Shifted Left)
ax1.bar(
    channels - width / 2, 
    channel_countrate, 
    width=width,
    yerr=channel_countrate_error, 
    color='C2', 
    edgecolor='black',
    linewidth=1.0,
    capsize=capsize,
    error_kw={
        'ecolor': 'black',
        'elinewidth': 1.5,
        'capthick': 1.5
    },
    label='Theoretical'
)

# 2. Plot Measured Counts (Shifted Right)
ax1.bar(
    channels + width / 2, 
    test_EC_countrate, 
    width=width,
    yerr=test_EC_countrate_error, 
    color='C3', 
    edgecolor='black',
    linewidth=1.0,
    capsize=capsize,
    error_kw={
        'ecolor': 'black',
        'elinewidth': 1.5,
        'capthick': 1.5
    },
    label='Measured'
)

# Configure Bottom Axis & Log Scaling
ax1.set_xlabel('Channel Number')
ax1.set_ylabel('Normalized Counts',labelpad=12)
#ax1.set_ylabel('Count Rate (counts/s)',labelpad=12)
#ax1.set_yscale('log')
ax1.set_ylim(0, None)
ax1.set_xticks(channels)
ax1.set_xlim(0.3, last_channel + 0.7)
#ax1.tick_params(axis='y', labelleft=False, left=False)  # hides labels and tick marks
ax1.grid(True, which="major", ls="--", alpha=0.5)

# 3. Create Twinned Axis for Effective Energies (Top)
ax2 = ax1.twiny()
ax2.set_xlim(ax1.get_xlim())

# Slice the arrays so we only place ticks/labels for the visible channels
visible_channels = channels[:last_channel]
visible_energies = E_eff_DART[:last_channel]
ax2.set_xticks(visible_channels)
ax2.set_xlabel('Effective Energy (MeV)', labelpad=10)
ax2.set_xticklabels(
    [f'{e:.2f}' if i % 2 == 0 else '' for i, e in enumerate(visible_energies)], 
    rotation=45, 
    ha='left'
)
ax1.legend(loc='upper right')
plt.tight_layout()
plt.show()

# Mask: True ONLY if BOTH theoretical and measured counts are > 0
valid_channel_mask = (channel_countrate > 0.1) & (test_EC_countrate > 0.1)

with np.errstate(divide='ignore', invalid='ignore'):
    # 1-sigma Poisson % uncertainties (requires count > 0)
    theo_stat_err = np.where(
        channel_countrate > 0, 
        (np.sqrt(channel_countrate) / channel_countrate) * 100, 
        np.nan
    )
    meas_stat_err = np.where(
        test_EC_countrate > 0, 
        (np.sqrt(test_EC_countrate) / test_EC_countrate) * 100, 
        np.nan
    )
    
    # % Relative Difference (returns NaN if EITHER count is 0)
    rel_diff_pct = np.where(
        valid_channel_mask, 
        ((test_EC_countrate - channel_countrate) / channel_countrate) * 100, 
        np.nan
    )

# Formatters for displaying clean 'N/A' instead of NaN
def fmt_pct(val):
    return 'N/A' if np.isnan(val) or np.isinf(val) else f"{val:+.2f}%"

def fmt_stat_err(val):
    return 'N/A' if np.isnan(val) or np.isinf(val) else f"{val:.2f}%"

# Construct DataFrame
df_summary = pd.DataFrame({
    'Channel': channels[valid_channel_mask],
    'Theoretical Count Rate': channel_countrate[valid_channel_mask],
    'Measured Count Rate': test_EC_countrate[valid_channel_mask],
    '% Rel Difference': rel_diff_pct[valid_channel_mask]
})

print(df_summary.to_string(index=False, formatters={
    'Theoretical Count Rate': '{:,.0f}'.format,
    'Measured Count Rate': '{:,.0f}'.format,
    '% Rel Difference': fmt_pct
}))


#%% Compare theoretical and measured counts for each detectors
detector_number = np.linspace(1, len(detector_efficiency), len(detector_efficiency))
inst_scale_factor = Inst_info.loc['Relative Scale Factor']['HERT']

raw_detector_countrate = np.zeros(detector_efficiency.shape[0])
for detector in range(detector_efficiency.shape[0]):
    raw_detector_countrate[detector] = np.sum(detector_efficiency[detector,:]*LASP_spectrum['combined_today']*bin_width)

detector_countrate = np.array([
    *raw_detector_countrate[:6],                        # Detectors 1-6
    raw_detector_countrate[6] + raw_detector_countrate[7], # Detectors 7 & 8 combined
    raw_detector_countrate[8]                           # Detector 9
]) * inst_scale_factor
#detector_countrate /= detector_countrate[0]  # Normalize to D1

detector_counts = detector_countrate * dt
detector_counts_error = np.sqrt(detector_counts)
detector_countrate_error = detector_counts_error / dt

x_locs = np.arange(1, len(detector_countrate) + 1)
detector_labels = ['1', '2', '3', '4', '5', '6', '7 & 8', '9']

width = 0.38  # Width of each bar
capsize = 10   # Proportional capsize for side-by-side bars

fig, ax = plt.subplots(figsize=(12, 12))

# Plot Theory (Left)
theory_bar = ax.bar(
    x_locs - width / 2, 
    detector_countrate, 
    width=width,
    yerr=detector_countrate_error, 
    color='C2', 
    error_kw={
        'elinewidth': 1.5,  # Thicker vertical error lines
        'capthick': 1.5     # Thicker horizontal cap lines
    },
    ecolor='black',
    capsize=capsize,
    label='Theoretical'
)

# Plot Measurement (Right)
measure_bar = ax.bar(
    x_locs + width / 2, 
    test_detector_countrate, 
    width=width,
    yerr=test_detector_countrate_error, 
    color='C3', 
    error_kw={
        'elinewidth': 1.5,  # Thicker vertical error lines
        'capthick': 1.5     # Thicker horizontal cap lines
    },
    ecolor='black',
    capsize=capsize,
    label='Measured'
)

ax.set_xlabel("Detector Number")
ax.set_ylabel("Count Rate (#/second)")
ax.set_xticks(x_locs)
ax.set_xticklabels(detector_labels)
#ax.set_yscale('log')
plt.xlim(0, 4.5)
plt.ylim(0, 1.2)
ax.grid(True, which="both", ls="--", alpha=0.5)
ax.legend(loc='upper center')
plt.show()

# Mask: True ONLY if BOTH theoretical and measured counts are > 0
valid_diff_mask = (detector_countrate > 0) & (test_detector_countrate > 0)

with np.errstate(divide='ignore', invalid='ignore'):
    # 1-sigma Poisson % uncertainties (requires count > 0)
    theo_stat_err = np.where(
        detector_countrate > 0, 
        (np.sqrt(detector_countrate) / detector_countrate) * 100, 
        np.nan
    )
    meas_stat_err = np.where(
        test_detector_countrate > 0, 
        (np.sqrt(test_detector_countrate) / test_detector_countrate) * 100, 
        np.nan
    )
    
    # % Relative Difference (returns NaN if EITHER count is 0)
    rel_diff_pct = np.where(
        valid_diff_mask, 
        ((test_detector_countrate - detector_countrate) / detector_countrate) * 100, 
        np.nan
    )

# Formatters for displaying clean 'N/A' instead of NaN
def fmt_pct(val):
    return 'N/A' if np.isnan(val) or np.isinf(val) else f"{val:+.2f}%"

def fmt_stat_err(val):
    return 'N/A' if np.isnan(val) or np.isinf(val) else f"{val:.2f}%"

# Construct DataFrame
df_summary = pd.DataFrame({
    'Detector': detector_labels,
    'Theoretical Count Rate': detector_countrate,
    'Measured Count Rate': test_detector_countrate,
    '% Rel Difference': rel_diff_pct
})

print(df_summary.to_string(index=False, formatters={
    'Theoretical Count Rate': '{:,.0f}'.format,
    'Measured Count Rate': '{:,.0f}'.format,
    '% Rel Difference': fmt_pct
}))


#%% Find the Be Window scales
import numpy as np
from scipy.io import loadmat

def load_efficiency_mat(mat_path, scale_factor=1.0):
    """Extracts detector/channel efficiencies and energy grids from a .mat file."""
    mat_data = loadmat(mat_path)

    # Extract 1D vectors
    energy_edges = mat_data['energy_edges'].squeeze()
    energy_midpoints = mat_data['energy_midpoints'].squeeze()
    energy_channels = mat_data['energy_channels'].squeeze()

    detector_efficiency = mat_data['detector_efficiency'].squeeze() * scale_factor
    detector_efficiency[np.isnan(detector_efficiency)] = 0

    E_eff = mat_data['E_eff'].squeeze()
    differences = np.diff(E_eff)
    try:
        break_index = np.where(differences <= 0)[0][0] + 1
    except IndexError:
        break_index = len(E_eff)

    # Extract geometric factor / channel efficiency as guaranteed 2D matrix
    channel_efficiency = np.atleast_2d(mat_data['geo_EC']) * scale_factor
    channel_efficiency[np.isnan(channel_efficiency)] = 0
    channel_efficiency_total = np.sum(channel_efficiency, axis=0)

    bins = channel_efficiency.shape[-1]
    bin_width = np.diff(energy_edges)

    del mat_data  # Clean up memory

    return {
        'energy_edges': energy_edges,
        'energy_midpoints': energy_midpoints,
        'energy_channels': energy_channels,
        'detector_efficiency': detector_efficiency,
        'E_eff': E_eff,
        'break_index': break_index,
        'channel_efficiency': channel_efficiency,
        'channel_efficiency_total': channel_efficiency_total,
        'bins': bins,
        'bin_width': bin_width,
    }

# --- File Paths ---
mat_files = {
    'Be05':  r"C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\DARTBe_Results_1000_new.mat",
    'Be15':  r"C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\electron_FS_31000_v2_noback_peakBowTie_DEff.mat",
    'Be03':  r"C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\REPTile2Be_Results_1000_01.mat",
    'Be001': r"C:\Users\wzt0020\Box\HERT_Box\Sr90 Testing\HERT SR90 Test2_LASP\REPTile3Be_Results_1000_01.mat",
}

# --- Load All Files ---
be15_scale = Inst_info['HERT']['Geometric Factor (cm^2 sr)'] / 0.2

eff_data = {
    name: load_efficiency_mat(path, scale_factor=(be15_scale if name == 'Be15' else 1.0))
    for name, path in mat_files.items()
}

LASP_Be_totals = {
    name: np.sum(data['channel_efficiency_total'] * LASP_spectrum['combined_today'] * data['bin_width'])
    for name, data in eff_data.items()
}

print("--- LASP Be Window Summed Totals ---")
for name, total in LASP_Be_totals.items():
    print(f"  {name} Total: {total:.4f}")

Be_window_scale = {
    Be_window: total / LASP_Be_totals['Be05']
    for Be_window, total in LASP_Be_totals.items()
}

print("\n--- Be Window Scale (Relative to Be05) ---")
for name, scale in Be_window_scale.items():
    print(f"  {name} Scale: {scale:.4f}")

# %%
