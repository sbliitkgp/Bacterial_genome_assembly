#!/opt/anaconda3/bin/python3 -w

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import odeint
import seaborn as sns
import scikit_posthocs as sp
import scipy.stats as stats
import scipy.optimize as sciopt
import seaborn as sns
import re
import os

base_dir = '/home/sayak/genome_analysis/salt_tolerance'

files = [
    'Salt_stress_Rep1.csv',
    'Salt_stress_Rep2.csv',
    'Salt_stress_Rep3.csv'
]

output_dir = 'results'
output_path = os.path.join(base_dir, output_dir)
os.makedirs(output_path, exist_ok=True)
sns.set_theme(style="whitegrid")

_CLIP_EXP = 700.0       # Safe exponent arg range for float64
_CLIP_LOG = 1e-12       # Min positive value for logs
_CLIP_DEN = 1e-12       # Min abs value for denominators
_CLIP_HUGE = 1e300      # Max finite magnitude for products

def capture_strain_rep(col_name):

    details = col_name.split('_')

    if len(details) == 3:

        strain = details[0]
        salt = details[1]
        replicate = details[2]
        match_salt = re.search(r"(\d+)%", salt)
        match_rep = re.search(r"rep(\d+)", replicate, re.IGNORECASE)

        salt_conc = match_salt.group(1) if match_salt else None
        rep_num = int(match_rep.group(1)) if match_rep else None

    else:
        strain = None
        salt_conc = None
        rep_num = None

    return strain, salt_conc, rep_num

def check_growth(time, log_biomass, threshold=1e-2):
    """
    Check if any growth has occurred or not.
    Draws a tangent to the curve using a rolling window of up to 6 data points, 
    and checks if the maximum slope increases significantly from the baseline.
    """

    if len(time) < 2:
        return False

    max_slope = -np.inf
    window_size = min(10, len(time))

    t_baseline = time[0:window_size]
    y_baseline = log_biomass[0:window_size]

    if len(set(y_baseline)) > 1:
        baseline_slope, _ = np.polyfit(t_baseline, y_baseline, 1)
    else:
        baseline_slope = 0.0
    
    for i in range(len(time) - window_size + 1):
        
        t_window = time[i : i + window_size]
        y_window = log_biomass[i : i + window_size]

        if len(set(y_window)) > 1:
            m, _ = np.polyfit(t_window, y_window, 1)
        else:
            m, _ = 0.0, y_window[0]

        if m > max_slope:
            max_slope = m

    if max_slope > (max(baseline_slope, 0) + threshold):
        return True
    else:
        return False

def richards_model(t, A, v, k, L):
    """
    Parameters:
        -> A = ln(xmax/x0) ; xmax = Carrying capacity (maximum biomass conc.) ; x0 = Initial biomass conc. (at time t=0)
        -> L = Lag time
        -> k = Growth rate
        -> v = Shape parameter
    Output: y = ln(x/x0)
    """

    with np.errstate(over='ignore', invalid='ignore'):
        A_safe = np.clip(A, _CLIP_DEN, None)
        v_safe = np.clip(v, -1 + _CLIP_DEN, None)

        term1 = (k / A_safe) * ((1 + v_safe)**(1 + (1 / v_safe))) * (L - t)
        term1 = np.clip(term1, -_CLIP_EXP, _CLIP_EXP)
        exp_term = np.exp(term1)
        exp_term = np.clip(exp_term, _CLIP_DEN, np.exp(_CLIP_EXP))

        base = 1 + (v_safe * np.exp(1 + v_safe) * exp_term)
        base = np.clip(base, _CLIP_DEN, None)

        y = A_safe * (base)**(-1 / v_safe)

        return np.nan_to_num(y, nan=np.inf, posinf=np.inf, neginf=-np.inf)

def generate_initial_guesses(time, biomass, log_biomass):
    """
    Generate the initial guesses of model parameters based on experimental data
    x0 : Initial biomass conc. (at time t=0)
    xmax : Maximum biomass conc.
    A : ln(xmax/x0)
    k : Draw tangent to curve using 4 data points, and find tangent with maximum slope (steepest ascent)
    L : Intersect steepest tangent with X-axis (time)
    """

    guesses = []

    y_data = log_biomass

    max_slope = -np.inf
    slope_intercept = None

    window_size = min(4, len(time) - 1)
    if window_size < 2:
        window_size = 2

    for i in range(len(time) - 3):
        t_window = time[i:i+window_size]
        y_window = y_data[i:i+window_size]

        if len(set(y_window)) > 1:
            m, c = np.polyfit(t_window, y_window, 1)
            if m > max_slope:
                max_slope = m
                slope_intercept = (m, c)

    k_guess = max(max_slope, 0)

    if slope_intercept is not None:
        m, c = slope_intercept
        if m != 0:
            L_guess = max(0, -c / m)
        else:
            L_guess = 0.0
    else:
        L_guess = 0.0

    xmax_guess = biomass[-1]
    x0_guess = np.min(biomass)
    A_guess = np.log(xmax_guess) - np.log(x0_guess)
    v_guess = 0.1

    guesses.append(A_guess)
    guesses.append(v_guess)
    guesses.append(k_guess)
    guesses.append(L_guess)

    return guesses

def loss_function(params, timepoints, log_biomass):
    """
    Calculates sum of squared residuals for each fit
    """

    A, v, k, L = params
    predicted = richards_model(timepoints, A, v, k, L)
    residuals = log_biomass - predicted

    return np.sum(residuals ** 2)

def fit_model(timepoints, biomass, log_biomass):
    """
    Fits the model to experimental data and estimates the parameters
    Method: Nelder-Mead downhill simplex algorithm to minimise squared residuals
    """

    initial_guess = generate_initial_guesses(timepoints, biomass, log_biomass)

    param_bounds = [
        (0.01, 3.0),                 # Bounds for A
        (0.01, 10.0),                # Bounds for v
        (0.0001, 1),                 # Bounds for k
        (0.0, timepoints[-10])       # Bounds for L (Lag time)
    ]

    try:
        result = sciopt.minimize(
            loss_function,
            initial_guess,
            args=(timepoints, log_biomass),
            method='L-BFGS-B',
            bounds=param_bounds
        )

        return result.x
    except:
        return initial_guess


## MAIN CODE!---------------------------------------------------------------------------------------------------------------------

results = []

for file in files:

    rep = file.split("_")[-1].split(".")[0]
    match = re.search(r"Rep(\d+)", rep)
    biorep_num = int(match.group(1)) if match else None

    if biorep_num:
        input_path = os.path.join(base_dir, file)

        try:
            df_all = pd.read_csv(input_path)
        except FileNotFoundError:
            print(f"File {input_path} not found. Skipping...")
            continue
        except Exception as e:
            print(f"Error reading {input_path}: {e}. Skipping...")
            continue

        for col in df_all.columns:

            if col != "Time":

                strain, salt_conc, techrep_num = capture_strain_rep(col)

                if strain and salt_conc and techrep_num:

                    replicate_num = (biorep_num - 1) * 2 + techrep_num
                    print(f'Analysing data of {strain} (Replicate {replicate_num}), grown on {salt_conc}% NaCl')

                    df = df_all[["Time", col]].copy()
                    df.dropna(inplace=True)

                    # Convert O.D. values to cell dry weight (mg/mL)
                    if strain == "DMSS5":
                        df = df.assign(Biomass = df[col] / 0.3056)
                    elif strain == "NCIB":
                        df = df.assign(Biomass = df[col] / 0.2483)

                    x0 = df['Biomass'].iloc[0]
                    df = df.assign(Log_biomass = np.log(df['Biomass']) - np.log(x0))

                    time = df["Time"].to_numpy()
                    biomass = df['Biomass'].to_numpy()
                    log_biomass = df["Log_biomass"].to_numpy()

                    y_label = "ln(X/X$_0$)"
                    ylim = 3

                    has_growth = check_growth(time, log_biomass)

                    if has_growth == False:
                        print(f"  -> No significant growth detected. Skipping fit.")

                        row = {
                            "Strain": strain,
                            "NaCl_conc": salt_conc,
                            "Replicate": replicate_num,
                            "A_fit": np.nan,
                            "xmax_fit": 0,
                            "k_fit": 0,
                            "L_fit": np.inf,
                            "v_fit": np.nan,
                            "Growth_Status": False
                        }

                        results.append(row)

                        f, ax1 = plt.subplots(1, figsize=(8, 6))
                        ax1.scatter(time, log_biomass, c="b", s=20, label="Observed (No Growth)")
                        ax1.set_ylabel(y_label, fontsize=16)
                        ax1.set_xlabel("Time (hours)", fontsize=16)
                        ax1.set_ylim(0, ylim)
                        ax1.spines["top"].set_visible(False)
                        ax1.spines["right"].set_visible(False)
                        ax1.legend()
                        plt.tight_layout()

                        filename = f"{strain}_NaCl{salt_conc}_rep{replicate_num}_NOGROWTH.pdf"
                        plt.savefig(os.path.join(output_path, filename))
                        plt.close()
                        
                        continue
                    
                    elif has_growth == True:

                        best_params = fit_model(time, biomass, log_biomass)
                        A_fit, v_fit, k_fit, L_fit = best_params

                        if L_fit > time[-1]:
                            print(f"  -> Warning: L_fit ({L_fit:.1f}) exceeds experiment length. Overriding to np.inf.")
                            L_fit = np.inf
                            A_fit, k_fit, v_fit = np.nan, np.nan, np.nan
                            growth_status = False
                        else:
                            growth_status = True

                        xmax_fit = x0 * np.exp(A_fit)

                        row = {
                            "Strain": strain,
                            "NaCl_conc": salt_conc,
                            "Replicate": replicate_num,
                            "A_fit": A_fit,
                            "xmax_fit": xmax_fit,
                            "k_fit": k_fit,
                            "L_fit": L_fit,
                            "v_fit": v_fit,
                            "Growth_Status": growth_status
                        }
                            
                        results.append(row)

                        t_model = np.linspace(time[0], time[-1], num=1000)
                        y_model = richards_model(t_model, *best_params)
                            
                        f, ax1 = plt.subplots(1, figsize=(8, 6))
                        ax1.scatter(time, log_biomass, c="b", s=20, label="Observed")
                        ax1.plot(t_model, y_model, color="r", linewidth=3, label="Fitted")

                        ax1.set_ylabel(y_label, fontsize=16)
                        ax1.set_xlabel("Time (hours)", fontsize=16)
                        ax1.set_ylim(0, ylim)
                        ax1.spines["top"].set_visible(False)
                        ax1.spines["right"].set_visible(False)
                        ax1.legend()

                        plt.tight_layout()

                        filename = f"{strain}_NaCl{salt_conc}_rep{replicate_num}.pdf"
                        plt.savefig(os.path.join(output_path, filename))
                        plt.close()

                else:
                    print(f'Could not capture details from {col}')
            else:
                continue
    else:
        print(f'Could not capture details from {file}')

model_df = pd.DataFrame(results)
model_df.sort_values(by=['Strain', 'NaCl_conc', 'Replicate'], inplace=True)
model_df['L_fit_inv'] = 1.0 / model_df['L_fit']
model_df.set_index('Strain', inplace=True)
model_df.to_csv(f'{base_dir}/Estimated_parameter_values.csv')

print("Complete!")