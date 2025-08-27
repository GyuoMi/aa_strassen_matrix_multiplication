import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import sys

# --- Configuration ---
CSV_FILENAME = "results.csv"
LINEAR_PLOT_FILENAME = "runtime_comparison_linear_seconds.png"
LOGLOG_PLOT_FILENAME = "runtime_comparison_loglog_seconds.png"

def plot_simulation_results(filename):
    """
    Reads simulation results and generates plots with the y-axis in seconds.
    """
    try:
        df = pd.read_csv(filename)
    except FileNotFoundError:
        print(f"Error: The file '{filename}' was not found.")
        print("Please ensure the simulation has been run and results.csv exists.")
        sys.exit(1)

    # --- Convert time from microseconds to seconds ---
    # This is the key change for the y-axis unit.
    df['time_seconds'] = df['time_microseconds'] / 1_000_000.0

    # --- Plot 1: Linear Scale Comparison (in Seconds) ---
    print(f"Generating linear plot: {LINEAR_PLOT_FILENAME}")
    sns.set_theme(style="whitegrid")
    plt.figure(figsize=(10, 6))

    linear_plot = sns.lineplot(
        data=df,
        x="dimension",
        y="time_seconds",  # Use the new 'time_seconds' column
        hue="algorithm",
        style="algorithm",
        markers=True,
        dashes=False
    )

    linear_plot.set_title('Algorithm Performance Comparison (Linear Scale)', fontsize=16)
    linear_plot.set_xlabel('Matrix Dimension (n)', fontsize=12)
    linear_plot.set_ylabel('Average Time (seconds)', fontsize=12) # Updated label
    plt.legend(title='Algorithm')
    plt.savefig(LINEAR_PLOT_FILENAME)
    plt.close()

    # --- Plot 2: Log-Log Scale Comparison (in Seconds) ---
    print(f"Generating log-log plot: {LOGLOG_PLOT_FILENAME}")
    plt.figure(figsize=(10, 6))

    # Filter out zero or negative time values for the log scale to work correctly
    df_log = df[df['time_seconds'] > 0].copy()

    loglog_plot = sns.lineplot(
        data=df_log,
        x="dimension",
        y="time_seconds",  # Use the new 'time_seconds' column
        hue="algorithm",
        style="algorithm",
        markers=True,
        dashes=False
    )

    loglog_plot.set_xscale('log')
    loglog_plot.set_yscale('log')
    loglog_plot.set_title('Algorithm Performance Comparison (Log-Log Scale)', fontsize=16)
    loglog_plot.set_xlabel('Log(Matrix Dimension)', fontsize=12)
    loglog_plot.set_ylabel('Log(Average Time in Seconds)', fontsize=12) # Updated label
    plt.legend(title='Algorithm')
    plt.savefig(LOGLOG_PLOT_FILENAME)
    plt.close()

    print("\nPlotting complete.")
    print(f"'{LINEAR_PLOT_FILENAME}' and '{LOGLOG_PLOT_FILENAME}' have been created.")

if __name__ == "__main__":
    plot_simulation_results(CSV_FILENAME)
