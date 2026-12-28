import os
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import matplotlib as mpl

mpl.rcParams.update({
    "font.size": 10,
    "axes.labelsize": 12,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "legend.fontsize": 10,
})

plt.rcParams.update({
    "figure.facecolor": "none",
    "axes.facecolor": "none",
    "savefig.facecolor": "none",
    "svg.fonttype": "none",
})

# Run from test/equilibrium, after test-CEA and test-nozzle: reference/<mechanism>.dat (Cantera, test-equilCXX) against
# <mechanism>/FLINT-CEA.txt (test-CEA), and reference/ZK-nozzle.dat against nozzle/FLINT-nozzle.dat (test-nozzle)
root_dir = "./"
output_dir = "../../docs/verification/images/"

mechanisms = sorted(f[:-4] for f in os.listdir(os.path.join(root_dir, "reference")) if f.endswith(".dat") and not f.endswith(("-species.dat", "-nozzle.dat")))

# -------------------------------------------------------
# Function to read two-column data file
# -------------------------------------------------------
def read_two_column_file(filepath):
    x, y = [], []
    with open(filepath, "r") as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) == 2:
                try:
                    x.append(float(parts[0]))
                    y.append(float(parts[1]))
                except ValueError:
                    continue
    return x, y


# -------------------------------------------------------

for folder_name in mechanisms:
    ref_file = os.path.join(root_dir, "reference", f"{folder_name}.dat")
    flint_file = os.path.join(root_dir, folder_name, "FLINT-CEA.txt")
    if not os.path.exists(flint_file):
        print(f"FLINT file {flint_file} not found (run test-CEA)")
        continue

    ref_time, ref_temp = read_two_column_file(ref_file)
    flint_time, flint_temp = read_two_column_file(flint_file)
    with open(ref_file) as f:
        pressure_sweep = any(line.startswith("# p [Pa]") for line in f)

    # -------- Plot --------
    fig, ax = plt.subplots(figsize=(5, 4), facecolor="none")
    ax.set_facecolor("none")

    # Cantera (reference)
    ax.plot(
        ref_time,
        ref_temp,
        label="Cantera",
        color="gray",
        linestyle="None",
        marker="D",
        markevery=50,
        markersize=4
    )

    # FLINT
    ax.plot(
        flint_time,
        flint_temp,
        label="FLINT",
        color="green",
        linestyle="-"
    )

    ax.set_xscale("log")
    ax.set_xlabel("Pressure [Pa]" if pressure_sweep else "Mixture Ratio")
    ax.set_ylabel("Temperature")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    out_file = os.path.join(output_dir, f"{folder_name}-eq.svg")

    # Uncomment to save
    plt.savefig(out_file, bbox_inches="tight", transparent=True)
    plt.close(fig)


    # Largest relative difference from Cantera over the sweep: the table of docs/verification/index.md
    error = max(abs(T/T_ref - 1) for T, T_ref in zip(flint_temp, ref_temp))
    print(f"Processed {folder_name}: equilibrium temperature within {error:.1e}")


# -------------------------------------------------------
# The rocket nozzle, after the throat: temperature and specific impulse in vacuum
# -------------------------------------------------------
def read_nozzle(filepath):
    """{name of the column: values}; the names are in the last line of comment"""
    with open(filepath) as f:
        lines = f.read().splitlines()
    names = [line for line in lines if line.startswith("#")][-1].lstrip("# ").split()
    rows = [[float(v) for v in line.split()] for line in lines if not line.startswith("#")]
    return dict(zip(names, map(list, zip(*rows))))


def temperature(d, flow, i):
    return d["T_" + flow][i]


def impulse(d, flow, i):
    u = d["u_" + flow][i]
    return (u + d["p_" + flow][i]/(d["rho"][i]*u))/9.80665


if not os.path.exists("nozzle/FLINT-nozzle.dat"):
    print("FLINT file nozzle/FLINT-nozzle.dat not found (run test-nozzle)")
else:
    ref, flint = read_nozzle("reference/ZK-nozzle.dat"), read_nozzle("nozzle/FLINT-nozzle.dat")
    for name, quantity, label in (("temperature", temperature, "Temperature [K]"), ("impulse", impulse, "Specific impulse [s]")):
        fig, ax = plt.subplots(figsize=(5, 4), facecolor="none")
        ax.set_facecolor("none")
        for flow, title, line in (("eq", "in equilibrium", "-"), ("fr", "frozen", "--")):
            for d, series, style in ((ref, "Cantera", dict(color="gray", linestyle="None", marker="D", markersize=4)),
                                     (flint, "FLINT", dict(color="green", linestyle=line))):
                after = [i for i in range(len(d["rho"])) if d["u_" + flow][i] > d["a_" + flow][i]]
                ax.plot([d["area_" + flow][i] for i in after], [quantity(d, flow, i) for i in after],
                        label="Cantera" if series == "Cantera" and flow == "eq" else
                              None if series == "Cantera" else f"FLINT, {title}", **style)
        ax.set_xscale("log")
        ax.set_xlabel("Area / area of the throat")
        ax.set_ylabel(label)
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.3)
        plt.savefig(os.path.join(output_dir, f"nozzle-{name}.svg"), bbox_inches="tight", transparent=True)
        plt.close(fig)
    print("Processed the nozzle")
