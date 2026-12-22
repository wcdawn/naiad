import numpy as np
import matplotlib.pyplot as plt
import sys
import scipy

import matplotlib

import flux_plot

matplotlib.rcParams["lines.linewidth"] = 2
# matplotlib.rcParams["mathtext.fontset"] = "stix"
# matplotlib.rcParams["font.family"] = "STIXGeneral"
matplotlib.rcParams["font.size"] = 14


def calc_nu0(ceq):
    f = lambda nu: 1.0 - ceq * nu * np.atan(1.0 / nu)
    return scipy.optimize.brentq(f, 0.1, 10.0)


def psi0(c, x, mu):
    nu0 = calc_nu0(c)
    a0plus = 0.5  # normalize such that phi(0) = 1
    return (
        a0plus
        * c
        * nu0
        / (nu0**2 + mu**2)
        * (nu0 * np.cos(x / nu0) + mu * np.sin(x / nu0))
    )


if __name__ == "__main__":

    # From Kaper, Lindeman, and Leaf
    b = {
        1.01: 8.3295135616,
        1.02: 5.6655054562,
        1.05: 3.300263772,
        1.10: 2.113309666,
        1.20: 1.289379285,
        1.30: 0.93772556,
        1.40: 0.73660355,
        1.40: 0.73660355,
        1.60: 0.51196298,
        2.00: 0.31102598,
    }

    fname = sys.argv[1]
    extension = "png"
    resolution = 600

    dat = np.loadtxt(fname, delimiter=",", skiprows=1)

    mu = dat[:, 0]
    psi = dat[:, 1:]

    # only plot non-zero values
    filt = psi[:, 0] > 0
    mu = mu[filt]
    psi = psi[filt, :]

    dat = np.loadtxt(
        "/Users/dawnwc/work/critical_slab/tools/psiangle_calc.csv", delimiter=","
    )
    ref_mu = dat[0, 1:]
    ref_psi = {}
    for i in range(1, dat.shape[0]):
        c = dat[i, 0]
        ref_psi[c] = dat[i, 1:]

    x, flux = flux_plot.load(fname.replace("angular_right", "flux"))
    # renormalize the flux to be unity at the origin
    dx0 = 2.0 * x[0]
    dx1 = 2.0 * (x[1] - dx0)
    f0 = -(flux[1, 0] - flux[0, 0]) * dx0 / (dx0 + dx1) + flux[0, 0]
    flux /= f0
    psi /= f0  # TODO

    c = 1.1

    print("INTEGRAL")
    int_psi_calc = np.sum(psi[:, 0]) / len(mu)  # NOTE: this is correct!
    int_psi0 = np.sum(psi0(c, b[c], mu)) / len(mu)
    int_psi = np.sum(ref_psi[c]) / len(ref_mu)
    # "average" actually corresponds to integral with a uniform quadrature
    print("psi_calc", "{:.6f}".format(int_psi_calc))
    print("psi0", "{:.6f}".format(int_psi0))
    print("psi", "{:.6f}".format(int_psi))
    print(int_psi / int_psi_calc)
    print(int_psi_calc / int_psi)

    plt.figure()
    for g in range(psi.shape[1]):
        plt.plot(mu, psi[:, g], label="Siren")
    plt.plot(mu, psi0(c, b[c], mu), label="$\\psi_0$")
    plt.plot(
        ref_mu,
        ref_psi[c],
        "-o",
        label="$\\psi$",
    )
    if psi.shape[1] <= 10:
        plt.legend()
    plt.xlabel("$\\mu$")
    plt.ylabel("$\\psi(\\mu)$")
    plt.title("Naiad Angular Flux Distribution")
    plt.tight_layout()
    plt.savefig(fname.replace("csv", extension), dpi=resolution)

    plt.show()
