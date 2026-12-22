import numpy as np
import matplotlib.pyplot as plt
import sys

import matplotlib

matplotlib.rcParams["lines.linewidth"] = 2
# matplotlib.rcParams["mathtext.fontset"] = "stix"
# matplotlib.rcParams["font.family"] = "STIXGeneral"
matplotlib.rcParams["font.size"] = 14


def load(fname):
    dat = np.loadtxt(fname, delimiter=",", skiprows=1)
    x = dat[:, 0]
    flux = dat[:, 1:]
    return x, flux


if __name__ == "__main__":

    fname = sys.argv[1]
    extension = "png"
    resolution = 600

    # renormalize the flux to be unity at the origin
    dx0 = 2.0 * x[0]
    dx1 = 2.0 * (x[1] - dx0)
    f0 = -(flux[1, 0] - flux[0, 0]) * dx0 / (dx0 + dx1) + flux[0, 0]
    flux /= f0

    b = 2.113309666

    plt.figure()
    for g in range(flux.shape[1]):
        plt.plot(x, flux[:, g], label="g={:d}".format(g))
    plt.plot(
        b * np.array((0.25, 0.50, 0.75, 1.0)),
        np.array((0.95435566, 0.82074787, 0.60710163, 0.29143526)),
        "or",
        label="Reference",
    )
    plt.plot(
        b * np.array((0.25, 0.50, 0.75, 1.0)),
        np.array((0.952467, 0.819124, 0.605901, 0.290861)),
        "og",
        label="Mine",
    )
    if flux.shape[1] <= 10:
        plt.legend()
    plt.xlabel("x [cm]")
    plt.ylabel("Flux")
    plt.title("Naiad Flux")
    plt.tight_layout()
    plt.savefig(fname.replace("csv", extension), dpi=resolution)

    plt.show()
