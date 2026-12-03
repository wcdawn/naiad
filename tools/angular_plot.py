import numpy as np
import matplotlib.pyplot as plt
import sys

import plot_settings

if __name__ == "__main__":

    fname = sys.argv[1]
    extension = "png"
    resolution = 600

    dat = np.loadtxt(fname, delimiter=",", skiprows=1)

    mu = dat[:, 0]
    psi = dat[:, 1:]

    # only plot non-zero values
    # filt = psi[:,0] > 0
    # mu = mu[filt]
    # psi = psi[filt, :]

    plt.figure()
    for g in range(psi.shape[1]):
        plt.plot(mu, psi[:, g], label="g={:d}".format(g))
    if psi.shape[1] <= 10:
        plt.legend()
    plt.xlabel("$\\mu$")
    plt.ylabel("$\\psi(\\mu)$")
    plt.title("Naiad Angular Flux Distribution")
    plt.tight_layout()
    plt.savefig(fname.replace("csv", extension), dpi=resolution)

    plt.show()
