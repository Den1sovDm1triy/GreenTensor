"""Reproduce the plane-wave test for the four rounded permittivities in Table 32."""

import argparse
from pathlib import Path
import sys

import numpy as np


def amplitudes(solver, nmax, theta):
    # Free-space host, nonmagnetic, lossless isotropic shells ordered inside out.
    x = 10 * np.pi
    radii = np.array([0.25, 0.50, 0.75, 1.00])
    eps = np.array([5.00, 2.72, 1.79, 1.22])
    if solver == "scattnlay":
        from scattnlay import scattnlay

        result = scattnlay(x * radii, np.sqrt(eps).astype(complex), theta,
                           nmax=-1 if nmax is None else nmax)
        return result[-2], result[-1], int(result[0])

    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from green_tensor.sphere_anisotropic import scattering_amplitudes_anisotropic

    terms = 66 if nmax is None else nmax
    mu = np.ones_like(eps)
    s1, s2 = scattering_amplitudes_anisotropic(x, radii, 1.0, eps, eps, mu, mu, theta, terms)
    return s1, s2, terms


def summarize(degrees, intensity, target):
    """Include both endpoints in the global search and only strict interior local peaks."""
    peak = np.argmax(intensity)
    candidates = np.flatnonzero((intensity[1:-1] > intensity[:-2]) &
                                (intensity[1:-1] > intensity[2:])) + 1
    if not candidates.size:
        raise ValueError("The sampled pattern has no interior local peak.")
    nearest = candidates[np.argmin(abs(degrees[candidates] - target))]
    at_target = np.argmin(abs(degrees - target))
    level = 10 * np.log10(intensity / intensity[peak])
    return degrees[peak], degrees[nearest], level[nearest], level[at_target]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", choices=("greentensor", "scattnlay"), default="greentensor")
    parser.add_argument("--nmax", type=int, help="Override the partial-wave truncation order.")
    parser.add_argument("--csv", type=Path, help="Save the full angle grid and linear intensities.")
    args = parser.parse_args()
    if args.nmax is not None and args.nmax < 1:
        parser.error("--nmax must be positive")

    degrees = np.linspace(0.0, 180.0, 18001)
    theta = np.deg2rad(degrees)
    s1, s2, terms = amplitudes(args.solver, args.nmax, theta)
    perpendicular, parallel = abs(s1)**2, abs(s2)**2
    mean = (perpendicular + parallel) / 2
    print(f"{args.solver}, {terms} partial waves, k0*a = 10*pi")
    print("intensity        global/deg   local/deg   local/dB    at 90/dB")
    for label, intensity in (("perpendicular", perpendicular), ("parallel", parallel), ("mean", mean)):
        global_deg, local_deg, local_db, target_db = summarize(degrees, intensity, 90.0)
        print(f"{label:15} {global_deg:10.2f} {local_deg:11.2f} {local_db:10.4f} {target_db:11.4f}")

    size_squared = (10 * np.pi)**2
    qext = 4 * s1[0].real / size_squared
    integrand = mean * np.sin(theta)
    qsca = np.sum((integrand[:-1] + integrand[1:]) * np.diff(theta)) / size_squared
    print(f"Qext (forward amplitude) = {qext:.10f}, Qsca (angular integral) = {qsca:.10f}")
    if args.csv:
        np.savetxt(args.csv, np.column_stack((degrees, perpendicular, parallel, mean)),
                   fmt=("%.2f", "%.12e", "%.12e", "%.12e"), delimiter=",",
                   header="theta_deg,perpendicular,parallel,mean", comments="")


if __name__ == "__main__":
    main()
