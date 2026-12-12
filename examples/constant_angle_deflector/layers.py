"""Reproduce the four equal-thickness shells in Denisov, Table 32 (alpha=90 deg).

Use the full-precision shell means to compare two volume-weighted metrics:
the ratio of L2 norms and the RMS of the pointwise relative error. The latter
agrees in size with the approximately 12% reported below Table 32, where the
normalization is unspecified. All permittivities are relative, mu_r=1.
"""

import math

from verify_profile import profile_index


def volume_samples(inner, outer, panels):
    """Composite Simpson samples (epsilon, weight) for dV/V = 3*x**2 dx."""
    if panels < 2 or panels % 2:
        raise ValueError("the panel count must be positive and even")
    # x = r/a = s**3 resolves the singularity at the centre. The weights
    # times epsilon and epsilon**2 both tend to zero there for alpha=90 deg.
    left = inner ** (1 / 3)
    right = outer ** (1 / 3)
    step = (right - left) / panels
    for i in range(panels + 1):
        s = right if i == panels else left + i * step
        if s == 0:
            continue
        coefficient = 1 if i in (0, panels) else 4 if i % 2 else 2
        weight = (step / 3) * coefficient * 9 * s**8
        yield profile_index(s**3, 90.0) ** 2, weight


def calculate(panels=1024):
    shell_means = []
    reference_power = 0.0
    error_power = 0.0
    pointwise_relative_power = 0.0
    perturbed_power = 0.0
    predicted_increase = 0.0
    for i in range(4):
        inner, outer = i / 4, (i + 1) / 4
        fraction = outer**3 - inner**3
        samples = list(volume_samples(inner, outer, panels))
        mean = math.fsum(eps * weight for eps, weight in samples) / fraction
        shell_means.append(mean)
        reference_power += math.fsum(eps**2 * weight for eps, weight in samples)
        error_power += math.fsum((eps - mean)**2 * weight for eps, weight in samples)
        pointwise_relative_power += math.fsum(
            ((eps - mean) / eps)**2 * weight for eps, weight in samples
        )

        # For any constants c_l the squared error increases by exactly
        # sum_l (V_l/V)*(c_l - mean_l)**2. Check with the printed materials.
        printed = round(mean, 2)
        perturbed_power += math.fsum((eps - printed)**2 * weight for eps, weight in samples)
        predicted_increase += fraction * (printed - mean)**2

    identity_residual = (perturbed_power - error_power) - predicted_increase
    return (shell_means, math.sqrt(error_power / reference_power),
            math.sqrt(pointwise_relative_power), identity_residual)


def main():
    means, relative_error, pointwise_rms, residual = calculate()
    print("r_outer/a    volume-mean eps_r    effective n")
    for i, mean in enumerate(means, 1):
        print(f"{i / 4:9.2f} {mean:20.8f} {math.sqrt(mean):14.8f}")
    print(f"Relative L2(dV) error in eps_r: {relative_error:.8%}")
    print(f"Volume RMS of pointwise relative eps_r error: {pointwise_rms:.8%}")
    print(f"Fixed-boundary projection identity residual: {residual:.3e}")
    table_matches = [round(c, 2) for c in means] == [5.00, 2.72, 1.79, 1.22]
    return 0 if table_matches and abs(residual) < 1e-10 else 1


if __name__ == "__main__":
    raise SystemExit(main())
