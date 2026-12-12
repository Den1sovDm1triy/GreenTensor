"""Verify the continuous generalized Eaton profile using geometric optics.

Run this file with Python 3.9+ (standard library only). Distances are divided
by the outer radius a. Angles supplied by the user and reported are in degrees.
"""

import argparse
import math


def _angle_fraction(angle_deg):
    if not 0 <= angle_deg <= 180:
        raise ValueError("the deflection angle must be in [0, 180] degrees")
    return angle_deg / 180.0


def _log_cosh(t):
    if t < 1:
        return math.log1p(2 * math.sinh(t / 2) ** 2)
    return t + math.log1p(math.exp(-2 * t)) - math.log(2)


def _log_profile_index(radius_ratio, g):
    if not 0 < radius_ratio <= 1:
        raise ValueError("r/a must be in (0, 1]; the profile is singular at r=0")
    if radius_ratio == 1 or g == 0:
        return 0.0

    # t=acosh(1/eta)>=0, eta=x*n.  The physical branch has n=exp(g*t).
    # log(cosh(t))+g*t increases from zero; cosh(t)>=exp(t)/2 gives a bracket.
    target = -math.log(radius_ratio)
    lower, upper = 0.0, (target + math.log(2)) / (1 + g)
    for _ in range(80):
        middle = (lower + upper) / 2
        if middle == lower or middle == upper:
            break
        if _log_cosh(middle) + g * middle < target:
            lower = middle
        else:
            upper = middle
    return g * (lower + upper) / 2


def profile_index(radius_ratio, angle_deg):
    """Return n at x=r/a, 0<x<=1, including the homogeneous and Eaton limits."""
    return math.exp(_log_profile_index(radius_ratio, _angle_fraction(angle_deg)))


def ray_deflection(impact_ratio, angle_deg, panels=1024):
    """Evaluate the angular sweep of a transmitted ray, in degrees (0<b/a<1).

    The forward integral is dphi=p*d(log x)/sqrt(eta**2-p**2), p=b/a.
    We integrate the two symmetric halves and subtract the straight chord
    sweep 2*acos(p). The angle is measured in each ray's meridional plane.
    """
    g = _angle_fraction(angle_deg)
    p = impact_ratio
    if not 0 < p < 1:
        raise ValueError("b/a must be in (0, 1) for a regular transmitted ray")
    if not isinstance(panels, int) or panels < 2 or panels % 2:
        raise ValueError("Simpson quadrature requires a positive even panel count")

    # t at the turning point satisfies sech(T)=p. The logarithmic form of
    # acosh(1/p) stays finite for very small p and accurate near grazing.
    turn = math.log1p(math.sqrt((1 - p) * (1 + p))) - math.log(p)

    def integrand(v):
        # t=T*(1-v**2) removes the turning-point square-root singularity.
        if v == 0:
            return (math.tanh(turn) + g) * math.sqrt(2 * turn / math.tanh(turn))
        delta = turn * v * v
        t = turn - delta
        # cosh(t)/sqrt(sinh(T+t)*sinh(T-t)), scaled by exp(-T).
        ratio = (math.exp(-delta) + math.exp(-(turn + t))) / math.sqrt(
            -math.expm1(-2 * (turn + t)) * -math.expm1(-2 * delta)
        )
        return 2 * turn * v * (math.tanh(t) + g) * ratio

    # Composite Simpson rule, including the finite turning-point limit.
    edges = integrand(0.0) + integrand(1.0)
    odd = math.fsum(integrand(i / panels) for i in range(1, panels, 2))
    even = math.fsum(integrand(i / panels) for i in range(2, panels, 2))
    half_sweep = (edges + 4 * odd + 2 * even) / (3 * panels)
    return math.degrees(2 * (half_sweep - math.acos(p)))


def _verify(angles, radii, impacts):
    # The residual is log(x*n*cosh(nu*log(n))); its target is zero.
    # Near the solution it equals the relative residual to first order.
    print("alpha_deg    r/a          n(r)    log_residual")
    max_residual = 0.0
    max_limit_error = 0.0
    for angle in angles:
        g = _angle_fraction(angle)
        for x in radii:
            # Retain log(n) when tiny angles round n itself to one.
            log_n = _log_profile_index(x, g)
            n = math.exp(log_n)
            if g:
                residual = math.log(x) + log_n + _log_cosh(log_n / g)
            else:
                residual = log_n  # homogeneous limit has its own equation
            max_residual = max(max_residual, abs(residual))
            if angle == 180:
                # sqrt(2/x-1) written without overflow at small x.
                exact = math.sqrt(2 - x) / math.sqrt(x)
                max_limit_error = max(max_limit_error, abs(n / exact - 1))
            print(f"{angle:9g} {x:7g} {n:13.8g} {residual:15.3e}")

    print("\nalpha_deg    b/a       chi_deg     error_deg")
    max_ray_error = 0.0
    for angle in angles:
        for p in impacts:
            chi = ray_deflection(p, angle)
            error = chi - angle
            max_ray_error = max(max_ray_error, abs(error))
            print(f"{angle:9g} {p:7g} {chi:13.8f} {error:13.3e}")

    print(f"\nMax abs log profile residual: {max_residual:.3e}")
    if 180 in angles:
        print(f"Max relative error, closed-form Eaton limit: {max_limit_error:.3e}")
    print(f"Max abs ray-angle error (deg): {max_ray_error:.3e}")
    return max_residual < 1e-10 and max_limit_error < 1e-10 and max_ray_error < 1e-7


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--angles", type=float, nargs="+", default=[0, 30, 90, 150, 180],
                        help="requested deflections in degrees (default: 0 30 90 150 180)")
    parser.add_argument("--radii", type=float, nargs="+", default=[0.1, 0.3, 0.5, 0.75, 1],
                        help="normalized profile sample radii in (0, 1]")
    parser.add_argument("--impacts", type=float, nargs="+", default=[0.1, 0.3, 0.5, 0.7, 0.9],
                        help="normalized ray impact parameters in (0, 1)")
    args = parser.parse_args()
    try:
        verified = _verify(args.angles, args.radii, args.impacts)
    except ValueError as exc:
        parser.error(str(exc))
    return 0 if verified else 1


if __name__ == "__main__":
    raise SystemExit(main())
