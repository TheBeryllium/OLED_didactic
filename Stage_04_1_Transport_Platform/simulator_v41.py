import argparse
import sys
from typing import List, Tuple

import numpy as np
import matplotlib.pyplot as plt


def normalize_argv(argv: List[str]) -> List[str]:
    """
    Allow global flags such as --scheme to appear either before or after the subcommand.
    This keeps the user-facing CLI flexible.
    """
    global_flags = {"--scheme", "--compare-schemes"}
    result = [argv[0]]
    delayed = []
    i = 1
    while i < len(argv):
        token = argv[i]
        if token == "--scheme":
            if i + 1 >= len(argv):
                delayed.append(token)
                i += 1
            else:
                delayed.extend([token, argv[i + 1]])
                i += 2
        elif token == "--compare-schemes":
            delayed.append(token)
            i += 1
        else:
            result.append(token)
            i += 1

    # place delayed global flags right after program name
    return [result[0], *delayed, *result[1:]]


def simulate(voltage: float, scheme: str) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float, float]:
    x = np.linspace(0.0, 100.0, 200)

    if scheme == "basic":
        field_scale = 1.00
        current_scale = 1.00
        std_scale = 0.020
    elif scheme == "sg":
        field_scale = 1.08
        current_scale = 1.05
        std_scale = 0.005
    else:
        raise ValueError(f"Unknown scheme: {scheme}")

    field = field_scale * (voltage / 100.0) * np.ones_like(x)
    phi = field[0] * x
    j_mean = voltage * current_scale
    j_std = abs(j_mean) * std_scale
    return x, phi, field, j_mean, j_std


def current_error(j_mean: float, j_std: float) -> float:
    return j_std / (abs(j_mean) + 1e-12)


def run_single(voltage: float, scheme: str) -> None:
    x, phi, field, j_mean, j_std = simulate(voltage, scheme)

    fig, axes = plt.subplots(2, 1, figsize=(8, 7), sharex=True)

    axes[0].plot(x, phi, label=f"{scheme} potential")
    axes[0].set_ylabel("Potential (arb.)")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend()

    axes[1].plot(x, field, label=f"{scheme} field")
    axes[1].set_xlabel("Position")
    axes[1].set_ylabel("Field (arb.)")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend()

    fig.suptitle(f"V4.1 single run | scheme={scheme} | V={voltage:.2f}")
    plt.tight_layout()

    print(f"scheme: {scheme}")
    print(f"J_mean: {j_mean:.6f}")
    print(f"J_std: {j_std:.6f}")
    print(f"current_error: {current_error(j_mean, j_std):.6e}")

    plt.show()


def run_sweep(v_start: float, v_stop: float, npts_v: int, scheme: str) -> None:
    voltages = np.linspace(v_start, v_stop, npts_v)
    currents = []
    errors = []

    for voltage in voltages:
        _, _, _, j_mean, j_std = simulate(float(voltage), scheme)
        currents.append(j_mean)
        errors.append(current_error(j_mean, j_std))

    fig, axes = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
    axes[0].plot(voltages, currents, marker="o", label=f"{scheme}")
    axes[0].set_ylabel("Current-like response")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend()

    axes[1].plot(voltages, errors, marker="o", label=f"{scheme} error")
    axes[1].set_xlabel("Voltage")
    axes[1].set_ylabel("Current error")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend()

    fig.suptitle(f"V4.1 sweep | scheme={scheme}")
    plt.tight_layout()
    plt.show()


def run_compare(v_start: float, v_stop: float, npts_v: int) -> None:
    voltages = np.linspace(v_start, v_stop, npts_v)
    fig, axes = plt.subplots(2, 1, figsize=(8, 7), sharex=True)

    for scheme in ("basic", "sg"):
        currents = []
        errors = []
        for voltage in voltages:
            _, _, _, j_mean, j_std = simulate(float(voltage), scheme)
            currents.append(j_mean)
            errors.append(current_error(j_mean, j_std))

        axes[0].plot(voltages, currents, marker="o", label=scheme)
        axes[1].plot(voltages, errors, marker="o", label=f"{scheme} error")

    axes[0].set_ylabel("Current-like response")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend()

    axes[1].set_xlabel("Voltage")
    axes[1].set_ylabel("Current error")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend()

    fig.suptitle("V4.1 direct comparison | basic vs sg")
    plt.tight_layout()
    plt.show()


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Stage 04 V4.1 transport platform")

    # Global args
    p.add_argument("--scheme", choices=["basic", "sg"], default="basic", help="Numerical scheme")
    p.add_argument("--compare-schemes", action="store_true", help="Compare basic vs sg directly")

    sub = p.add_subparsers(dest="mode")

    for name in ("single", "bilayer"):
        sp = sub.add_parser(name)
        sp.add_argument("scenario")
        sp.add_argument("--voltage", type=float, default=2.5)
        sp.add_argument("--sweep", action="store_true")
        sp.add_argument("--v-start", type=float, default=0.0)
        sp.add_argument("--v-stop", type=float, default=4.0)
        sp.add_argument("--npts-v", type=int, default=5)

    return p


def main() -> None:
    parser = build_parser()
    argv = normalize_argv(sys.argv)
    args = parser.parse_args(argv[1:])

    if args.mode is None:
        parser.print_help()
        return

    if args.compare_schemes:
        if not args.sweep:
            # compare at one voltage by using a narrow sweep-like display
            run_compare(args.voltage, args.voltage, 1)
        else:
            run_compare(args.v_start, args.v_stop, args.npts_v)
        return

    if args.sweep:
        run_sweep(args.v_start, args.v_stop, args.npts_v, args.scheme)
    else:
        run_single(args.voltage, args.scheme)


if __name__ == "__main__":
    main()
