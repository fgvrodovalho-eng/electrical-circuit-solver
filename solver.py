"""Single-frequency RMS analysis of linear RLC networks."""
import argparse
import cmath
import json
import math
from pathlib import Path

import numpy as np


def impedance(kind, value, hz):
    if not math.isfinite(value) or value <= 0:
        raise ValueError("Component values must be positive and finite")
    omega = 2 * math.pi * hz
    if kind == "R":
        return complex(value)
    if kind == "L":
        return 1j * omega * value
    if kind == "C":
        return 1 / (1j * omega * value)
    raise ValueError(f"Unknown component {kind}")


def solve(model):
    hz = float(model["hz"])
    if hz <= 0 or not math.isfinite(hz):
        raise ValueError("Use a positive, finite frequency")
    port = model["port"]
    if len(port) != 2 or port[0] == port[1]:
        raise ValueError("The port requires two distinct nodes")
    elements = model["branches"]
    sources = model["sources"]
    nodes = set(port)
    for _, a, b, _ in elements:
        nodes.update((a, b))
    for a, b, _, _ in sources:
        nodes.update((a, b))
    if "0" not in nodes:
        raise ValueError("Include reference node 0")
    index = {node: i for i, node in enumerate(sorted(nodes - {"0"}))}

    def incidence(a, b):
        vector = np.zeros(len(index))
        if a != "0":
            vector[index[a]] += 1
        if b != "0":
            vector[index[b]] -= 1
        return vector

    matrix = np.zeros((len(index), len(index)), dtype=complex)
    current = np.zeros(len(index), dtype=complex)
    for kind, a, b, value in elements:
        d = incidence(a, b)
        matrix += np.outer(d, d) / impedance(kind, value, hz)
    for a, b, rms, degrees in sources:
        if rms < 0 or not np.isfinite([rms, degrees]).all():
            raise ValueError("Invalid RMS current or phase")
        current += incidence(b, a) * cmath.rect(rms, math.radians(degrees))
    d = incidence(*port)
    voltage = d @ np.linalg.solve(matrix, current)
    zth = d @ np.linalg.solve(matrix, d)
    return voltage, zth


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path)
    parser.add_argument("--plot", type=Path, help="save two periods of port voltage")
    args = parser.parse_args()
    try:
        model = json.loads(args.model.read_text(encoding="utf-8"))
        voltage, zth = solve(model)
        if abs(zth) == 0:
            raise ValueError("Zero port impedance; Norton current is undefined")
    except (ValueError, OSError, KeyError, TypeError, np.linalg.LinAlgError) as error:
        parser.exit(2, f"Cannot solve network: {error}\n")
    print(f"Vth = {voltage:.5g} V RMS\nZth = {zth:.5g} ohm\nIn = {voltage/zth:.5g} A RMS")
    if args.plot:
        import matplotlib.pyplot as plt
        hz = model["hz"]
        time = np.linspace(0, 2 / hz, 500)
        signal = np.sqrt(2) * np.real(voltage * np.exp(2j * np.pi * hz * time))
        plt.plot(time * 1000, signal)
        plt.xlabel("Time (ms)")
        plt.ylabel("Open-circuit port voltage (V)")
        plt.grid(True)
        plt.tight_layout()
        plt.savefig(args.plot)


if __name__ == "__main__":
    main()
