# Electrical Circuit Solver

A Circuit Analysis II study project for sinusoidal steady state. Solve an arbitrary grounded network of positive resistors, inductors, capacitors and independent sinusoidal current sources at one frequency. Outputs the open-circuit Thévenin voltage, driving-point impedance and Norton short-circuit current. Ideal voltage sources and dependent sources are outside the current model.

```sh
python -m pip install -r requirements.txt
python solver.py example.json --plot voltage.png
```

**Input conventions.** Nodes are strings, with `"0"` as ground. Each branch is `[kind, a, b, value]` in ohms, henries or farads. A current source `[a, b, rms, phase_degrees]` flows from a to b. The port voltage is the first node minus the second. Positive Norton current flows through an external short from the first port node to the second.

**Worked check.** The example injects 1 A RMS into a 10 Ω resistor. A second 10 Ω resistor leads to the output, shunted by a 100 μF capacitor. With sources turned off the port sees 20 Ω in parallel with the capacitor. The resulting Norton current is 0.5 A RMS. The graph reconstructs the instantaneous voltage from its RMS phasor using a cosine reference.
