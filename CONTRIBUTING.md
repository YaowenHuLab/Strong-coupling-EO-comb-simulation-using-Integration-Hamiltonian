# Contributing

Report an issue with the Python, NumPy and Matplotlib versions, the settings from Section 1 of the notebook, the steps to reproduce the problem and the observed result. Include the relevant mode indices for a spectral discrepancy.

## Model conventions

Keep the optical calculation in the notebook. The [command-line runner](run_example.py) executes its code cells in order. The tests use the same functions and write to a temporary directory.

- Sample $\varphi_j=-2\pi j/L$ and use the positive-sign inverse discrete transform for $G_m$.
- Index the Hamiltonian by destination row $\nu$ and source column $\mu$. The coefficient is $G_{\nu-\mu}$, with no wrap at the mode boundaries.
- Specify $\Delta=\omega_0-\omega_p$ in rad/s internally. The notebook setting `detuning_hz` uses cycles per second.
- Keep $G_m$ and $H_{\mathrm{ig}}$ in inverse seconds.
- Use `kappa_i` and `kappa_e` for energy decay rates in inverse seconds. The field decay term uses half their sum.
- Enter `Ein` in mW. Convert to watts before taking the square root. The incident field is in $\sqrt{\mathrm{W}}$ and the intracavity amplitudes are in $\sqrt{\mathrm{J}}$.
- Combine the direct and coupled fields coherently before calculating normalized power. A zero field gives $-\infty$ dB.
- Report changes to the physical assumptions, field normalization or Fourier convention in the README and notebook.

## Check a change

From the repository root, install the dependencies in [requirements.txt](requirements.txt), then run

```bash
python run_example.py
python -m unittest discover -s tests -v
```

The tests check the coefficients, mode ordering, loss and power conventions, stationary equation and default comb spectrum. They also verify that running the notebook creates only `output_frequency_comb.png`.

To refresh the example, restore the default settings, clear notebook outputs and run `python run_example.py --refresh-docs`. Review the resulting spectrum in `docs/figures/output_frequency_comb.png` before committing.

Keep notebook prose, labels and comments in English. Exclude local environments, caches and generated output folders from commits.
