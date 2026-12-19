# Strong-coupling EO combs from the Integration Hamiltonian

[Simulation notebook](EO-modulated-combs-simulation-based-on-Integration-Hamiltonian.ipynb)

This notebook simulates the steady-state through-port spectrum of a strongly driven electro-optic frequency comb using the discrete-time Integration Hamiltonian. It assumes synchronous phase modulation, negligible dispersion and no Kerr nonlinearity.

![Through-port EO comb for a 10 mW pump and a phase depth of three pi radians](docs/figures/output_frequency_comb.png)

The default example uses a 3 GHz drive and a 10 mW pump. The horizontal axis gives the mode index relative to the pump. Each modal power is shown in dB relative to the input power.

## Integration Hamiltonian

The EO interaction accumulated over one round trip of duration $t_R$ determines the field propagator

$$
U(\varphi)=\exp\left[i\int_0^{t_R}g(\varphi,\tau)\thinspace d\tau\right].
$$

For the single-tone drive in this example, the integrated phase is $-\beta_1\sin\varphi$. The notebook retains the full exponential. With $f_R=1/t_R$ and pump detuning $\Delta=\omega_0-\omega_p$, the discrete-time evolution coefficient is

$$
G(\varphi)=i f_R\left[e^{-i\Delta t_R}U(\varphi)-1\right].
$$

The Fourier coefficient $G_m$ describes the transition from optical mode $\mu$ to mode $\mu+m$ in one round trip.

$$
G_m=\frac{1}{2\pi}\int_0^{2\pi}G(\varphi)e^{-im\varphi}\thinspace d\varphi.
$$

The Integration Hamiltonian in the frequency basis is

$$
\hat H_{\mathrm{ig}}=\sum_{\mu,m}G_m\thinspace \hat a_{\mu+m}^{\dagger}\hat a_\mu,
\qquad
[H_{\mathrm{ig}}]_{\nu\mu}=G_{\nu-\mu}.
$$

## Steady-state spectrum

The total cavity energy decay rate is the sum of the external coupling rate and the intrinsic loss rate,

$$
\kappa = \kappa_e + \kappa_i.
$$

The model assumes a small fractional energy loss per round trip ($\kappa t_R \ll 1$).

The intracavity modal amplitudes $\mathbf{a}$ obey the field evolution equation

$$
\frac{d\mathbf{a}}{dt} = -iH_{\mathrm{ig}}\mathbf{a} - \frac{\kappa}{2}\mathbf{a} + \sqrt{\kappa_e}\thinspace a_{\mathrm{in}}\mathbf{e}_0.
$$

The three terms describe electro-optic mode coupling, field decay and injection into the pump mode $\mu=0$. Here $d\mathbf{a}/dt$ denotes the round-trip difference $(\mathbf{a}_{j+1}-\mathbf{a}_j)/t_R$. At steady state the field repeats every round trip, so the left-hand side vanishes.

The defaults correspond to 90% intrinsic energy retention and 10% power coupling per round trip.

$$
e^{-\kappa_i t_R}=0.90,\qquad
1-e^{-\kappa_e t_R}=0.10.
$$

At $f_R=3$ GHz, $\kappa_i/(2\pi)=\kappa_e/(2\pi)\simeq 50.306$ MHz. The input setting `Ein` specifies the pump power in mW. The solver uses $P_{\mathrm{in}}$ in watts and $a_{\mathrm{in}}=\sqrt{P_{\mathrm{in}}}$ for a real pump amplitude.

The directly transmitted pump and the field leaving the cavity interfere at the through port. The normalized field and modal power are

$$
s_\mu=\delta_{\mu0}-\frac{\sqrt{\kappa_e}\thinspace a_\mu}{a_{\mathrm{in}}},
\qquad P_\mu=P_{\mathrm{in}}|s_\mu|^2.
$$

The plot shows $10\log_{10}|s_\mu|^2$ in dB relative to the input.

## Run the example

Use Python 3.12 in the repository directory. Install the [dependencies](requirements.txt) and start JupyterLab.

```bash
python -m pip install -r requirements.txt
python -m jupyterlab
```

Open the [notebook](EO-modulated-combs-simulation-based-on-Integration-Hamiltonian.ipynb) and run all cells in order. The command `python run_example.py` runs the same cells without the JupyterLab interface.

Each run saves a single spectrum image in `EO-modulated-combs-simulation-based-on-Integration-Hamiltonian_output/output_frequency_comb.png`. Rerunning replaces that image.

## Default parameters

| Setting | Default | Meaning |
| --- | --- | --- |
| `FR` | 3 GHz | Cavity FSR and modulation frequency |
| `beta1` | $3\pi$ rad | Peak integrated phase, giving $g_0/\omega_R=1.5$ |
| `detuning_hz` | 0 Hz | $(\omega_0-\omega_p)/(2\pi)$ |
| `sample_count` | 1500 | Angular samples per round trip |
| `num0` | 500 | Retained optical modes from $-500$ to $500$ |
| `micro_number` | 100 | Maximum absolute coupling order |
| `kappa_i` | $2\pi\times 50.306$ MHz | Intrinsic cavity energy decay rate $\kappa_i$ |
| `kappa_e` | $2\pi\times 50.306$ MHz | External coupling rate $\kappa_e$ |
| `Ein` | 10 mW | Input pump power |

## Reference

Y. Xue et al., *A universal framework for nonlinear frequency combs under electro-optic modulation*, section “Formalism of Integration Hamiltonian and band-wave correspondence”.
