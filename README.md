[README.md](https://github.com/user-attachments/files/35683480/README.md)
# Numerical Simulation of Optical Pulse Propagation via the Nonlinear Schrödinger Equation (NLSE)

**Author:** Abolfazl Alizadeh (*Department of Electrical Engineering, Ferdowsi University of Mashhad*)  
**Code:** [`NLSE.m`](NLSE.m) — Symmetric Split-Step Fourier Method (SSFM) in MATLAB

---

## Physical & Mathematical Formulation
The propagation of a complex optical pulse envelope $A(z,t)$ in a single-mode fiber (SMF) at $1550\text{ nm}$ is governed by the Nonlinear Schrödinger Equation (NLSE):

$$\frac{\partial A}{\partial z} = -\frac{i\beta_2}{2}\frac{\partial^2 A}{\partial t^2} - \frac{\alpha}{2}A + i\gamma |A|^2 A$$

### Simulation Parameters (`NLSE.m`)
- **Time & Distance Grids:** $N_t = 1024$ points across $t \in [-20, +20]\text{ ps}$ ($dt = 0.0391\text{ ps}$); $N_z = 500$ steps across $z_{\max} = 100\text{ km}$ ($dz = 0.2\text{ km}$).
- **Fiber Parameters at $1550\text{ nm}$:** Anomalous Group Velocity Dispersion $\beta_2 = -20\text{ ps}^2/\text{km}$, Kerr nonlinearity coefficient $\gamma = 1.3\text{ W}^{-1}\text{km}^{-1}$, and attenuation $\alpha = 0.0106\text{ Np/km}$ ($\approx 0.046\text{ dB/km}$).
- **Input Pulse:** Unchirped hyperbolic-secant envelope $A(0,t) = \sqrt{P_0}\,\text{sech}(t/T_0)$ with $T_0 = 1.0\text{ ps}$ and $P_0 = 1.0\text{ W}$ (initial energy $2.0\text{ pJ}$).
- **Characteristic Lengths & Soliton Order:**
  $$L_D = \frac{T_0^2}{|\beta_2|} = 0.0500\text{ km}, \qquad L_{NL} = \frac{1}{\gamma P_0} = 0.7692\text{ km}, \qquad N = \sqrt{\frac{L_D}{L_{NL}}} = 0.2550$$
  *(Fundamental $N=1$ soliton formation requires $P_{0,\text{soliton}} = \frac{|\beta_2|}{\gamma T_0^2} \approx 15.38\text{ W}$; at $P_0 = 1.0\text{ W}$, propagation operates in the dispersion-dominated regime).*

---

## Simulation Results & Physical Analysis

### 1. Temporal Pulse Evolution & Power Conservation
![Pulse and Power Evolution](figures/01_pulse_and_power_evolution.png)
- **Energy Conservation & Beer-Lambert Decay:** In the lossless cases (`dispersion_only`, `nonlinear_only`, `soliton`), total pulse energy remains strictly conserved at $2.0\text{ pJ}$. Under fiber attenuation (`loss_only` and `realistic`), total energy decays exponentially per $P(z) = P_0 e^{-\alpha z}$ to $0.24\text{ pJ}$ ($88\%$ loss after $100\text{ km}$).
- **Dispersion Broadening vs. Kerr Phase Shift:** Pure attenuation preserves pulse width ($T_0 = 1\text{ ps}$), while pure Kerr nonlinearity leaves the temporal intensity envelope $|A(z,t)|^2$ identical to the initial pulse. Conversely, anomalous dispersion ($z_{\max} = 2000 L_D$) causes severe temporal spreading and multi-lobe interference oscillations.

### 2. Spectral Evolution & Self-Phase Modulation (SPM)
![Spectral Evolution](figures/02_spectral_evolution_spm.png)
- **Linear Phase Invariance vs. Nonlinear Chirp:** In `dispersion_only`, the power spectrum $|\tilde{A}(z,\omega)|^2$ remains completely unchanged across $0\text{--}100\text{ km}$ because GVD acts solely as a quadratic spectral phase filter. In `nonlinear_only`, the intensity-dependent Kerr phase shift $\phi_{NL}(z,t) = \gamma |A(0,t)|^2 z$ induces time-varying frequency chirp $\delta\omega(t) = -\partial\phi_{NL}/\partial t$, generating new frequency components and a characteristic central destructive-interference dip.

### 3. 2D Spatiotemporal Intensity Contour Maps
![2D Spatiotemporal Contour Maps](figures/03_spatiotemporal_2d_contour_maps.png)
- **Trajectory Visualization:** The 2D contour maps ($z$ vs. $t$) clearly contrast the constant-width exponential decay of `loss_only`, the conical dispersive spreading of `dispersion_only`, the invariant temporal beam of `nonlinear_only`, and the combined attenuation + dispersion decay of `realistic` fiber propagation.
