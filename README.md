# Quantum Tunnelling: From a Single Barrier to the Resonant Tunnelling Diode

Numerical study of one-dimensional tunnelling in Python: the rectangular barrier, the transfer-matrix method (TMM), WKB, Fowler–Nordheim emission and a resonant tunnelling diode (RTD).

## Contents

| Notebook (`notebooks/`) | Topic |
|---|---|
| `01_quantum_tunnelling` | Rectangular barrier, exact solution |
| `02_transfer_matrix_method` | Multilayer TMM solver |
| `03_barrier_thickness_wkb` | Thickness dependence and WKB |
| `04_Fowler_Nordheim_tunneling` | Field emission through a triangular barrier |
| `05_Resonance_Tunnelling_Diode` | Double-barrier transmission spectrum |
| `06_RTD_iv_charachteristic` | Model I–V curve and negative differential resistance |

## Run

```bash
pip install -r requirements.txt
jupyter notebook notebooks/
```

Units: energy in eV and length in nm for inputs; calculations in SI. $m_0$ is the free-electron mass and $m^* = 0.067\,m_0$ (GaAs) unless stated.

---

## 1. Rectangular barrier

**Quantum tunnelling.** A classical particle with energy below a barrier always bounces back. An electron is described by a wavefunction, which does not stop at the barrier wall: it decays inside it. If the barrier is thin, some of the wave survives to the far side, so the electron has a finite chance of passing through. **Transmission** $T$ is that chance and **reflection** $R$ is the chance of bouncing back. The **effective mass** $m^*$ accounts for how the crystal changes the electron’s response.

**Schrödinger equation** (time-independent, effective-mass approximation). It determines the electron wavefunction $\psi$ at energy $E$ in potential $V(x)$.

```math
-\frac{\hbar^2}{2m^*}\frac{d^2\psi}{dx^2}+V(x)\,\psi = E\,\psi
```

**Decay constant.** Inside a barrier with $E<V_0$, the wavefunction decays as $e^{-\kappa x}$. A larger $\kappa$ means faster decay.

```math
\kappa=\frac{\sqrt{2m^*(V_0-E)}}{\hbar}
```

**Transmission probability** for a barrier of width $b$, in three energy regimes:

```math
T=\left[1+\frac{V_0^2\sinh^2(\kappa b)}{4E(V_0-E)}\right]^{-1}\quad (E<V_0)
```

```math
T=\left[1+\frac{m^*V_0 b^2}{2\hbar^2}\right]^{-1}\quad (E=V_0)
```

```math
T=\left[1+\frac{V_0^2\sin^2(qb)}{4E(E-V_0)}\right]^{-1},\qquad q=\frac{\sqrt{2m^*(E-V_0)}}{\hbar}\quad (E>V_0)
```

Above the barrier, reflection is still possible, and $T=1$ when $qb=n\pi$.

**Reflection:** $R = 1-T$.

**Results** ($V_0=0.3$ eV, $b=1$ nm, $E=0.1$ eV): $\kappa = 0.5930$ nm⁻¹, $T = 0.6924$, $R = 0.3076$.

**Potential barrier**

<img src="results/01_Nb_results/01_potential_barrier.png" alt="Potential barrier" width="700">

*The 0.3 eV barrier spans 0 to 1 nm. The dashed line is the 0.1 eV electron, well below the top.*

**T vs energy**

<img src="results/01_Nb_results/01_T_vs_energy.png" alt="T vs energy" width="700">

*$T$ rises with energy. It is still below 1 at the barrier height (red line) and above it.*

**T vs width**

<img src="results/01_Nb_results/01_T_vs_width.png" alt="T vs width" width="700">

*$T$ falls steadily as the barrier widens, approaching an exponential decay for thick barriers.*

## 2. Transfer-matrix method

**Transfer-matrix method.** A complicated structure is cut into layers of constant potential. In each layer the solution is a right-moving plus a left-moving wave. Each interface is a 2×2 matrix linking the amplitudes on its two sides, and multiplying them solves the whole stack. In a **double barrier**, waves reflecting back and forth in the well interfere. At certain energies this gives **resonant tunnelling**, with near-total transmission.

**Wavevector** in layer $j$. It is real where the wave propagates and imaginary where it is evanescent.

```math
k_j=\frac{\sqrt{2m_j(E-V_j)}}{\hbar},\qquad \psi_j(x)=A_je^{ik_jx}+B_je^{-ik_jx}
```

**BenDaniel–Duke boundary conditions.** $\psi$ and probability current are continuous across a change of effective mass.

```math
\psi_1=\psi_2,\qquad \frac{1}{m_1}\frac{d\psi_1}{dx}=\frac{1}{m_2}\frac{d\psi_2}{dx}
```

**Interface matrix.** It maps the amplitudes on one side of an interface at position $x$ to the other.

```math
M=\frac12\begin{pmatrix}(1+\rho)e^{i(k_1-k_2)x}&(1-\rho)e^{-i(k_1+k_2)x}\\(1-\rho)e^{i(k_1+k_2)x}&(1+\rho)e^{-i(k_1-k_2)x}\end{pmatrix},\qquad\rho=\frac{k_1m_2}{k_2m_1}
```

**Total matrix.** Multiplying the interface matrices in order describes the whole stack.

```math
M_{\text{tot}}=M_{N-1}\cdots M_2M_1
```

**Amplitudes and probabilities.** The velocity ratio in $T$ accounts for different contacts.

```math
r=-\frac{M_{21}}{M_{22}},\quad t=\frac{\det M}{M_{22}},\quad R=|r|^2,\quad T=\frac{\mathrm{Re}(k_R/m_R)}{\mathrm{Re}(k_L/m_L)}|t|^2
```

**Results**
- Single barrier matches the analytical $T$ to within about $10^{-15}$.
- Maximum error in $R+T=1$ is about $10^{-15}$.
- Double barrier (3 nm AlGaAs / 5 nm GaAs / 3 nm AlGaAs, 0.22 eV, $m_{\text{AlGaAs}}=0.092\,m_0$): resonance at about 0.0712 eV with $T\approx1$.

**T R vs energy**

<img src="results/02_Nb_results/02_T_R_vs_energy.png" alt="T R vs energy" width="700">

*The two curves mirror each other because $R+T=1$. They cross near 0.045 eV.*

**Probability conservation**

<img src="results/02_Nb_results/02_probability_conservation.png" alt="Probability conservation" width="700">

*$R+T$ is flat at 1 to within rounding error, a numerical check on the solver.*

**Double barrier T**

<img src="results/02_Nb_results/02_double_barrier_T.png" alt="Double barrier T" width="700">

*The sharp peak near 0.071 eV is the resonance. Away from it, transmission is strongly suppressed.*

## 3. Barrier thickness and WKB

**WKB approximation.** This semiclassical method assumes tunnelling is dominated by exponential decay through the barrier. It shows why tunnelling is so sensitive to thickness: each extra nanometre multiplies $T$ by about the same factor. It ignores reflections at the walls, which only affect the prefactor.

**Asymptotic (thick-barrier) form.** This is the exact result in the limit $\kappa b\gg1$.

```math
T_{\text{asym}}=\frac{16E(V_0-E)}{V_0^2}e^{-2\kappa b}
```

**WKB approximation.** The general form integrates the local decay constant between the classical turning points. For a rectangular barrier it reduces to a single exponential.

```math
T_{\text{WKB}}\approx\exp\left(-2\int_{x_1}^{x_2}\frac{\sqrt{2m^*(V(x)-E)}}{\hbar}dx\right)=e^{-2\kappa b}
```

This leading-order WKB omits the prefactor, which is about 3.56 for these parameters. It therefore sits below the asymptotic result by that factor.

**Results** ($b$ = 0.5 to 5 nm): $T$ falls exponentially with width. TMM and the exact solution differ by at most about $10^{-15}$.

**Exact, asymptotic and WKB**

<img src="results/03_Nb_results/03_exact_asymptotic_wkb.png" alt="Exact, asymptotic and WKB" width="700">

*On a log scale, exponential decay is a straight line. The asymptotic form joins the exact curve for wide barriers. WKB has the same slope but sits lower.*

**TMM validation**

<img src="results/03_Nb_results/03_tmm_validation.png" alt="TMM validation" width="700">

*The transfer-matrix curve lies on top of the exact solution.*

## 4. Fowler–Nordheim tunnelling

**Field emission.** A strong electric field tilts the barrier into a triangle. The higher the field, the thinner the barrier the electron has to cross, so tunnelling rises very steeply. **Current density** $J$ is the emitted current per unit area.

**Triangular barrier.** An electric field $F$ tilts a barrier of height $\phi$. $x_t$ is the distance to the exit point.

```math
V(x)=\phi-eFx,\qquad x_t=\frac{\phi}{eF}
```

**Transmission** (WKB integral over the triangular barrier):

```math
T_{FN}=\exp\left(-\frac{4\sqrt{2m^*}\,\phi^{3/2}}{3\hbar eF}\right)
```

**Current density.** The elementary Fowler–Nordheim form, without image-force or effective-mass prefactor corrections.

```math
J=\frac{e^3F^2}{8\pi h\phi}\exp\left(-\frac{8\pi\sqrt{2m^*}\,\phi^{3/2}}{3ehF}\right)
```

**Results** ($\phi=3$ eV, $F=10^8$ V/m): $x_t = 30$ nm, $T = 1.26\times10^{-40}$, $J = 6.46\times10^{-31}$ A/m².

**Triangular barrier**

<img src="results/04_Nb_results/04_triangular_barrier.png" alt="Triangular barrier" width="700">

*The field lowers the potential linearly from 3 eV to zero over 30 nm.*

**T vs field**

<img src="results/04_Nb_results/04_T_vs_field.png" alt="T vs field" width="700">

*On a linear scale, $T$ looks like zero until about $3.5\times10^8$ V/m and then shoots up.*

**T vs barrier height**

<img src="results/04_Nb_results/04_T_vs_barrier_height.png" alt="T vs barrier height" width="700">

*Raising the barrier from 0.5 to 5 eV lowers $T$ by many tens of orders of magnitude.*

**Current density**

<img src="results/04_Nb_results/04_current_density.png" alt="Current density" width="700">

*The log scale shows the very steep rise of $J$ at low fields, flattening at high fields.*

## 5. Resonant tunnelling diode: transmission

**Resonant tunnelling diode.** Two thin barriers enclose a quantum well. The well supports a quasi-bound state, and electrons matching its energy pass through far more easily than others. The transmission peak has a finite width because the state leaks out through the barriers.

Two barriers (2 nm, 0.3 eV) around a 5 nm well. Every layer uses the GaAs mass.

**Interface matrix.** With the same mass everywhere, continuity of $\psi$ and $\psi'$ gives:

```math
I_{12}=D_1^{-1}D_2,\qquad D_j=\begin{pmatrix}1&1\\k_j&-k_j\end{pmatrix}
```

**Propagation matrix** across a layer of width $w$, as implemented:

```math
P(k,w)=\begin{pmatrix}e^{ikw}&0\\0&e^{-ikw}\end{pmatrix}
```

**Structure matrix and transmission:**

```math
M=I_{01}P(k_1,a)\,I_{12}P(k_2,b)\,I_{23}P(k_3,a)\,I_{34},\qquad T=\frac{1}{|M_{11}|^2}
```

> Convention note: for matrices that map right-side amplitudes to left-side ones, the usual phase signs in $P$ are the reverse of those above. For this symmetric structure both choices give the same $T$, but fix the sign before using the amplitudes or asymmetric structures.

**Results:** $T(0.1\text{ eV}) = 0.3378$. There is a resonance at about 0.0862 eV with $T\approx1$.

**Potential profile**

<img src="results/05_Nb_results/05_potential_profile.png" alt="Potential profile" width="700">

*Two 2 nm barriers surround the 5 nm well.*

**Transmission spectrum**

<img src="results/05_Nb_results/05_transmission_spectrum.png" alt="Transmission spectrum" width="700">

*The peak near 0.086 eV is the resonance. The rise near 0.3 eV comes from approaching the barrier top.*

## 6. RTD current–voltage model

**Negative differential resistance.** Bias pushes the resonance down in energy. Current rises as the resonance enters the window of available electron energies, and falls after it drops below the bottom of that window. A region where more voltage gives less current is the signature of an RTD.

This is a **phenomenological model**. Its parameters are chosen by hand, not derived from notebook 5.

**Resonance shift.** Bias lowers the resonance energy ($E_0=0.12$ eV, $\alpha=0.5$).

```math
E_r(V)=E_0-\alpha V
```

**Lorentzian (Breit–Wigner) transmission** ($T_{\max}=0.95$, $\Gamma=0.012$ eV, the half-width at half-maximum):

```math
T(E,V)=\frac{T_{\max}\Gamma^2}{(E-E_r)^2+\Gamma^2}
```

**Landauer current** for one spin-degenerate mode at zero temperature, with $E$ in eV:

```math
I(V)=\frac{2e^2}{h}\int_0^{V}T(E,V)\,dE
```

**Peak-to-valley current ratio** and **differential conductance**. $G<0$ marks negative differential resistance.

```math
\mathrm{PVCR}=\frac{I_{\text{peak}}}{I_{\text{valley}}},\qquad G=\frac{dI}{dV}
```

**Results**

| Quantity | Value |
|---|---|
| Current at 0.15 V | 2.444 µA |
| Peak | 2.450 µA at 0.139 V |
| Minimum after peak | 0.0645 µA at 0.5 V |
| PVCR | 38.0 |

The minimum is at the end of the voltage sweep, so it is not a true valley. The PVCR depends on the chosen range and should not be compared with device measurements.

**T at bias**

<img src="results/06_Nb_results/06_T_at_bias.png" alt="T at bias" width="700">

*Increasing bias moves the peak to lower energy. By 0.25 V its centre is below zero and only the tail remains.*

**I–V curve**

<img src="results/06_Nb_results/06_iv_curve.png" alt="I–V curve" width="700">

*Current climbs sharply, stays on a broad plateau, then falls. The falling part is negative differential resistance.*

**Differential conductance**

<img src="results/06_Nb_results/06_differential_conductance.png" alt="Differential conductance" width="700">

*This is the slope of the I–V curve. The positive peak marks the steep rise and the negative dip marks the steepest fall.*

## Limitations and next steps

- No self-consistent electrostatics, scattering or finite temperature.
- Connect notebook 6 to the computed $T(E,V)$ of the double barrier.
- Notebook 3 lists decay-constant extraction and error analysis as aims; these are not yet implemented.
