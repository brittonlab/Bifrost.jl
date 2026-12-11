# [Polarization-resolved scattering](@id polarized-scattering)

A receiver behind a polarizer counts only the scattered light in one polarization state.
The scalar noise spectrum of [`nl_intensity`](@ref) treats the scattered light as keeping
the pump's polarization. It counts only the copolarized mode, so it leaves out the
cross-polarized light that a receiver without a polarizer also detects. It also cannot
say how much of that noise a polarization-encoded
quantum channel sees, how the noise changes when the pump's launch polarization changes,
or how much of it survives a polarization compensator that restores the signal. Each of
these needs the polarization state of the scattered light at the receiver. That state
depends on where along the fiber the light was generated, because the pump's polarization
evolves along the fiber, and on the birefringence the scattered light crosses on its way
out.

Bifrost follows the scattered light from the point where it is generated to the receiver
with the same Jones matrices it computes for the fiber's polarization evolution. This page
describes the local source, its transport, the quantities returned, the limits of the
model, and how each observable has been checked.

## The local source

### The pump's local polarization

A pump launched at the start of the fiber with Jones vector ``e_p`` in the lab basis has,
at arc length ``z``, the unit-trace coherency matrix

```math
\rho(z) = J_p(z)\,\rho_\mathrm{in}\,J_p(z)^\dagger, \qquad
\rho_\mathrm{in} = \frac{e_p e_p^\dagger}{e_p^\dagger e_p},
```

where ``J_p(z)`` is the Jones matrix of the fiber from its start to ``z`` at the pump
frequency. Both are expressed in the transverse axes that Bifrost carries along the fiber,
which are real unit vectors. The coherency matrix holds the averages
``\rho_{ab} = \langle E_a E_b^* \rangle`` of the field components, so its diagonal gives
the power in each axis.

### The gain operator

A material response that couples the scattered field to the pump acts on the scattered
field as a ``2\times2`` Hermitian matrix ``K``, the gain operator. A scattered wave with
unit Jones vector ``e`` grows in power at the rate ``e^\dagger K e`` per unit length and
per unit pump power, in W⁻¹m⁻¹, and the average over scattered polarizations is
``\operatorname{tr} K / 2``. [`nl_gain_matrix`](@ref) returns ``K`` for a given pump
state.

For Raman scattering, fused silica responds through an isotropic and an anisotropic part
[bibkey:lin2006a](@cite). Contracting that response tensor with a pump of coherency
``\rho`` in real axes gives

```math
K_R = g_\perp I + (g_\parallel - 2 g_\perp)\,\rho + g_\perp\,\rho^T,
```

with the copolarized gain ``g_\parallel = g_a + g_b`` and the cross-polarized gain
``g_\perp = g_b/2``, where ``g_{a,b} = 2\gamma f_R \operatorname{Im}\tilde R_{a,b}(\Omega)``.
The isotropic response ``R_a = f_a h_a`` is the single damped oscillator of the Blow–Wood
model, and the anisotropic response ``R_b = f_b h_b + f_c h_a`` adds a broad
low-frequency band near 3 THz. The model [`LinAgrawal`](@ref) carries the published
values ``f_a = 0.75``, ``f_b = 0.21``, ``f_c = 0.04``, ``\tau_b = 96`` fs, and
``f_R = 0.245``. The work fits both gains over 0–15 THz, and Bifrost rejects offsets
outside that range.

The transpose ``\rho^T`` differs from ``\rho`` only for elliptical light, and it sets the
gain of circularly polarized light. For a circularly polarized pump, a scattered wave of
the same handedness has the gain ``g_\parallel - g_\perp`` and one of the opposite
handedness ``2g_\perp``; a linearly polarized pump gives any circular wave
``(g_\parallel + g_\perp)/2`` ([bibkey:mandelbaum2006a](@cite), Table 1).

Both gains use the fiber nonlinear coefficient ``\gamma`` of the scalar Raman models, so
the copolarized gain of `LinAgrawal` is its scalar [`nl_gain`](@ref). With the Kerr index
Bifrost assigns the SMF-28 core, the copolarized peak at 13.2 THz is 0.658 W⁻¹km⁻¹,
against 0.586 W⁻¹km⁻¹ for the Blow–Wood model with ``f_R = 0.18``. Lin and Agrawal chose
``f_R = 0.245`` together with ``n_2 = 2.6\times10^{-20}`` m²/W; Bifrost's core index is
smaller, so its absolute Raman gains sit below that calibration in the ratio of the two
indices.

For backward Brillouin scattering in an ordinary single-mode fiber, the Stokes wave
couples to the pump through one quasi-longitudinal acoustic mode, and the coupling goes as
the overlap of the two fields in shared axes ([bibkey:zadok2008a](@cite), Eq. 3a):

```math
K_B = g_B\,\rho .
```

Here ``g_B`` is the Lorentzian modal gain of [`nl_gain`](@ref), read as the gain of a
Stokes wave locally aligned with the pump. A Stokes wave orthogonal to the pump has no
gain.

### The spontaneous source

Thermal and zero-point fluctuations seed scattering everywhere along the fiber. At arc
length ``z`` the scattered light gains, per unit length and per hertz, the coherency

```math
Q(z) = h\nu_s\,P_p(z)\,N\,K(z),
```

where ``\nu_s`` is the scattered frequency, ``P_p(z) = P_0 e^{-\alpha_p z}`` the pump
power, and ``N`` the phonon factor: ``n_\mathrm{th}+1`` on the Stokes side and
``n_\mathrm{th}`` on the anti-Stokes side, with ``n_\mathrm{th}`` the thermal occupancy.
Both sides use the magnitude of the gain, so both sources are positive. The Raman gain
vanishes linearly at zero offset while ``n_\mathrm{th}`` diverges, and Bifrost evaluates
the product in a form that stays finite, so a channel that crosses the pump frequency
sees a continuous source. A Brillouin line is a single damped acoustic mode, so Bifrost
gives the whole line the occupancy of that mode at the Brillouin shift.

## Transport to the receiver

### The two receivers

Forward light is received at the end of the fiber, and backward light at its start. Light
generated at ``z`` reaches the receiver through the fiber's Jones matrices evaluated at
the scattered frequency:

```math
T_\mathrm{fwd}(z) = B_\mathrm{end}\,J_s(L)\,J_s(z)^\dagger, \qquad
T_\mathrm{back}(z) = B_\mathrm{start}\,J_s(z)^T .
```

The matrices ``B`` turn a port's transported axes into the lab basis, with H along
``+y`` and V along ``+z``. The backward transfer is the transpose of the forward one, the
reciprocity of a medium without magneto-optic effects, written in transverse axes shared
by both directions of travel. Bifrost treats lumped rotators the same way, so a rotator
that stands for a Faraday element is outside the model.

Both ports state Jones vectors in these lab axes. Backward light travels along ``-x``, so
a state such as `Canonical.R()` at the start port describes a field that turns, seen by an
observer facing the light, in the opposite sense from the same Jones vector on a forward
beam.

### The receiver coherency

The receiver collects

```math
C = \int_0^L e^{-\alpha_s \ell(z)}\,T(z)\,Q(z)\,T(z)^\dagger\,dz,
```

in W/Hz, where ``\ell(z)`` is the distance from ``z`` to the receiver and ``\alpha_s`` the
attenuation at the scattered frequency. The pump and the scattered light each attenuate
once, outside the lossless Jones integration. For a uniform fiber without birefringence,
the trace of ``C`` reduces to the scalar receiver, with the forward and backward
collection lengths

```math
\mathcal{L}_f = \frac{e^{-\alpha_s L} - e^{-\alpha_p L}}{\alpha_p - \alpha_s}, \qquad
\mathcal{L}_b = \frac{1 - e^{-(\alpha_p+\alpha_s)L}}{\alpha_p + \alpha_s}.
```

[`nl_coherency`](@ref) returns ``C`` as a [`CoherencyMatrix`](@ref) in the lab basis of
the receiver port, its trace, and the power behind each requested ideal analyzer,
``e^\dagger C e``. [`analyzer_power`](@ref) gives the power behind any other analyzer,
including one that leaks a fraction of the orthogonal state and a detector of finite
efficiency. The [polarization observables](@ref polarization-math) of the received
light, including its Stokes vector and degree of polarization, follow from ``C``.

The integral is evaluated with Simpson's rule on nodes laid along every interval between
the fiber's breakpoints, close enough that the pump and the scattered light change by a
small rotation between nodes, and halved until successive estimates agree within the
requested relative accuracy. The Jones matrices at the nodes come from the same
interval-by-interval integration as the fiber's end-to-end Jones matrix, so frame
rotations, rotators, and the lab connectors enter the same way.

### Receiver channels

A receiver integrates over a band of scattered frequencies. Across that band the scattered
light's Jones matrices change at the rate set by the fiber's polarization-mode dispersion,
while the source can hold a 25 MHz Brillouin line inside a channel tens of gigahertz wide.
Bifrost separates the two: it interpolates the polarization transport quadratically
between a few frequencies across the channel, and integrates the scalar source against
each interpolating function on a grid that resolves any narrow line. A filter
transmission enters as a weight on the source.

## Seeded gain and polarization pulling

A weak wave launched into the fiber at the scattered frequency, such as a Brillouin probe
or a Raman-amplified signal, is amplified by the pump as it travels. Its field grows at
``\tfrac12 P_p(z) K(z)`` along its direction of travel while the fiber's birefringence
turns it. In the frame of the receiver, ``\tilde E(z) = T(z) E(z)``, the birefringence
drops out and the field obeys

```math
\frac{d\tilde E}{d\zeta} = \tfrac12 P_p(z)\,H(z)\,\tilde E, \qquad
H(z) = T(z)\,K(z)\,T(z)^\dagger,
```

where ``\zeta`` is the distance travelled. Because ``H`` changes along the fiber, the
local gains must be applied in the order the wave meets them. Bifrost integrates the
equation panel by panel with a fourth-order Magnus step, a propagator that is the
exponential of an integral of ``H`` plus its first commutator correction, on the same
nodes as the spontaneous calculation. [`nl_gain_transfer`](@ref) returns the field
transfer from the input port to the receiver,

```math
M = e^{-\alpha_s L/2}\,G\,J,
```

with ``G`` the ordered gain and ``J`` the lossless transfer of the wave. The singular
values of ``G`` give the principal on-off power gains, and the corresponding singular
vectors the seed states that see them and the states those seeds arrive in
([bibkey:zadok2008a](@cite), Eqs. 5–7), so the extremes of the gain need no seed to be
chosen.

When the gain is strong, the output of almost any seed is drawn toward the state of
maximum gain; this is polarization pulling. On a fiber without birefringence and a
horizontally polarized pump, backward Brillouin gain leaves a seed at 45° with
``S_1/S_0 = \tanh(g_B P_0 \mathcal{L}_p/2)``, which approaches one as the gain grows.

The transfer keeps the gain part of the response alone. On the Brillouin resonance that
is the whole coupling. At a detuning ``\delta`` from the resonance, a Lorentzian line
also shifts the wave's phase, by ``2\delta/\Delta\nu_B`` times its gain, with
``\Delta\nu_B`` the full width at half maximum; the omitted shift depends on
polarization, so the transfer holds only well inside the line. For Raman gain, the
Raman-induced index and the pump's Kerr cross-phase modulation are omitted as well; the
latter turns the wave's polarization by an angle of order ``\gamma P_0 \mathcal{L}_p``.

The same Jones matrices serve a receiver that compensates the fiber. A quantum signal at
the scattered frequency arrives in the state ``J e``, and a receiver that applies
``U = J^\dagger`` returns it to ``e``. The same ``U`` acts on the noise received with it,
``U C U^\dagger``, so the noise left in the signal's analyzer port after compensation
follows directly.

## Validity and limits

- **One fiber realization.** The pump and the scattered light cross the same fiber. A
  fiber that carries samples of uncertain inputs is reduced to one realization first;
  an uncertain temperature can still enter the source.
- **Undepleted pump.** Neither the scattered light nor a seeded wave takes appreciable
  power from the pump. The spontaneous light is not amplified on its way to the
  receiver, which needs the gain exponent ``g P_0 \mathcal{L}_p`` to be small compared
  with one, where ``\mathcal{L}_p = (1 - e^{-\alpha_p L})/\alpha_p`` is the length over
  which the pump acts. A seeded wave may grow strongly, as long as it stays weak compared
  with the pump.
- **Raman response.** Only `LinAgrawal` has an anisotropic part; the Blow–Wood,
  Hollenbeck–Cantrell, and tabulated responses remain scalar. Near the lowest measured
  shifts the `LinAgrawal` depolarization ratio falls below experiment (see the
  [gain comparison](@ref worked-polarized-raman)).
- **Brillouin response.** One acoustic mode and one Stokes line; the anti-Stokes line is
  not modeled.
- **Not modeled.** Polarization-dependent loss, the pump's Kerr cross-phase modulation of
  the scattered light, and nonreciprocal elements.
- **Cost.** The node spacing follows the local birefringence, so the work grows with
  fiber length over beat length and with the number of breakpoints, such as the
  quarter-period points of a modulated spin.

## Validation by observable

The tests assert closed forms and limits. Comparisons with experiment use values from
published text, tables, captions, or digitized figures. The table identifies measurements
shown in a worked example and those still awaiting data or review. Digitized figure data
enter the test suite only after a person has reviewed the comparison they support.

| Observable | Source | Kind | Outcome |
| :--- | :--- | :--- | :--- |
| Raman kernels, normalization, ``g_\parallel`` and ``g_\perp`` | [bibkey:lin2006a](@cite), Eqs. 1–4 | analytic regression | The kernels as printed integrate to one, and their transforms by quadrature match the gains to ``10^{-8}``. |
| Absolute Raman scale | [bibkey:lin2006a](@cite), text | experimental comparison run | With ``n_2 = 2.6\times10^{-20}`` m²/W the peak bulk gain at 795.5 nm is ``1.20\times10^{-11}`` cm/W, the value the work calibrates to. |
| Relative parallel and perpendicular Raman gain | [bibkey:mandelbaum2006a](@cite), Fig. 3 | visual comparison | The [worked example](@ref worked-polarized-raman) overlays both measured series with the model on a common parallel-peak scale. |
| Raman gain spectra and depolarization versus shift | [bibkey:lin2006a](@cite), Fig. 1; [bibkey:mandelbaum2006a](@cite), Fig. 4 | full curves awaiting data or review | |
| Circular and linear gain identities | [bibkey:mandelbaum2006a](@cite), Table 1 and Eq. 9 | analytic regression | Exact for every pump and analyzer pair tested, including elliptical states. |
| Depolarization ratio ``g_\perp/g_\parallel`` at the 13 THz peak | [bibkey:mandelbaum2006a](@cite), "less than 0.05" | experimental comparison run | 0.046 at 13.2 THz; asserted in the test suite. |
| Depolarization ratio at small detuning | [bibkey:mandelbaum2006a](@cite), ``0.30\pm0.05`` below 1 THz, no rise toward zero; bulk ``0.32\pm0.03`` | experimental comparison run | 0.308 at 2 THz, 0.286 at 1 THz, 0.25 at 0.76 THz, 0.179 at 0.5 THz, and 0.025 in the zero-offset limit: the model falls below the reported band under 0.76 THz. The first plotted fiber ratio is near 0.74 THz (about 0.30, versus 0.245 calculated). |
| Copolarized and cross-polarized Raman gain below 1 THz | [bibkey:li2005a](@cite), Fig. 7 caption fits; corrected Fig. 6(b) in [bibkey:li2005b](@cite) | experimental comparison run; Fig. 6(b) awaiting data | The fitted cross-to-copolarized ratio is 0.90–0.97 at 0.5 THz and 0.76–0.80 at 1 THz, the range spanning the two signs of detuning; the model gives 0.18 and 0.29. The measurement also disagrees with [bibkey:mandelbaum2006a](@cite). The figure plots Stokes light at negative detuning while the text defines the detuning as positive for Stokes light; the ratio is quoted for both signs, in the work's units of W⁻¹km⁻¹ against THz. |
| Weak-SBS receiver of an isotropically scrambled fiber | [bibkey:vandeventer1994a](@cite); [bibkey:zadok2008a](@cite), Eq. 15 | analytic regression | On a fiber whose transfer visits the 24 octahedral rotations, the principal fractions are 2/3 and 1/3 and the strongest state is the pump's with ``S_3`` reversed, to ``10^{-10}``. |
| Polarization contrast of backscattered Brillouin light | [bibkey:vandeventer1994b](@cite), Fig. 3 and text | experimental comparison run; Fig. 3 awaiting data | The measured 3 dB difference between identical and orthogonal polarization corresponds to the degree of polarization 1/3 the scrambled limit gives, ``10\log_{10}2 = 3.01`` dB. |
| Fully polarized backward Brillouin light | [bibkey:zadok2008a](@cite), Eq. 10a | analytic regression | Without birefringence, and for a pump along an eigenaxis, the backward light carries the pump's own coherency. |
| Scalar receivers | collection lengths above | analytic regression | Forward and backward traces and every analyzer port match ``\mathcal{L}_f`` and ``\mathcal{L}_b`` over 25 km with different pump and signal losses, and the copolarized port equals the scalar [`nl_intensity`](@ref), which uses the same collection lengths and losses. |
| Transport against the end-to-end Jones matrix | the endpoint solve | analytic regression | Exact sums over a rotator fiber, and agreement with the endpoint solve on a twisted, bent, and spun fiber with a rotator. |
| Seeded Brillouin gain and pulling without birefringence | closed form above | analytic regression | The principal gains are ``e^{g_B P_0 \mathcal{L}_p}`` and 1, and a seed at 45° leaves with ``S_1/S_0 = \tanh(g_B P_0\mathcal{L}_p/2)``, to ``10^{-8}``. Raman gain and anti-Stokes loss follow ``g_\parallel`` and ``g_\perp``. |
| Seeded gain on a birefringent fiber with fixed axes | rotating-frame solution | analytic regression | The whole gain matrix matches the exact solution to ``10^{-8}``, which also fixes the order in which the local gains act. |
| Seeded gain of a scrambled fiber | [bibkey:zadok2008a](@cite), Eq. 15 and Fig. 6 text | analytic regression; Figs. 6–7 awaiting data | In the weak-gain limit the log gains are 2/3 and 1/3 of ``g_B P_0 L``, a slope ratio of 2; the work reports the measured maximum-gain slope as "extremely close to twice" the minimum. |
