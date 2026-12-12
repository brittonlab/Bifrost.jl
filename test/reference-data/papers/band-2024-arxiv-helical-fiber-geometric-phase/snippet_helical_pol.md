### Helical fiber: exact Frenet-frame solution

We test whether the Jones matrix Bifrost.jl propagates along a helix reproduces the exact
Frenet-frame solution of Band, Kuzmenko, and Avishai [1]. An SMF-28 fiber at
$\lambda = 1550$ nm is wound on a right-handed helix of radius $r$ and pitch
$\Lambda = 2\pi c$ (`helix!(pb; radius = r, pitch = Λ, turns = N_t)`). The helix has
curvature $\kappa = r/(r^2+c^2)$ and torsion $\tau = c/(r^2+c^2)$. Its bend
birefringence $\Delta\beta_b$ has axes on the Frenet normal $\mathbf N$ and binormal
$\mathbf B$. In the Frenet frame

$$\begin{pmatrix}A_n(s)\\ A_b(s)\end{pmatrix} = J_F^{\rm exact}(s)
\begin{pmatrix}A_n(0)\\ A_b(0)\end{pmatrix},$$

where $J_F^{\rm exact}$ is Eq. (20) of Ref. [1]. Bifrost.jl propagates $J(s)$ in the
parallel-transported Bishop frame $\left(\mathbf e_1, \mathbf e_2\right)$. Let
$\theta_b(s)$ be the angle of the Frenet normal from $\mathbf e_1$, so that
$\mathbf N = \cos\theta_b\,\mathbf e_1 + \sin\theta_b\,\mathbf e_2$; on a helix
$\theta_b(s) = \theta_b(0) + \tau s$. With $R(\theta)$ the rotation by $\theta$, the
Frenet-frame amplitudes used by the authors relate to the Bifrost.jl propagator $J(s)$ as

$$\begin{pmatrix}A_n(s)\\ A_b(s)\end{pmatrix} =
\underbrace{R(\theta_b(s))^{\mathsf T}\,J(s)\,R(\theta_b(0))}_{J_F^{\rm Bifrost}(s)}
\begin{pmatrix}A_n(0)\\ A_b(0)\end{pmatrix},$$

and we test $J_F^{\rm Bifrost}(s) = J_F^{\rm exact}(s)$.

Figure 1(a) uses the input $A_n(0) = A_b(0) = 1/\sqrt2$, i.e.
$\left(p, \phi\right) = (1/\sqrt2, 0)$ in Ref. [1]. Its components on $\mathbf N$ and
$\mathbf B$ are equal and in phase, so it is linear polarization at 45° to $\mathbf N$.
Over a full period the amplitudes agree to $8.6\times10^{-11}$. Figure 1(b) spans
$\tau/(|\Delta\beta_b|/2) = 0.47$–38 at fractional $N_t$. There the worst-case
polarization error is at most $4.8\times10^{-9}$° at solver tolerance
$\varepsilon_{\rm rel} = 10^{-11}$, and it falls as $\varepsilon_{\rm rel}$ is tightened.
Deliberately wrong models miss by at least 4°: reversed handedness, exchanged axes, or
the Frenet frame taken for the Bishop frame. The comparison tests the helix geometry,
the Bishop frame, the bend-axis bookkeeping, and the adaptive propagator together.

**Fig. 1.** SMF-28 at 1550 nm on a helix of radius $r = 20$ mm. (a) Frenet-frame
amplitudes for pitch $\Lambda = 6.28$ mm ($\kappa = 49.9$ m⁻¹, $\tau = 2.49$ m⁻¹,
$\Delta\beta_b = -5.25$ rad/m), over one period $P_s = 1.74$ m. Lines show
$J_F^{\rm exact}$; markers show Bifrost.jl. (b) Columns: pitch $\Lambda$; number of
turns $N_t$; $\tau/(|\Delta\beta_b|/2)$; arc length $L$; and the worst-case
polarization error $\epsilon$ at $\varepsilon_{\rm rel} = 10^{-11}$. The error
$\epsilon$ is the Poincaré-sphere angle between the outputs of $J_F^{\rm Bifrost}(L)$
and $J_F^{\rm exact}(L)$, maximized over input states.

| $\Lambda$ (mm) | $N_t$ | $\tau/(\lvert\Delta\beta_b\rvert/2)$ | $L$ (m) | $\epsilon$ (deg) |
|---|---|---|---|---|
| 3.14 | 0.3 | 0.47 | 0.038 | $1.6\times10^{-10}$ |
| 3.14 | 3.7 | 0.47 | 0.465 | $2.2\times10^{-9}$ |
| 12.6 | 0.3 | 1.9 | 0.038 | $4.0\times10^{-10}$ |
| 12.6 | 3.7 | 1.9 | 0.467 | $4.8\times10^{-9}$ |
| 50.3 | 0.3 | 8.8 | 0.041 | $1.0\times10^{-9}$ |
| 50.3 | 3.7 | 8.8 | 0.501 | $4.8\times10^{-9}$ |
| 126 | 0.3 | 38 | 0.053 | $1.2\times10^{-9}$ |
| 126 | 3.7 | 38 | 0.658 | $1.7\times10^{-9}$ |

[1] Y. B. Band, I. Kuzmenko, and Y. Avishai, Geometric phases in optics: Polarization
of light propagating in helical optical fibers, arXiv:2407.19425 (2024).
