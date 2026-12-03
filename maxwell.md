# Recovering the normal electric field across the beam

A phase-sensitive diagnostic that measures two laboratory electric components at each transverse position and delay suffices for a forward wave whose angular spectrum stays away from grazing incidence. A useful alternative measures the two tangential magnetic components as well. Ampère’s law then gives the **total normal electric field on the measurement plane**, including counterpropagating light. These statements specify the field information a calibrated optical readout must deliver. Existing attosecond interferometry demonstrates vectorial temporal waveforms, and nanoprobe measurements have recovered three-component focal fields in amplitude and phase. Combining spatial coverage, bandwidth and the indicated independent channels in one apparatus requires its own calibration. [Attosecond spatial interferometry](https://www.nature.com/articles/nphoton.2017.73) · [Three-component focal-field measurement](https://www.nature.com/articles/nphoton.2013.289)

## One calibrated plane

Assume a homogeneous, isotropic, source-free observation region with known positive real $\epsilon,\mu$ across the recorded band. Use the Fourier sign $\exp[i(\boldsymbol\kappa\cdot\boldsymbol\rho+k_z z-\omega t)]$, $\omega>0$, $k=\omega\sqrt{\epsilon\mu}$, impedance $Z=\sqrt{\mu/\epsilon}$. For a single known branch, $k_z=\sqrt{k^2-|\boldsymbol\kappa|^2}$ with nonnegative real or imaginary part for transmission toward $+z$. Transversality gives
$$
 E_z=-\frac{\boldsymbol\kappa\cdot\mathbf E_t}{k_z}.
$$
For propagating waves the tangential observation restricted to the two physical polarizations has singular values $1$ (TE) and $|k_z|/k$ (TM). On an admitted cone with $|k_z|/k\ge\eta>0$, the full-vector noise gain per spectral bin is at most $1/\eta$; the normal-component gain is at most $\sqrt{1-\eta^2}/\eta$. These bounds are attained for TM error. At exact grazing a plane wave polarized along the plane normal is invisible. The grazing circle has measure zero for ordinary square-integrable angular densities. Such signals can nevertheless concentrate arbitrarily close to it, so injectivity almost everywhere supplies no uniform inverse.

For two branches at a given $0<|\boldsymbol\kappa|<k$, the electric trace gives $\mathbf E_t^++\mathbf E_t^-$. Any added pair $(\mathbf a,-\mathbf a)$ is in its trace nullspace; it changes total $E_z$ by $-2\boldsymbol\kappa\cdot\mathbf a/k_z$. At normal incidence $E_z=0$ on both propagating branches. The same branch ambiguity occurs for an evanescent pair in a slab. In a source-free outgoing half-space a single decaying component $k_z=i\alpha$ gives $E_z=i\boldsymbol\kappa\cdot\mathbf E_t/\alpha$ on that surface. Its threshold is again singular. Recovering a field a distance $d$ back toward its evanescent source costs the additional factor $\exp(\alpha d)$.

For an independent, synchronized measurement of $\mathbf H_t$, the normal component of $\nabla\times\mathbf H=-i\omega\epsilon\mathbf E$ gives
$$
 E_z=-\frac{\kappa_xH_y-\kappa_yH_x}{\omega\epsilon}
     =-\frac{\kappa_x(ZH_y)-\kappa_y(ZH_x)}{k}.
$$
The normalized magnetic noise gain is $|\boldsymbol\kappa|/k$. It is at most one on the entire propagating disk, equals one at the horizon, and stays bounded on a specified evanescent band with bounded $|\boldsymbol\kappa|/k$. The identity acts on the total field and needs no one-way assumption or separation of branches. It reconstructs the field on the chosen plane; evanescent back-propagation still has its exponential cost. For a known anisotropic dielectric the same curl supplies $D_z$ and one can solve for $E_z$ using the measured $\mathbf E_t$ and nonzero $\epsilon_{zz}$. A normal free-current source would enter the curl equation as an additional input.

A second **parallel** electric measurement at distance $d$ sees $e^{ik_zd}\mathbf E_t^++e^{-ik_zd}\mathbf E_t^-$. For real $k_z$ the two-plane matrix has singular values $\sqrt{2\pm2|\cos(k_zd)|}$. Nodal spacings $k_zd\in\pi\mathbb Z$ leave the branch difference indeterminate. An independent magnetic channel has a distinct transfer function.

## Two tilted readouts and two physical planes

Let $P_n=I-nn^\top$ for a real unit normal. Two phase-referenced projections of the **same local field vector**, or the same separately identified plane-wave amplitude, give a uniform frame,
$$
 \|P_{n_1}E\|^2+\|P_{n_2}E\|^2
 \ge (1-|n_1\cdot n_2|)\|E\|^2 .
$$
The eigenvalues of $P_{n_1}+P_{n_2}$ are $2,1\pm|n_1\cdot n_2|$. Its inverse applied to the sum of the two measured projected vectors recovers $E$. Thus crossed, genuinely colocated electric readouts can recover $E_z$ even at high angle. A practical alternative is three linearly independent, calibrated electric projections at each voxel. The measurement must retain signs, relative channel phase, spatial registration and a common time origin.

Two separate tilted physical plane traces sample different positions. For a monochromatic directional amplitude $A(s)$ per solid angle, the projected two-dimensional Fourier coefficient on the plane normal to $n$ is proportional to the sum of $P_n A(s)$ and $P_n A(R_n s)$ divided by $k^2|s\cdot n|$, where $R_n s=s-2n(n\cdot s)$. This Jacobian follows from $d^2\kappa=k^2|s\cdot n|\,d\Omega_s$; a translated plane also has branch-dependent propagation phases. Known support in a common one-sided angular sector, or separate directional channels, allows each coefficient to be registered to the same $s$ before applying the frame result. For a finite-aperture implementation the coordinate remapping, Jacobians, spectral coverage and their uncertainties must enter the noise model.

Even after directional separation the norm matters. For reconstruction in the native $L^2(dx\,dy)$ norm of plane 1, each direction contributes a relative squared data gain
$$
 \frac{\|P_{n_1}A\|^2+
       |s\cdot n_1|\,\|P_{n_2}A\|^2/|s\cdot n_2|}{\|A\|^2}.
$$
This follows from the same Jacobians and Parseval. A positive lower bound on $|s\cdot n_1|/|s\cdot n_2|$ gives uniform stability by the frame inequality. Conversely, when this ratio tends to zero, take $A=P_s n_1$. Its plane-1 projection tends to zero and the second term loses its weight. An equally well conditioned pair of **normalized angular** readouts can therefore have arbitrarily poor noise gain for an extended, nearly grazing target-plane field.

**Exact bidirectional nullspace.** Two nonparallel planes intersect along a line with unit vector $\ell$. Take a nontrivial free scalar wave $\psi$ axisymmetric about that line, with smooth compactly supported axisymmetric initial data, and choose a Coulomb-gauge vector potential $\mathbf A=\nabla\times(\ell\psi)$. Its associated vacuum fields are $\mathbf E=-\partial_t\mathbf A$ and $\mathbf B=\nabla\times\mathbf A$. The fields have finite energy. $\mathbf E$ is azimuthal, hence its tangential components vanish on *every* plane through the line for all times. Suitable initial data give nonzero normal electric field on the target plane. No improvement in the sampling of those tangential traces can distinguish this pulse from zero.

**A one-way stability obstruction.** Requiring $s\cdot n_1>0$ removes that exact bidirectional example. It still leaves unstable modes in a pair of angularly unresolved tilted views. Choose $s$ near the common grazing direction $\ell$, with $s\cdot n_1=3\delta$ and $s\cdot n_2=\delta$ for small $\delta>0$. Such directions exist because the normals are linearly independent. Its second-plane reflection $r=R_{n_2}s$ also has $r\cdot n_1=(3-2n_1\cdot n_2)\delta>0$. Put transverse amplitudes $A(s)=P_s n_1$ and $A(r)=-P_r n_1$. The first plane sees two separate tangential amplitudes of order $\delta$ while the second sees the folded sum $P_{n_2}[P_s n_1-P_r n_1]=O(\delta)$. The target normal amplitudes have modulus $1-O(\delta^2)$. Smooth narrow matched angular patches about these directions have disjoint first-plane images. By Parseval the squared plane-trace norms integrate the squared amplitudes with weight proportional to $1/|s\cdot n_j|$. All three relevant cosines are comparable to $\delta$, so the ratio of combined-data norm to target normal-field norm is $O(\delta)$. Superposing a compact positive frequency band gives the same instability for finite-energy pulses. Thus an angular-support or direction-separation condition is substantive for two physical planes.

## Bandwidth and what the spatial map retains

For each resolved $(\kappa_x,\kappa_y,\omega)$ apply the vector reconstruction before transforming the *joint complex spectrum* back to $(x,y,t)$. A complex scalar transfer function with a zero, an aperture stop or an unmeasured polarization creates an additional measurement nullspace. Phase or timing offsets must be calibrated across channels and pixels; independent local time origins would erase pulse-front delays. A finite transverse window convolves angular components. An FFT of a cropped aperture cannot by itself separate them. Local spatial derivatives for the magnetic curl need a resolved neighbourhood of the target point. The spatial Nyquist condition for a rectangular angular passband is $\Delta x\le\pi/K_x$, $\Delta y\le\pi/K_y$, with measurement margins for edge effects.

For an ideal flat positive-frequency band of angular width $\Delta\omega$, the analytic-field impulse response is proportional to $e^{-i\omega_c t}\operatorname{sinc}(\Delta\omega t/2)$. For example, a **100-as first-zero separation** from the pulse centre requires $\hbar\Delta\omega=h/(100\ {\rm as})=41.36$ eV under that convention. A calibrated narrowband carrier can be timed more finely than this waveform-resolution scale. Sampling the real field without frequency conversion requires $\Delta t\le\pi/\omega_{\max}$; heterodyne sampling instead requires the measured complex baseband and its phase-referenced carrier. These are ideal sampling criteria. Gate transfer zeros, noise and the scanned time span delimit the reconstructible field in an instrument.

Run the standard-library checker from the project root with `python3 verify_maxwell.py`. It tests counterpropagating and evanescent mixtures, oblique projection and the grazing obstruction, the azimuthal nullspace and a time-dependent vector pulse at three transverse positions. [Code](verify_maxwell.py) · [Executed output](maxwell_output.txt)
