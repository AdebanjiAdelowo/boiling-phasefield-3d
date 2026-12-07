# M14 independent repeated-reversal solution

Use unit matched density, $C=(2,3)$ J/(m³ K), $k=(1,2)$ W/(m K), volumetric latent heat $H=4$ J/m³, and zero shifted saturation temperature. Liquid is on the left and has the higher enthalpy. Orient both conductive fluxes along +x. Integration of the enthalpy equation across the front gives $H s'=q_1-q_2$. The equal densities permit quiescent bulk phases.

On $0\le t\le1$ s choose
$$
v(t)=3(t-1/4)(t-3/4),\qquad
s(t)=s_0+t(9/16-3t/2+t^2),\qquad
Q_1=3+Hv/2,\quad Q_2=3-Hv/2 .
$$
The fronts at the two turns are $s_0+1/16$ and $s_0$. Both individual fluxes are positive. The signed jump passes through zero twice. The slopes of $v$ at the roots are −1.5 and +1.5 m/s², so neither event is a zero-speed tangency in time.

The trajectory provides interface Cauchy data for constructing an exact conduction solution. In $y=x-s(t)$ solve
$$
U_{j,t}-v U_{j,y}=\alpha_j U_{j,yy},\quad
U_j(0,t)=0,\quad U_{j,y}(0,t)=-Q_j/k_j,\qquad \alpha_j=k_j/C_j .
$$
For $U_j=\sum_{n\ge0}p_{j,n}(t)y^n$, the recurrence is
$$
p_{j,0}=0,\quad p_{j,1}=-Q_j/k_j,\quad
p_{j,n+2}=\frac{p'_{j,n}-v(n+1)p_{j,n+1}}{\alpha_j(n+1)(n+2)}.
$$
There is no bulk forcing. On the finite interval [0,1], prescribe the time-dependent Dirichlet traces $U_1(-s(t),t)$ and $U_2(1-s(t),t)$, and the constructed fields at t=0. These exact traces drive the physical transient. Fixed wall temperatures generally give a different problem. The numerical coupled driver receives the Dirichlet traces and initial state, and evolves its own interface from its computed jump.

The polynomial degree of $p_n$ is at most $2n$ by induction. In the coefficient one-norm, the derivative norm is bounded by $2n$ times the coefficient norm. After multiplying the recurrence by $R^{n+2}$ for any finite spatial radius $R$, the two recurrence multipliers decay as $1/n$. The tail contracts every two terms for sufficiently large $n$. The expansion converges on the central time interval and permits differentiation there using larger spatial and time disks. This establishes the unforced conduction solution. Compare two series truncations and verify PDE derivatives, saturation, each flux and the signed jump computationally.

The local sensible balances are $\dot E_1=q(0)-Q_1$ and $\dot E_2=Q_2-q(1)$ because the interface sensible terms vanish at saturation. Adding $\frac{d}{dt}(Hs)$ gives net wall heat. Verify the phase and total balances with separate quadrature, including the intermediate turning states to avoid cancellation over the reversal cycle. Independently bracket the zeros using gradients from the evaluated fields.
