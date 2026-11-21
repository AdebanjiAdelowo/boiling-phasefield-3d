# M13 independent two-sided reversal solution

Use common density 1, volumetric capacities $C=(2,3)$, conductivities $k=(1,2)$, volumetric latent heat $H=4$, and shifted saturation temperature zero. The high-enthalpy liquid is on the left, the solid on the right, with both fluxes oriented along +x. Each phase satisfies $C_j T_t=k_j T_{xx}$, and $\alpha_j=k_j/C_j$. Integrating enthalpy conservation across the interface gives $H\dot s=q_1-q_2$ since the sensible enthalpies vanish at saturation.

Set $s(t)=s_0+0.4t-0.8t^2$, $v(t)=0.4-1.6t$, and $Q_1=2+Hv/2$, $Q_2=2-Hv/2$. Both individual interface fluxes stay positive. The exact signed jump approaches zero continuously at 0.25 s and then becomes negative. To construct an unforced conduction solution with this motion, solve the spatial Cauchy problem at the moving saturation boundary and use the resulting wall temperatures as Dirichlet data. There is no volumetric source. The wall temperatures can vary in time.

With $y=x-s(t)$, the moving-coordinate temperature $U_j(y,t)$ obeys $\partial_t U_j-v\partial_y U_j=\alpha_j\partial_{yy} U_j$. Set $U_j(0,t)=0$, $\partial_y U_j(0,t)=-Q_j/k_j$ and expand $U_j=\sum_{n\ge0}p_{j,n}(t)y^n$. Matching powers gives
$$
p_{j,0}=0,\quad p_{j,1}=-Q_j/k_j,\quad
p_{j,n+2}=\frac{p'_{j,n}-v(n+1)p_{j,n+1}}{\alpha_j(n+1)(n+2)}.
$$
The coefficients are polynomials of degree at most $n$. In the polynomial coefficient one-norm $B_n$, on the unit time disk the derivative norm is bounded by $n B_n$. Thus $B_{n+2}\le [nB_n+\|v\|_1(n+1)B_{n+1}]/[\alpha_j(n+1)(n+2)]$. For any finite spatial radius this recurrence gives a contraction every two indices in the tail of $B_n |y|^n$, since both multipliers tend to zero. It yields local uniform convergence and permits differentiation (use a slightly larger radius for spatial derivatives and a smaller time disk for time derivatives). This establishes an exact analytic solution. A finite polynomial truncation is verified by order comparison and independent physical checks before use.

Impose $U_1(-s(t),t)$ at x=0 and $U_2(1-s(t),t)$ at x=1. Initialize the interiors from the constructed fields at t=0. These data are smooth at t=0. The finite-domain initial-boundary problem is therefore satisfied by the constructed fields. No numerical thermal operator generates the reference.

Integrating each phase separately, the moving endpoint contributes zero sensible heat at saturation. The phase sensible changes are the left wall minus left interface heat and right interface minus right wall heat. Latent inventory is $Hs$. Independent temporal quadrature of both wall and both interface fluxes, and spatial quadrature of both temperatures, check these identities. A bracketed root of the independently differentiated interface fluxes locates reversal. Numerically audit the PDE at interior points, phase signs, saturation, wall traces and both directions of motion.
