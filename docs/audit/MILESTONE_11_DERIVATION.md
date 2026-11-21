# M11 independent two-phase Neumann reference

Place liquid on the left of the interface s and solid on the right, with the normal pointing along +x. Both phases are stationary, have common density 1 kg/m³, and conduct heat with constants \(k_1=1,k_2=2\) W/(m K) and \(c_1=2,c_2=3\) J/(kg K). Use \(C_j=\rho c_j\), \(\alpha_j=k_j/C_j\), latent heat \(L=4\) J/kg, and saturation at 0 K in the benchmark's shifted temperature coordinate. The wall at x=0 has shifted temperature 2 K and the semi-infinite solid starts at −0.35 K and has that far-field temperature. Both phases meet at zero shifted temperature. The initial semi-infinite problem starts wholly solid with the interface at the wall. The computational problem starts at positive similarity age.

The heat equations are \(T_{j,t}=\alpha_j T_{j,xx}\). Heat flux \(q_j=-k_j T_{j,x}\) is positive along +x. The interface enthalpy on the left exceeds that on the right by \(\rho L\). Local conservation gives \(\rho L\dot{s}=q_1(s^-)-q_2(s^+)\). Excess left flux gives melting and positive speed. If the right flux exceeds the left, the same convention gives solidification. This similarity reference describes melting.

Let \(\eta_j=x/(2\sqrt{\alpha_j t})\), \(s(t)=2\lambda\sqrt{\alpha_1t}\) and \(\mu=\lambda\sqrt{\alpha_1/\alpha_2}\). The heat equation gives \(T_j''+2\eta_jT_j'=0\) in the similarity coordinate. Apply the wall, saturation and far-field values to get
$$
T_1=T_w\left[1-\operatorname{erf}(\eta_1)/\operatorname{erf}(\lambda)\right],
\qquad
T_2=T_\infty+(-T_\infty)\operatorname{erfc}(\eta_2)/\operatorname{erfc}(\mu).
$$
The analytical flux at any x is
$$
q_j(x,t)=\frac{k_j\Delta T_j e^{-\eta_j^2}}{\sqrt{\pi\alpha_j t}\,D_j},
\quad (D_1,D_2)=(\operatorname{erf}\lambda,\operatorname{erfc}\mu),
\quad(\Delta T_1,\Delta T_2)=(T_w,-T_\infty).
$$
Substitution at the interface yields
$$
\lambda=\frac{(c_1T_w/L)e^{-\lambda^2}}{\sqrt\pi\operatorname{erf}\lambda}
-\frac{(c_2(-T_\infty)/L)\sqrt{\alpha_2/\alpha_1}\,e^{-\mu^2}}
{\sqrt\pi\operatorname{erfc}\mu}.
$$
The first term decreases from infinity. The second term's magnitude increases because the reciprocal of the scaled complementary error function increases with its positive argument. Subtracting lambda gives a strictly decreasing residual with a unique positive zero. Solve it by bracketed scalar root finding. Check the solution using a separate evaluation of the individual dimensional fluxes and the analytical speed.

For inventories per unit area, integrate each phase's shifted temperature over its intersection with the cell, multiplied by \(C_j\). Primitives for erf and erfc are, respectively, \(z\operatorname{erf}z+e^{-z^2}/\sqrt\pi\) and \(z\operatorname{erfc}z-e^{-z^2}/\sqrt\pi\). The moving boundary terms in the sensible balances vanish because the shifted interface temperature is zero. Latent change is \(\rho L[s(t)-s(t_0)]\). Both analytical interface fluxes scale as \(t^{-1/2}\), so their time integrals are twice their coefficients times \(\sqrt{t}-\sqrt{t_0}\). Independently integrate the external fluxes in time. For a finite domain the phase sensible changes equal left boundary heat minus left interface heat, and right interface heat minus right boundary heat, respectively.

Use D=2 m with the exact time-dependent trace \(T_2(D,t)\). The restriction of the half-line solution exactly solves the truncated reference problem, since its right Dirichlet value is supplied at every time. The finite domain has a nonzero outlet heat flux. Include it explicitly. A fixed far-field value at D would introduce boundary error. Report the gap between the trace and the far-field temperature. Starting with the exact positive-age averages avoids the singular velocity and the initial boundary layer at zero age.
