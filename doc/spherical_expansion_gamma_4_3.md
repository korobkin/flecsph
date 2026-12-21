# Hydrodynamics benchmark: spherical expansion into vacuum

## Governing equations

Newtonian inviscid Euler hydrodynamics in three spatial dimensions, without gravity, external forces, or heating. Use a gamma-law EOS with spatially uniform initial entropy:

$$
\Gamma=\frac43,\qquad p=(\Gamma-1)\rho u=K\rho^{4/3}.
$$

Here $u$ is specific internal energy and $K$ is constant.

## Parameters and initial conditions

Choose $R_0>0$, $\rho_0>0$, and $V>0$, where $V$ is the asymptotic surface velocity. Set $t_0=0$ without loss of generality. The EOS constant is

$$K=\frac{V^2}{16\rho_0^{1/3}}.$$

Initially, for $0\le r\le R_0$,

$$
\rho(0,r)=\rho_0\left(1-\frac{r^2}{R_0^2}\right)^3,
\qquad \boldsymbol v(0,\boldsymbol r)=0,
$$

$$p(0,r)=K\rho(0,r)^{4/3},\qquad u(0,r)=3K\rho(0,r)^{1/3}.$$

Outside the sphere, density and pressure vanish.

## Exact solution

Let $R(t)$ denote the outer radius, $x=r/R(t)$, and $s=\sqrt{1-R_0/R(t)}$. The self-similar shape function (equation 8 of Wollaeger et al.) is

$$\phi(x)=\rho_0R_0^3(1-x^2)^3,\qquad 0\le x\le1.$$

The corrected equation (9) is

$$
t=\frac{R}{V}s-\frac{R_0}{2V}\ln\left[\frac{R}{R_0}(1-s)^2\right].
$$

An equivalent, numerically preferable expression is

$$
Vt=\sqrt{R(R-R_0)}+R_0\operatorname{asinh}\sqrt{\frac{R}{R_0}-1}.
$$

The radius obeys

$$\ddot R=\frac{V^2R_0}{2R^2},\qquad \dot R=V\sqrt{1-R_0/R}$$

on the expanding branch, with $R(0)=R_0$ and $\dot R(0)=0$.

Inside the moving sphere ($x\le1$), the exact primitive variables are

$$\rho(t,r)=\rho_0\left(\frac{R_0}{R}\right)^3(1-x^2)^3,$$

$$\boldsymbol v(t,\boldsymbol r)=\frac{Vs}{R}\boldsymbol r,$$

$$p(t,r)=K\rho_0^{4/3}\left(\frac{R_0}{R}\right)^4(1-x^2)^4,$$

$$u(t,r)=\frac{3V^2}{16}\frac{R_0}{R}(1-x^2).$$

For $x>1$, set $\rho=p=0$ and all conserved fluid variables to zero. Velocity and specific internal energy are physically undefined in vacuum; zero is a convenient numerical convention.

## Numerical evaluation

Define $\tau=Vt/R_0$ and $q=\sqrt{R/R_0-1}$. Solve the scalar equation

$$q\sqrt{1+q^2}+\operatorname{asinh}(q)-\tau=0.$$

For $\tau\ge0$, the root is unique in $[0,\tau/2]$, since the derivative is $2\sqrt{1+q^2}\ge2$. Use bisection or safeguarded Newton iteration (return $q=0$ at $\tau=0$). Then

$$R=R_0(1+q^2),\qquad s=\frac{q}{\sqrt{1+q^2}}.$$

This avoids cancellation near the initial time and the singular derivative of the implicit equation in $R$.

## Conserved quantities and diagnostics

$$M=\frac{64\pi}{315}\rho_0R_0^3,$$

$$E_{\rm tot}=\frac{3}{22}MV^2,$$

$$E_{\rm int}=E_{\rm tot}\frac{R_0}{R},\qquad E_{\rm kin}=E_{\rm tot}\left(1-\frac{R_0}{R}\right).$$

The total linear and angular momenta vanish. Each material particle satisfies $\boldsymbol r(t)=\boldsymbol r(0)R(t)/R_0$. Near the initial time,

$$R(t)=R_0+\frac{V^2t^2}{4R_0}+O(t^4).$$

At late times, $R(t)\sim Vt$ and $\dot R\to V$.

## Suggested dimensionless test

Use $R_0=\rho_0=V=1$, hence $K=1/16$, and compare at $t=0.5,1,2,5$. Choose a domain large enough to contain the cloud at the final time. Check density, velocity, pressure, surface radius, total mass, and total energy under resolution refinement. For finite-volume methods, compare with exact cell averages when practical. A numerical atmosphere, if required, modifies the exact vacuum problem and should be documented and tested for sensitivity.

## Reference

Wollaeger et al., *Impact of ejecta morphology and composition on the electromagnetic signatures of neutron star mergers*, [arXiv:1705.07084v1](https://arxiv.org/pdf/1705.07084v1), section 2.1.1, equations (8) and (9). Equation (8) is unchanged; the coefficient of the logarithm in equation (9) is corrected from $+R_0/V$ to $-R_0/(2V)$.
