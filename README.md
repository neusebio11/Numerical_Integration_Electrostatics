# Numerical Integration in Electrostatics

A computational physics project implementing numerical integration techniques to solve two classical electrostatics problems involving a ferroelectric annular disk.

---

## Overview

The charge density on the disk is

$$\sigma(r,\varphi) = \sigma_e \cos(2\varphi)(1 + \cos^3\varphi), \quad r_0 < r < 2r_0$$

All quantities are non-dimensionalised by the inner radius $r_0$, so lengths are in units of $r_0$ and the potential is in units of $\sigma_e r_0 / \varepsilon_0$.

---

## Exercise 1 — Electrostatic Potential of the Ferroelectric Disk

**Goal:** compute $\tilde{V}(R,\theta)$ numerically and analyse its asymptotic behaviour.

### 1.1 Surface Charge Density Profile

![Charge density profile](images/sigma_profile.png)

The angular profile $\sigma(\varphi) = \cos(2\varphi)(1+\cos^3\varphi)$ oscillates four times over $[0,2\pi]$ and integrates to zero — confirming zero net charge on the disk. The four-fold sign pattern is responsible for the vanishing monopole and the non-trivial dipole/quadrupole structure seen at large distances.

---

### 1.2 Numerical Integration Method

1. **Change of variable** $u = \cos\varphi$: the domain $[0,2\pi]$ is split into $[0,\pi]$ and $[\pi,2\pi]$. On each sub-interval the map is injective, and the two branches reduce to the canonical form

   $$\tilde{V} = \int_1^2 r\,dr \int_{-1}^{1} \frac{du}{\sqrt{1-u^2}} \left[\frac{(2u^2-1)(1+u^3)}{\sqrt{\cdots}} + \frac{(2u^2-1)(1-u^3)}{\sqrt{\cdots}}\right]$$

2. **Gauss–Chebyshev quadrature** for the $u$-integral — the $1/\sqrt{1-u^2}$ weight is absorbed exactly by the Chebyshev scheme.

3. **Composite Simpson 1/3 rule** for the radial integral over $\tilde{r} \in [1,2]$.

---

### 1.3 Potential Map over the 2D Grid

![Electrostatic potential contour](images/potential_contour.png)

The $50\times50$ contour map of $\tilde{V}(x,y)$ over $[-5r_0,5r_0]^2$ reveals:

- **Two-lobe structure** reflecting the $\cos(2\varphi)$ symmetry of $\sigma$: positive lobe along $+x$, negative lobe along $-x$.
- The annular disk region ($1 < r/r_0 < 2$) is visible as the transition band.
- Outside the disk the potential decays smoothly towards zero, consistent with a dominant dipole field at large $R$.

---

### 1.4 Asymptotic Decay at Large Distance

![Asymptotic decay](images/asymptotic_decay.png)

Log–log plot of $|\tilde{V}|$ along $\theta=0$ and $\theta=\pi/2$ from $R=r_0$ to $R=10^8 r_0$:

| Direction | Decay | Interpretation |
|-----------|-------|----------------|
| $\theta = 0$ (along $x$) | $\propto R^{-2}$ | **Dipolar** — observation point is parallel to $\mathbf{P}$ |
| $\theta = \pi/2$ (along $y$) | $\propto R^{-3}$ | **Quadrupolar** — observation point is perpendicular to $\mathbf{P}$, so the dipole term vanishes |

The disk carries $Q=0$ (no $1/R$ term) and $P_x \neq 0$, $P_y = 0$, which fully explains this angular anisotropy.

---

### 1.5 Multipolar Expansion (Romberg)

![Multipolar comparison](images/multipolar_comparison.png)

An adaptive Romberg method (tolerance $10^{-8}$) computes the multipole moments:

| Moment | Value |
|--------|-------|
| Total charge $Q$ | $\approx 0$ |
| Dipole $P_x$ | $\approx 3.66$ |
| Dipole $P_y$ | $\approx 0$ |
| Quadrupole $Q_{yy}$ | $\approx -17.67$ |

The plot overlays the full numerical integral with the multipolar approximations $P_x/R^2$ (black dashed) and $|Q_{yy}|/2R^3$ (red dashed). Both curves coincide with the numerical data in their respective asymptotic regimes, validating the expansion and the Romberg integration simultaneously.

---

## Exercise 2 — Induced Charge on a Perfect Conductor

**Goal:** compute the induced surface charge density $\sigma_\text{ind}(l)$ on a grounded conductor at $x=0$, with the disk at $x = d = 5r_0$.

### Method — Method of Images

The conductor is replaced by a mirror disk of charge $-\sigma_e$ at $x=-d$. At the conductor surface ($x=0$) the $x$-components of both fields add, giving (after non-dimensionalisation):

$$\mathcal{E}^x_\text{tot}(\tilde{l}) = \frac{1}{2\pi}\int_1^2\tilde{r}\,d\tilde{r}\int_{-1}^{1}\frac{du}{\sqrt{1-u^2}}\left[\frac{(\tilde{d}-\tilde{r}u)(2u^2-1)(1+u^3)}{(\cdots)^{3/2}}+\frac{(\tilde{d}+\tilde{r}u)(2u^2-1)(1-u^3)}{(\cdots)^{3/2}}\right]$$

Gauss's law then gives $\sigma_\text{ind}(l) = -\sigma_e\,\mathcal{E}^x_\text{tot}(l/r_0)$.

---

### 2.4 Normal Electric Field at the Conductor Surface

![Normal electric field](images/electric_field_Ex.png)

$\mathcal{E}^x_\text{tot}(l)$ is positive everywhere (field points into the conductor surface), symmetric in $l$, and peaked near $l=0$ — directly opposite the disk. The profile broadens on the scale of $d = 5r_0$, reflecting how the disk's field spreads laterally at distance $d$.

---

### 2.5 Induced Surface Charge Density

![Induced charge density — full profile](images/sigma_ind_profile.png)

The full profile of $\sigma_\text{ind}(l) = -\sigma_e\,\mathcal{E}^x_\text{tot}$ is:

- **Negative everywhere**: the induced charge opposes the disk's dipole.
- **Symmetric** in $l$ (the disk has $P_y=0$).
- **Peaked at $l=0$** and decaying to zero at large $|l|$.

![Induced charge density — tail behaviour](images/sigma_ind_tail.png)

The log–log plot confirms $\sigma_\text{ind} \propto l^{-3}$ for $l \gg r_0$ (black dashed line), consistent with the dipolar far field of the disk ($Q=0$, $P_x\neq0$). At large distances the disk looks like a point dipole, whose field — and hence induced charge — falls as $1/r^3$.

---

## Numerical Methods Summary

| Method | Used for | Key property |
|--------|----------|-------------|
| Gauss–Chebyshev quadrature | Angular integral | Exact for $1/\sqrt{1-u^2}$ weight; $N=40$ nodes |
| Composite Simpson 1/3 | Radial integral | $O(h^4)$ convergence; $M=100$ sub-intervals |
| Adaptive Romberg | Multipole coefficients | $O(h^{2k})$ after $k$ extrapolation steps; tol $10^{-8}$ |


