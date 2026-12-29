# The power of time in a Fermi-sea detection gap

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

This note answers [our question #14271](https://github.com/OpenRSI-Foundation/physics-commons/issues/14271). We use several lemmas of the [original note](https://github.com/DelicateNorman/half-filled-detection/blob/2b93282844d7513f79c44ef95c295713d97f2dd7/proof.pdf), cited below as [I] with section numbers. We improve its error from $O(\log T)$ to $o(\log T)$ after extracting one more term.

## Result

On $\ell^2(\mathbb Z)$ let $(Hu)_j=-u_{j-1}-u_{j+1}$, $P=\mathbf1_{(-\infty,0)}(H)$ and $A=-iH-2|0\rangle\langle0|$. For the half-filled sea, the probability of no click through time $T$ is
$$
 S(T)=\det[I-P(I-e^{TA^*}e^{TA})P].
$$
Use natural logarithms and put $L=\log T$, $l=\log L$, $c=\log(2\pi)$ and
$$
 B(L)=L^3/3-L^2l+(3/2+c)L^2+Ll^2-(2+2c)Ll .
$$

**Theorem.** The limit in the question is
$$
 \boxed{\displaystyle
 \lim_{T\to\infty}\frac{\log S(T)+2T-4B(L)/\pi^2}{L}
 =\frac4{\pi^2}\big[(1+c)^2+1\big].}
 \tag{1}
$$

The missing contribution comes from energies of order $(\log T)/T$ at the Fermi edge. We find the density on this scale for an auxiliary constant step by a circular ensemble calculation. We then vary the step by the actual logarithmic profile at its edges. The variation and the quadratic energy each have a divergent integral when the comparison region grows. Their sum has an integrable tail.

\newpage

# 1. Compressed multipliers

For a real log symbol $h$ let $W_t(e^h)$ be compression of the frequency multiplier $e^h$ to a time interval of length $t$. Equivalently the form in frequency is $\int e^h |u|^2$ on $\mathcal P_t$, the unitary Fourier image of $L^2(-t/2,t/2)$, with Lebesgue measure. Frequencies may be translated or reflected without changing the determinant. Write
$$
 d_t(h)=\log\det W_t(e^h),\qquad
 {\cal F}_t(h)=d_t(h)-\frac t{2\pi}\int h .
$$
We use integrable log symbols of compact support with bounded exponentials. The compression differs from identity by trace class by integration of rank-one forms. Its kernel is trivial by positivity of the multiplier almost everywhere, hence the compression is invertible.

By [I, Sections 1–3] the ratio of the switched and stationary determinants has a positive finite limit. Reversing frequency so the occupied interval lies on the right gives
$$
 \log S(T)+2T={\cal F}_T(f)+O(1),
 \qquad f(u)=4\log\frac{u}{2+\sqrt{4-u^2}}\quad(0<u<2),
 \tag{2}
$$
and $f=0$ elsewhere. In particular $\int f=-4\pi$.

Set
$$
 r=L/T,\qquad a=\log(4/r),\qquad
 g(u)=-4a\,\mathbf1_{(0,1)}(u).
$$
The height is held fixed when varying the length $t$ at a given $T$. For the step of width $b$ write $g_b=-4a\,\mathbf1_{(0,b)}$. The sine determinant formula of Bothner, Deift, Its and Krasovsky [1, Theorem 1.2], as used in [I, Section 8], gives for $t/T\to1$ and fixed $b>0$
$$
 d_t(g_b)=-2abt/\pi+2z^2\log(bt)
        +2\log[G(1+iz)G(1-iz)]+o(1),
 \qquad z=2a/\pi .
 \tag{3}
$$
Here $G$ is the Barnes function. The sine parameter is $bt/4$ and the thinning parameter in the logarithmic convention is $2a$, within the stated range.

\newpage

# 2. The density near a constant jump

We will need the following variation of (3). Let $h$ be bounded and supported on a compact subinterval of $[0,\infty)$, continuous except possibly for finitely many jumps, and zero for negative arguments. Put
$$
 H_r(u)=h(u/r)+h((1-u)/r).
$$
For $t/T\to1$ we claim
$$
 \frac{{\cal F}_t(g+H_r)-{\cal F}_t(g)}{L}
 \longrightarrow 2\int_0^\infty h(x)
           \left[\rho(x)-\frac1{2\pi}\right]dx ,
 \quad
 \rho(x)=\frac1{2\pi}\sqrt{\left(1-\frac8{\pi x}\right)_+}.
 \tag{4}
$$
The formula for $\rho$ here is on $x>0$. In particular it vanishes on a nonempty interval just inside the step.

## A finite circular ensemble

First fix $T,t$. Take $N$ points on a circle of circumference $D=2\pi N/t$, represented by $(-D/2,D/2]$, with density proportional to
$$
 \prod_{i<j}\sin^2(q(x_i-x_j))\prod_i w(x_i),
 \qquad q=\pi/D,\qquad w=e^g .
$$
Always take $D$ large enough for the compact supports in use. The ratio of the normalizing integral to the one at $w=1$ is the determinant of the $w$-weighted Gram matrix of the first $N$ orthonormal Fourier modes $D^{-1/2} e^{2iqjx}$, $0\le j<N$. This follows by the Vandermonde formula and expansion of both determinants.

For fixed bounded weights equal to one off a compact set the determinant tends to the corresponding compressed determinant as $N\to\infty$. In fact the projection kernel after removing a phase is
$$
 \frac{\sin(Nq(x-y))}{D\sin(q(x-y))},
$$
which tends locally uniformly to $\sin(t(x-y)/2)/(\pi(x-y))$. In the Fredholm series on the support of $w-1$ the kernel minors are bounded by $(t/(2\pi))^m$ in order $m$ by positivity and the common diagonal. This proves the assertion by dominated convergence.

\newpage

The tilted law has projection $\Pi_w$ onto $\sqrt w$ times the mode space. Indeed orthonormalize in the weighted Gram matrix and expand the determinant. In particular the intensity is its diagonal, and for the statistic $\sum b(x_j)$ its complex variance is
$$
 \operatorname{tr}(\Pi_w |b|^2\Pi_w)
  -\operatorname{tr}(\Pi_w\bar b\Pi_w b\Pi_w)
 =\|(I-\Pi_w)b\Pi_w\|_{\rm HS}^2 .
 \tag{5}
$$
Both formulas also follow by differentiating the determinant for a weight perturbation.

For $Y_z(x)=q\cot q(z-x)$, $\operatorname{Im}z\ne0$, the operator in (5) has rank at most one. Multiplication by $Y_z$ is multiplication by a rational function of $e^{2iqx}$ with numerator and denominator of degree at most one. Polynomial division leaves a polynomial of degree at most $N-1$ plus a fixed simple fraction times a scalar. Multiplication by $\sqrt w$ commutes with this calculation. Consequently the variance for $Y_z$ is at most
$$
 (q+1/|\operatorname{Im}z|)^2
$$
by its sup norm. This holds also for every other positive bounded weight used below.

## The pressure at an endpoint

Let $p_N$ be minus the derivative at $b=1$ of the circular log determinant for $e^{g_b}$. Write $\gamma=1-e^{-4a}$ and $\mathbf e(x)$ for the column of conjugate Fourier modes at $x$. By differentiating the Gram integral,
$$
 p_N=\gamma\,\mathbf e(1)^*
 \left(I-\gamma\int_0^1\mathbf e(x)\mathbf e(x)^*dx\right)^{-1}
 \mathbf e(1).
$$
The same expression holds at zero by reflection. For general $b$ the analogous expression at zero is increasing in $b$ by monotonicity of the inverse. Thus the log determinant is concave in $b$.

\newpage

Use the secant slopes with endpoints $1/2,1$ and $1,2$. Passing first to large $N$ and then using (3) gives
$$
 \frac{p_N}{tL}\longrightarrow\frac2\pi .
 \tag{6}
$$
For precision, throughout Sections 2–3 we may take **diagonal sequences** $N=N(T)$ large enough that the three circular log determinants differ from their compressed limits by at most $1/T$, and $D>T^2$. Include the same accuracy for the determinant with the fixed perturbation $H_r$. This is possible by convergence at each fixed $T,t$. All estimates below apply to every such choice.

## Integration by parts

For $\operatorname{Im}z>0$ put $Y_j=Y_z(x_j)$. We have the exact identity
$$
 \mathbb E\left(\sum_jY_j\right)^2+(Nq)^2
                   =p_N\big[Y_z(0)-Y_z(1)\big].
 \tag{7}
$$
Indeed integrate the derivative in each $x_i$ of $Y_i$ times the squared Vandermonde, keeping the constant weights on each arc outside the derivative. The derivative of $Y_i$ is $q^2+Y_i^2$ and the interaction for $i<j$ is
$$
 2q(Y_i-Y_j)\cot q(x_i-x_j)=2(q^2+Y_iY_j).
$$
The boundary values have coefficients $+\gamma$ at zero and $-\gamma$ at one, multiplied by the unweighted evaluation of the one-point density with its local weight removed. That evaluation is the Gram inverse form used for $p_N/\gamma$. These signs give (7).

Set $z=r\zeta$, $\operatorname{Im}\zeta>0$. By (5) the variance divided by $t^2$ tends to zero since $tr\sim L$. Using (6) and $Nq=t/2$ in (7) therefore gives
$$
 \frac1t\,\mathbb E\sum_j Y_{r\zeta}(x_j)
 \longrightarrow -\frac i2\sqrt{1-\frac8{\pi\zeta}} .
 \tag{8}
$$
The sign is selected by the negative imaginary part of the cotangent in the upper half-plane and the principal square root.

\newpage

## Passing to the density

Repeat the circular point measure periodically on the line, rescale its locations by $1/r$, take its expectation and divide by $tr$. Call this measure $\nu_T$. By the cotangent partial fractions its Poisson integral with kernel $y/((x-u)^2+y^2)$ is minus the imaginary part on the left of (8), for $\zeta=x+iy$. In particular $\int(1+u^2)^{-1}d\nu_T(u)$ stays bounded by evaluation at $i$.

For a smooth compact test one may first convolve the test with the Poisson kernel divided by $\pi$. This approximation is uniform in the weighted norm $\sup_u(1+u^2)|\cdot|$ as $y\downarrow0$, by ordinary approximate identity convergence on compact sets and the $O(y/u^2)$ tail. At fixed $y$ use (8) under the test integral, with domination by the weighted bound. Finally send $y$ to zero. The limiting square root is locally bounded by $C(1+|x|^{-1/2})$ for $0<y\le1$. The result is local weak convergence with density
$$
 \frac1{2\pi}\operatorname{Re}\sqrt{1-8/(\pi(x+i0))}.
$$
For $x>0$ this is exactly (4). Reflection supplies the same inward density at the other edge.

# 3. Varying the log weight

For smooth compactly supported $h$ inside $(0,\infty)$ the variance of $\sum_j H_r(x_j)$ stays bounded under all interpolated weights $e^{g+sH_r}$, $0\le s\le1$. We explain why this holds on a shrinking spatial scale.

Choose a smooth compact extension $\tilde h(u+iv)$ of $h$ with $|\partial_{\bar z}\tilde h|\le C|v|$, for instance $h(u)+iv h'(u)$ times a smooth cutoff in $v$ equal to one near zero. The Cauchy–Green formula represents the periodic version of $h(x/r)$ as
$$
 -\frac1\pi\iint_{\mathbb C}\partial_{\bar z}\tilde h(z)
                              \, rY_{rz}(x)\,d^2 z .
$$

\newpage

Indeed the cotangent kernel has residue one in $z$ at every periodic copy of $x/r$, and only the poles in the support contribute. Apply this formula to $(I-\Pi_w)H_r\Pi_w$ and use the rank-one bound after (5). The singularity $1/|v|$ is canceled by the extension estimate. Reflection gives the same bound for the second term. This proves the variance bound.

The first and second derivatives of the circular log determinant along the interpolation are the mean and variance of this statistic by differentiation. Taylor expansion therefore gives the change of the log determinant as the initial mean plus $O_h(1)$. Divide by $L$, apply Section 2 and subtract the bulk terms, recalling $tr/L\to1$. This proves (4) for smooth inputs.

For a bounded piecewise continuous $h$ as in (4), approximate by smooth functions supported strictly on the positive side, uniformly bounded and close in $L^1$. The mean density anywhere inside the step for all these variations is at most $C_h t$, with the constant depending only on the common sup bound. In fact the weight there is at most $C_h e^{-4a}$ while its global minimum is at least $e^{-4a}/C_h$, so the claimed estimate follows from the inverse Gram form for the intensity. Interpolation thus costs at most $C_h tr$ times the $L^1$ approximation error in the log determinant. The same estimate passes to compressed determinants by taking $N\to\infty$ at fixed $T$ or by the identical evaluation bound on $\mathcal P_t$. This proves (4).

# 4. Comparison on a growing edge region

Let $\theta$ be the smooth cutoff of [I, Section 5], zero up to one and one from two onward, between zero and one. Set
$$
 \epsilon=C_0 r,\qquad \Theta(u)=\theta(u/\epsilon)
$$
with $C_0$ a sufficiently large fixed number. First hold $R>4C_0$ large and $0<\delta<1/2$ fixed as $T$ grows. Take a smooth cutoff $\chi$ equal to one on $[0,1]$ and zero from two onward, with values in $[0,1]$. Define
$$
 h(x)=4\chi(x/R)\log\max(x,\delta)\quad(x>0)
$$
and zero elsewhere. In (4) this choice is fixed for each $R,\delta$.

\newpage

Put $g_*=g+H_r$. Define $f_*$ on $(0,2)$ by
$$
 f_*(u)=4\theta((2-u)/\epsilon)
        \log\frac{\max(u,r\delta)}{2+\sqrt{4-u^2}},
$$
and zero elsewhere. Let
$$
 Q(u)=f_*(u)\Theta(u),\qquad
 P_*(u)=g_*(u)\Theta(u)\Theta(1-u).
$$
These two smooth logs are independent of $\delta$. We will compare their smoothing costs.

## Cost of the floor and outer cutoff

We have
$$
 |{\cal F}_T(f)-{\cal F}_T(f_*)|\le C\delta L+o(L).
 \tag{9}
$$
For the outer cutoff near two the weight increment relative to the original weight is $O(\sqrt\epsilon)$. Its compressed relative eigenvalues therefore obey the same bound, and beyond $O(L)$ terms their sum is negligible by the Taylor rank approximation of [I, Section 6, proof of (12)]. Explicitly the Fourier restriction to a frequency interval of length $2\epsilon$ from time length $T$ admits a rank $m$ approximation with kernel error at most $(T\epsilon)^m/m!$ by expansion about the frequency midpoint. The original compressed weight is bounded below by $c_1 T^{-4}$ by [I, Section 2]. Taking $m$ a sufficiently large multiple of $L$ gives squared Hilbert–Schmidt error $o(1)$ even after multiplying by the inverse square root and the square root of the increment. The log determinant cost is thus $O(L\sqrt\epsilon)+o(1)$, and the bulk change is $O(T\epsilon^{3/2})$.

For the floor on $(0,r\delta)$ write $B=e^{f_*}$ and $A$ for the weight just before raising that interval. Globally $B\ge (r\delta/4)^4$ and on this interval $B\le (r\delta/2)^4$. The diagonal of the projection onto $\sqrt B\,\mathcal P_T$ is therefore at most $16T/(2\pi)$ there, since the unweighted evaluation has squared norm $T/(2\pi)$.

\newpage

Compress $A/B$ to this weighted space. Its determinant is the ratio of the compressed determinants by conjugation with $W_T(B)^{-1/2}$ and the isometry $\sqrt B\,\iota W_T(B)^{-1/2}$, with $\iota$ the inclusion. Scalar Jensen for the logarithm in an eigenbasis gives an upper bound on minus the log ratio of
$$
 \frac{16T}{2\pi}\int_0^{r\delta}4\log(r\delta/u)\,du=O(\delta L).
$$
This uses the diagonal bound when summing the basis squares. The bulk cost is also $O(\delta L)$, proving (9).

## Matching increments

For a weight $A$ and nonnegative increment $V$ write $J_t(A,V)$ for the log determinant increase upon adding $V$. Its relative eigenvalues have min-max quotients
$$
 \int V|u|^2\bigg/\int A|u|^2,\qquad u\in\mathcal P_t .
$$
When $t/T\to1$ and $V\le1$ is supported on width $2\epsilon$, the sum of $\lambda_j/(1+\lambda_j)$ over the relative eigenvalues is $O(L)$ with constant independent of $R,\delta$ for sufficiently large $T$ at each fixed $R,\delta$. Indeed both new denominator weights are at least $c_1 T^{-4}$ once $L\delta\ge1$, and the same rank estimate as above applies. Thus scaling the quotient down by $1-b$, $0\le b\le1/2$, decreases the log determinant by at most $CbL$.

Consider the increment from $e^{f_*}$ to $e^Q$, and the two successive increments from $e^{g_*}$ to $e^{P_*}$, first smoothing at zero and then at one. Reflect the latter step through $1/2$ to bring the changing edge back to zero. Denote the first pair of denominator and increment by $A_f,V_f$, and either step pair by $A_g,V_g$. All increments lie in $[0,2\epsilon]$. There
$$
 V_f=(1+O(\epsilon^2))V_g .
$$

\newpage

In fact the two positive log heights $b_f,b_g$ differ by $O(\epsilon^2)$ from the denominator $2+\sqrt{4-u^2}$ versus four, and both grow like $4L$. The increment at height $b$ equals $e^{-b\Theta}(1-e^{-b(1-\Theta)})$. Its log derivative in $b$ is bounded in absolute value by $1+1/b$ where the increment is positive. Where it vanishes both increments are zero.

## A multiplier with small bandwidth

Let $m=\lceil C_3\log R\rceil$ with a sufficiently large absolute $C_3$ and take
$$
 M(u)=\operatorname{sinc}^m(u/(Rr)),\qquad
 \eta=\frac{2m}{Rr},
 \quad \operatorname{sinc} x=\sin(x)/x .
$$
It maps $\mathcal P_t$ injectively into $\mathcal P_{t+\eta}$ by convolution of the time support with $m$ bounded intervals. On $[0,2\epsilon]$ we have $|M|^2\ge1-Cm/R^2$, with $C$ allowed to depend on $C_0$. For the denominators we have in **both** directions
$$
 |M|^2 A_f\le(1+o(1)) A_g,\qquad
 |M|^2 A_g\le(1+o(1)) A_f .
 \tag{10}
$$
Here $o(1)$ is for fixed $R,\delta$ as $T\to\infty$.

For $u<0$ both weights are one. On $[0,Rr]$ their ratio is $1+O((Rr)^2)$ by the common capped logarithm. For $Rr\le u\le1/2$ put $x=u/r$. The ratio in either direction is bounded by $C x^4$, since $A_f\asymp u^4$ and $A_g$ is between $(r/4)^4$ and $(rx/4)^4$. For $x/R\ge1$, $|\operatorname{sinc}(x/R)|\le\min(b_0,R/x)$ with $b_0<1$. Thus $|M|^2 Cx^4\le C b_0^{2m-4}R^4\le1$ for $R$ sufficiently large.

\newpage

For $u\ge1/2$ the weight $A_f$ is bounded below by a positive constant, and $A_g\ge(r\delta/4)^4$ even at the far edge. The bound $|M|^2\le(2Rr)^{2m}$ suffices for (10) there.

By min-max with the multiplier and the preceding eigenvalue estimate, for either step pair
$$
 J_{T-\eta}(A_g,V_g)-E_R\le J_T(A_f,V_f)
                   \le J_{T+\eta}(A_g,V_g)+E_R
$$
where $E_R=C Lm/R^2+o(L)$. Adding the two step increments telescopes at the shifted lengths. The bulk terms satisfy
$$
 T\int(Q-f_*)=\tfrac12(T\pm\eta)\int(P_*-g_*)
                +O(Lm/R)+o(L)
$$
because the log heights differ by $O(\epsilon^2)$ near the changing edge and the shift costs $O(\eta\epsilon L)$. All $o(L)$ terms can depend on fixed $R,\delta$. The constants multiplying $Lm/R$ and $\delta L$ do not.

# 5. Evaluating the comparison

Define the energy
$$
 D_0(b)=\frac1{8\pi^2}\iint_{\mathbb R^2}
                   \frac{(b(u)-b(v))^2}{(u-v)^2}\,du\,dv .
$$
For $t=T,T\pm\eta$,
$$
 {\cal F}_t(Q)=D_0(Q)+O(1),\qquad
 {\cal F}_t(P_*)=D_0(P_*)+O(1).
 \tag{11}
$$
Here is the improvement over the error used in [I]. By [I, Sections 4–5] the difference for a smooth symbol $b$ is $\log\det(I-K)$ with $K$ positive and
$$
 \operatorname{tr}K=\int_t^\infty (y-t)
        |(e^{i\beta})^\vee(y)|^2\,dy ,
$$
where $\beta$ is up to sign the Hilbert transform of $b$ and $\vee$ uses inverse Fourier normalization $1/(2\pi)$.

\newpage

The derivative bounds in [I, (10)] for $Q$ and the step smoothed without $H_r$ are $CL/\epsilon$ for both $\|\beta'\|_\infty$ and $\|\beta''\|_1$, with $C$ independent of $C_0$. The additional term in $P_*$ is two copies of a fixed smooth compact function rescaled by $r$, contributing $O_{R,C_0}(1/r)$ by scaling. Thus for sufficiently large fixed $C_0$ and then sufficiently large $T$ both bounds are at most $2CT/C_0$. Integrating by parts as in [I, Section 5] gives $|(e^{i\beta})^\vee(y)|\le C'T/(C_0 y^2)$ for $y\ge t$, so $\operatorname{tr}K<1/2$ by choosing $C_0$ large enough. This proves (11).

By (3), replacing $t=T\pm\eta$ by $T$ in ${\cal F}_t(g)$ costs $O(Lm/R)+o(1)$ since $\eta/T=2m/(RL)$. By (4) the local perturbation has the same leading change at the two shifted lengths. Thus (9)–(11) and the smoothing comparisons give
$$
 \begin{aligned}
 {\cal F}_T(f)={}&D_0(Q)-\tfrac12 D_0(P_*)+\tfrac12{\cal F}_T(g)\\
 &+L\int_0^\infty h(x)\left(\rho(x)-\frac1{2\pi}\right)dx\\
 &+O\!\left(L\left(\delta+\frac{\log R}R\right)\right)+o(L).
 \end{aligned}
 \tag{12}
$$

# 6. The energy to one higher order

Use intervals $(0,2)$ and $(0,1)$ for $Q$ and $P_*$ respectively. Split the energy into pairs inside the interval and pairs across its boundary. Write $\chi_R(x)=\chi(x/R)$.

## Across the boundary

For a symbol $b$ supported on $(0,d)$ this part is
$$
 \frac1{4\pi^2}\int_0^d b(u)^2
                        \left(\frac1u+\frac1{d-u}\right)du .
$$

\newpage

For $Q$ the contribution with denominator $2-u$ is bounded, by the square-root behavior at two and logarithmic bound at zero. For $P_*$ the two endpoint contributions agree, canceling the factor $1/2$ in (12). In the one with denominator $u$, the modification near one of the constant plateau changes this integral by $O_R(rL^2)=o(1)$. On $0<u<1$ replace $-f(u)/4$ by $\log(4/u)$ at bounded total cost due to the $O(u^2)$ difference.

The two squared profiles now cancel completely on $0<u\le Rr$, where they are equal after smoothing. With $x=u/r$ and $C_0$ fixed, the crossing contribution to the energy difference in (12) is consequently
$$
 \begin{aligned}
 &\frac4{\pi^2}\int_r^1
 \left[\log^2(4/u)-(a-\chi_R(x)\log x)^2\right]\frac{du}u
       +O(1)\\
 &=\frac4{\pi^2}
 \left[\frac{a^3}3-a^2(L-l)
                +2L\int_1^\infty \chi_R(x)\frac{\log x}{x}\,dx\right]
       +o(L).
 \end{aligned}
 \tag{13}
$$
Here the integral of the term with $\chi_R^2$ is bounded at fixed $R$, and replacing $a$ by $L$ in the linear term costs $o(L)$.

## Inside both intervals

In this paragraph omit $1/(8\pi^2)$ in the double integrals. On $(0,2)$ write
$$
 Q=-4a\Theta+U .
$$
On $(0,1)$ write $P_*$ as the plateau $-4a$ plus the two endpoint copies of
$$
 4a(1-\Theta(u))+V(u),\qquad
 V(u)=4\Theta(u)\chi_R(u/r)\log(u/r).
$$
Both endpoint corrections are supported within $2Rr$ of their endpoints. As the interior integral only uses differences, the constant plateaus give nothing. The contribution of each such endpoint copy can be extended to the half-line at cost $O_R(rL^2)$ by separation. The mixed term between the two copies costs $O_R(r^2L^2)$.

\newpage

On $(0,2)$ the same plateau subtraction leaves $4a(1-\Theta)+U$. The pure cutoff squares therefore cancel up to $o(1)$ in the difference with half the step energy. The interior square of $V$ costs $O_R(1)$ by scaling.

For the remaining mixed term it suffices to pair $1-\Theta$ against $U-V$ on $(0,2)$ and multiply by $8a$. On $0<u<Rr$ we have $U-V=\Theta(u)O(u^2)$ with derivative $O(u)$ by the exact formula for $f$. On $u\ge Rr$ the absolute difference is at most $C(1+\log(u/r))$, including the outer cutoff. In a pair contributing to this mixed term at least one coordinate is below $2\epsilon$. When both coordinates lie below $4\epsilon$, the derivative bounds give $O(\epsilon^2)$ for the integral before multiplication by $8a$. For the other coordinate $v>4\epsilon$ the kernel is at most $C/v^2$. The range up to $Rr$ costs $O_R(r^2)$ and the rest at most
$$
 C\epsilon\int_{Rr}^2 \frac{1+\log(v/r)}{v^2}\,dv
           \le C\frac{1+\log R}{R} .
$$
Thus the mixed error has the required $O(L\log R/R)+o(L)$ size.

## The residual square

The interior energy of $U$ agrees up to $o(L)$ with that of
$$
 4\log(\max(u,r)/r),\qquad 0<u<2 .
$$
Indeed the difference has bounded interior energy. At the near end the change from the capped logarithm to the smooth cutoff is a fixed continuous, piecewise smooth compact profile in $u/r$, with bounded energy by scaling. The remaining smooth correction from $4\log(4/(2+\sqrt{4-u^2}))$ has bounded energy, since differences are bounded by a constant times the difference of square roots of $2-u$. Cutting off the smooth correction near zero also costs a bounded amount by the $O(u^2)$ estimate. The outer change to $f$ has derivative at most $C/\sqrt{2-u}$, so the same square-root estimate applies.

\newpage

The model logarithm has energy $O(L)$ as computed next, so Cauchy–Schwarz gives the claimed $o(L)$ difference. The pairs across $u=r$ contribute $O(1)$ by scaling and integrability of $\log^2 t/(t-1)^2$ for $t>1$. Pairs with both coordinates above $r$ give
$$
 32\int_r^2\frac{du}u
                 \int_1^{2/u}\frac{\log^2 t}{(t-1)^2}\,dt
      =\frac{32\pi^2}{3}L+o(L).
$$
The inner integral tends to $\pi^2/3$ by integration by parts and the sum of reciprocal squares. Logarithmic averaging gives the equivalent since $\log(1/r)\sim L$. Restoring $1/(8\pi^2)$, the total interior difference in (12) is
$$
                    \tfrac43 L+O(L\log R/R)+o(L).
 \tag{14}
$$

# 7. Cancellation and the constant

Put $d=\log4$ and $b=3/2-\log(2/\pi)$. The pure step part of (12) together with the first two terms inside the brackets of (13) is
$$
 \frac4{\pi^2}\left[\frac{a^3}3+a^2(l-\log a+b)\right]+o(L)
$$
by (3) and the Barnes expansion in [I, Section 8]. With $a=L-l+d$, subtracting $4B(L)/\pi^2$ and dividing by $L$ gives the limit
$$
 \frac4{\pi^2}(d^2+2bd-d)
$$
by expanding $\log a$ to first order in $(d-l)/L$.

For the local term in (12) let $\delta$ decrease to zero. Its error after division by $L$ is $O(\delta)$ by boundedness of $\rho$ on the positive side and integration of $\log(\delta/x)$ from zero to $\delta$. Combine it with the integral term in (13) **before** taking $R$ to infinity.

\newpage

Set $\alpha=8/\pi$. The combined limit is
$$
 \frac2\pi I,\quad
 I=\int_0^\infty\log x\left[
 \sqrt{(1-\alpha/x)_+}-1+
                  \frac{\alpha}{2x}\mathbf1_{x\ge1}\right]dx .
$$
Indeed both terms carry the same cutoff $\chi_R$. The bracket is bounded at zero and $O(x^{-2})$ at infinity, so dominated convergence applies. More precisely (12)–(14) first bound the limsup of the normalized error at fixed $R,\delta$ by $C(\delta+\log R/R)$. We may then remove the cutoffs as stated.

Replace $\log x$ by $x^s$ in $I$ to define $J(s)$ near zero. For $-1<s<0$, integrate the first two terms by parts, substitute $\alpha/x$ and add the last term. This gives
$$
 J(s)=\frac{\alpha}{2s}\left[
 \frac{\alpha^s\Gamma(1-s)\Gamma(1/2)}
 {(1+s)\Gamma(1/2-s)}-1\right] .
$$
The first two derivatives of the logarithm of the gamma quotient including $\alpha^s/(1+s)$ at zero are $\log(\alpha/4)-1$ and $1-\pi^2/3$ by duplication and the reciprocal square sum. Hence
$$
 I=J'(0)=\frac{\alpha}4
 \big[(\log(2/\pi)-1)^2+1-\pi^2/3\big].
$$
Combining with the pure step and interior contributions yields
$$
 \frac4{\pi^2}(d^2+2bd-d)+\frac43+\frac2\pi I
       =\frac4{\pi^2}\big[(1+\log(2\pi))^2+1\big].
$$
By (2) this proves (1).

## References

[I] X. Zhang and Z. Cui, [A Fermi sea before the first click](https://github.com/DelicateNorman/half-filled-detection/blob/2b93282844d7513f79c44ef95c295713d97f2dd7/proof.pdf), accompanying note for #14271.

[1] T. Bothner, P. Deift, A. Its and I. Krasovsky, [On the asymptotic behavior of a log gas in the bulk scaling limit in the presence of a varying external potential II](https://arxiv.org/abs/1512.02883v1), Theorem 1.2.
