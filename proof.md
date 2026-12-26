# A directional capillary cascade

**Stationary angular profiles at the Zakharov–Filonenko exponent**  
Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
26 December 2026 / Computer-assisted results for review

### The physical question

Short waves on a deep liquid have frequency proportional to wavenumber to the power $3/2$ when surface tension dominates gravity. At the usual constant energy flux exponent, is it possible to favor an **axis** without favoring a **direction** along that axis?

In the three-wave kinetic equation consider
$$
 n(\boldsymbol k)=|\boldsymbol k|^{-17/4}F(\arg\boldsymbol k),\quad
 F>0,\qquad \langle F\rangle=1 .
$$
We require stationarity at every nonzero wave vector, not merely a vanishing angular average. There is no forcing, damping, gravity term or finite basin in this question. As usual for an ideal cascade this is a scale-invariant inertial-range solution, not a finite-total-energy state.

**Open here.** Does a nonconstant $C^1$ profile exist with $F(\phi+\pi)=F(\phi)$ and strictly positive direct energy flux? The constant profile is excluded. Reversing a propagation vector is different from reflecting about a preferred direction.

### Results in this note

1. Without the half-turn symmetry we construct a strictly positive directional solution with positive flux. In one orientation $F(0)>5$ while $F(\pi)<0.01$. It is a solution of the full angular equation. We certify a zero near a trigonometric polynomial, not just a finite projection.
2. Under half-turn symmetry, every stationary profile with $|F-1|\le 0.04$ everywhere is constant. No reflection symmetry is used in this exclusion.
3. The isotropic profile is isolated even without the half-turn restriction. The angular average of the collision integral alone is identically zero for **every** profile at this exponent.

The anisotropic simulation of Kochurin and Korotkevich [1] motivates the distinction. Our result concerns the continuum collision operator. It does not identify the long-time limit of that computation, assert dynamical stability or derive kinetics from the free-surface equations.

\newpage

## 1. Equation and conventions

Use $\omega(k)=k^{3/2}$ and lower-case letters for magnitudes. Label a merging triad by $\boldsymbol k_0=\boldsymbol k_1+\boldsymbol k_2$ and $\omega_0=\omega_1+\omega_2$. Set
$$
 L(\boldsymbol p,\boldsymbol q)=\boldsymbol p\cdot\boldsymbol q+pq,
 \qquad
 \Delta=\delta^{(2)}(\boldsymbol k_0-\boldsymbol k_1-\boldsymbol k_2)
 \delta(\omega_0-\omega_1-\omega_2).
$$
Up to a common positive constant, use the vertex in [2, Eq. (3) and following display]:
$$
 V=(\omega_0\omega_1\omega_2)^{1/2}
 \left[
 \frac{L(\boldsymbol k_1,\boldsymbol k_2)}{k_0\sqrt{k_1 k_2}}
 -\frac{L(\boldsymbol k_0,-\boldsymbol k_1)}{k_2\sqrt{k_0 k_1}}
 -\frac{L(\boldsymbol k_0,-\boldsymbol k_2)}{k_1\sqrt{k_0 k_2}}
 \right].
$$
The collision operator $\mathcal C$ has the following weak form, with $d\boldsymbol k_i$ planar area and $n_i=n(\boldsymbol k_i)$:
$$
 \int \psi\,\mathcal C[n]\,d\boldsymbol k
 =
 \int |V|^2(n_1n_2-n_0n_2-n_0n_1)
 (\psi_0-\psi_1-\psi_2)\Delta\prod_{i=0}^2 d\boldsymbol k_i .
 \tag{1}
$$
Testing separately in the three roles reproduces one merging and two decay terms. We use compact tests away from the origin. Real surfaces do not require equal action at opposite wave vectors: the traveling canonical mode combines the surface elevation and surface potential with a relative factor of $i$. For example $\eta_{-k}=\bar\eta_k$ and $\psi_{-k}=\bar\psi_k$ for real fields do not make $\eta_{-k}+i\psi_{-k}$ equal to $\overline{\eta_k+i\psi_k}$.

### Notation

$\langle\cdot\rangle$ averages over the circle with $d\phi/(2\pi)$; $F_j=\langle F e^{-ij\phi}\rangle$ denotes a Fourier coefficient. Subscripts on $n$ or $\psi$ in (1) denote triad positions. Below $F(\phi+D)$ is denoted $F[D]$ with the same base angle throughout a formula.

\newpage

## 2. Resonance geometry and the soft end

Scale $k_0$ to one and order $x=k_1/k_0\le y=k_2/k_0$. Parametrize by
$$
 T=2^{-1/6},\quad 0<t\le T,\quad x=t^4,\quad
 u=t^6,\quad v=1-u,\quad Y=v^{1/3},\quad y=Y^2.
$$
The smaller and larger input make signed angles $A,-B$ with the output, or the reflected pair. Define
$$
 \begin{aligned}
 R&=1+Y^3/(1+Y+Y^2),&
 c&=t^2(R-t^2)/(2Y^2),\\
 C&=\arccos c,& B&=\arcsin(x\sin C),\qquad A=C-B .
 \end{aligned}
$$
Indeed $c=(1-x^2-y^2)/(2xy)$ by factoring $1-Y^4$; $C$ is the angle between the inputs. Both input projections are positive. At $T$, $A=B=C/2$.

The bracket of the vertex on this normalized triangle is
$$
 \sqrt{xy}(1+c)-\frac{\sqrt{x}}{y}(1-\cos A)
 -\frac{\sqrt{y}}{x}(1-\cos B)=x Z .
$$
To evaluate the difference stably, use $\cos A=x+yc$, $\cos B=y+xc$ and $1-\cos B=x^2(1-c^2)/(1+\cos B)$. This gives
$$
 Z=\frac{t^2-t^4}{y}
 +\frac{(1+Y)(R-t^2)}{2y}
 -\frac{Y(1-c^2)}{1+y+xc},\qquad
 W=\frac{Z^2Y^{-9/2}}{\sin C}. \tag{2}
$$
In particular $Z(0)=5/6$. Treating the terms of the vertex separately at the soft end would give the wrong power.

After the vector delta, polar integration in the small input gives the scalar delta Jacobian $(2/3)\sqrt y\,dx/\sin C$ per orientation at unit output: differentiate $y^{3/2}$ with respect to the input angle. Strip the occupation factor $(xy)^{-17/4}$ out of the quadratic expression. The weight left after multiplying by this factor and the squared vertex is proportional to $x^{-3/4}y^{-9/4}Z^2\,dx/\sin C=4W\,dt$. We absorb all common positive constants.

\newpage

## 3. From three radial scales to one circle

Write $\mathbb E_\pm$ for the average of a formula and its reflection $(A,B,C)\mapsto(-A,-B,-C)$. Define the imbalance on the normalized triad by
$$
 I_F=F[A]F[-B]-u^{17/6}F[0]F[-B]-v^{17/6}F[0]F[A].
$$
For the ansatz on page 1, stationarity is equivalent to $Q(F)=0$ on the circle, where
$$
 \langle Q(F)P\rangle=
 \int_0^T W\,\mathbb E_\pm
 \langle I_F(P[0]-uP[A]-vP[-B])\rangle\,dt .
 \tag{3}
$$

To verify this, take a test $\chi(k)P(\phi)$ in (1). The measure in the output radius $r$ is proportional to $r^{-5/2}dr$: the output contributes $r$, the constrained input $r^{1/2}$, the squared vertex $r^{9/2}$ and occupation products $r^{-17/2}$. Changing the test's radial variable from $r$ to $xr$ in the small-input term gives $x^{3/2}=u$, and the other input gives $v$. This proves (3) after dividing out the common radial integral. Equivalently the collision operator is proportional to $k^{-7/2}Q(F)(\phi)$.

The split into three roles is absolutely convergent for bounded profiles and radial tests supported in a compact subinterval of $(0,\infty)$. After the substitutions, all three weights are bounded by a constant times $W$, continuous even at zero. The angular output is continuous for continuous $F$, so a weak zero is a pointwise zero away from the origin.

### What a shell average misses

Since $u+v=1$, testing (3) with $P=1$ gives $\langle Q(F)\rangle=0$ without using stationarity. In particular any angular profile, whether or not it is an exact solution, passes that test. For constant $F$, rotation symmetry makes $Q$ constant too, hence zero. The KZ exponent alone gives no angular uniqueness.

\newpage

## 4. Direct flux and the strong form

The net energy entering $k>1$ from triads straddling that circle is, in the same positive normalization,
$$
 \mathcal P(F)=\int_0^T W(-u\log x-v\log y)
 \mathbb E_\pm\langle I_F\rangle\,dt . \tag{4}
$$
Indeed the energy factor changes $r^{-5/2}dr$ to $dr/r$. Count the part $u$ when $1<r\le1/x$ and $v$ when $1<r\le1/y$. Larger or smaller triads cancel internally or do not contribute. This definition integrates a difference within each triad, with no subtraction of infinite energy reservoirs. The same value holds at any positive radius. The logarithmic weight is between zero and $(2/3)\log 2<1/2$.

### The angular equation in gain and loss form

Put $a=t^{23}=u^{23/6}$ and $b=Y^{23/2}=v^{23/6}$. Change base angle so that the test is at zero in each term of (3). The result is
$$
 \begin{aligned}
 Q(F)=\int_0^T W\,\mathbb E_\pm\{&
 F[A]F[-B]+a F[-A]F[-C]+b F[B]F[C]\\
 &-F[0](b F[A]+a F[B]+F[C])\}\,dt .
 \end{aligned} \tag{5}
$$
For example $F[A]$ in the loss coefficient collects $v^{17/6}(1-u)=b$. The unit coefficient of $F[C]$ collects $u+v$. Reflection is used in combining these terms. Denote the integrated linear loss multiplier in parentheses by $D(F)$.

Write $Q(F)=\mathcal B(F,F)$ with symmetric bilinear $\mathcal B$. Both (3) and (5) will be useful. In (5) the sum of absolute weights at fixed $t$ is $2(1+a+b)\le4$. We verify $\int W<0.57$ by intervals. Consequently
$$
 \|\mathcal B(F,G)\|_2\le2.28\,\|F\|_\infty\|G\|_2
$$
by translation invariance on the circle. Fourier norms and spatial norms use the same probability normalization throughout.

\newpage

## 5. The certificate and the conclusions

Let $K=60$. The list in **profile.json** gives integers $z_1,\ldots,z_K$. Use
$$
 f(\phi)=1+2\sum_{j=1}^K f_j\cos(j\phi),\quad
 f_j=2^{-85}z_j,\qquad f_{-j}=f_j .
$$
The space for the correction consists of reflection-even real functions of mean zero with norm
$$
 \|h\|_*^2=\sum_{j\ge1}w_j^2|h_j|^2,\qquad
 w_j=1+j/1024 .
$$
This is equivalent to the $H^1$ norm. We first obtain a continuous profile, then improve regularity.

**Theorem 1.** Equation (3) has a solution $F=f+h$ with $\|h\|_*\le 10^{-9}$, unique within this correction ball. It is smooth, strictly positive, of mean one, and satisfies
$$
 F(0)>5,\quad F(\pi)<0.01,\quad
 0.8297<F_1<0.83,\quad
 0.0009<\mathcal P(F)<0.0041 .
$$
The flux bounds use (4), not the dimensional normalization of the original equation.

**Theorem 2.** A continuous real mean-one solution with half-turn symmetry and $\|F-1\|_\infty\le 0.04$ is constant. Without this symmetry the same conclusion holds with $0.001$.

### Map of the proof

Sections 6–11 bound the inverse of the derivative at $f$, with special attention to the two singular angular densities. Section 12 passes from residual to exact solution. Section 13 proves smoothness. Section 14 gives the separate small-contrast exclusion. Sections 15–19 specify the interval computations and independent checks. The proof uses a finite positive matrix test together with a bound for an infinite tail. No assertion that a finite Fourier projection preserves positivity is required.

\newpage

## 6. Linear columns

For integers $m,j$, let $L_{mj}$ be the coefficient multiplying $h_m f_j$ in $(Q'(f)h)_{m+j}$ on the full complex Fourier series. It is real and $L_{mj}=L_{jm}=L_{-m,-j}$ by polarization and reflection. Directly from (5),
$$
 \begin{aligned}
 d_j &=\int W(b\cos jA+a\cos jB+\cos jC)\,dt,\\
 P_j &= e^{-ijB}+a e^{ijC}-b,\\
 S_j &= e^{-ijA}+b e^{ijC}-a,\\
 U_j &= a e^{ijA}+b e^{ijB}-1,\\
 L_{mj} &=-d_j+\Re\int W\left(
 e^{imA}P_j+e^{imB}S_j+e^{imC}U_j\right)dt .
 \end{aligned} \tag{6}
$$
All unmarked $t$ integrals are on $[0,T]$. In particular $|L_{mj}|\le8\int W<4.56$. The loss $D(f)$ has coefficients $d_j f_j$.

In the real even basis, with row $i$ and column $m$ both positive, the derivative is
$$
 J_{im}=f_{i-m}L_{m,i-m}+f_{i+m}L_{m,-i-m},
 \tag{7}
$$
with $f_j=0$ outside its support. Its half-bandwidth is $K$. The mean row is zero by (3). The linearization about the constant in the full space is diagonal with multipliers $\lambda_m=L_{m0}$. An independent formula, putting $p=23/6$, is
$$
 \begin{aligned}
 \lambda_m=\int W\{&
 -(1+u^p+v^p)+(1+u^p-v^p)\cos mA\\
 &+(1-u^p+v^p)\cos mB
 -(1-u^p-v^p)\cos mC\}\,dt .
 \end{aligned}
$$
This also follows by differentiating (3). The first two values are about $0.01499445$ and $-0.00431191$. Their signs concern the stationary angular equation; time evolution of the physical spectrum need not preserve the radial exponent.

\newpage

## 7. Two endpoint expansions

Here and through Section 9 consider a **positive** input frequency $m$. Use $A,B,C$ separately as integration variables in (6); $A,C$ decrease and $B$ increases. The derivative sign checks are in Section 16. The three complex densities are
$$
 J_A=\frac{W P_j}{-A'},\qquad
 J_B=\frac{W S_j}{B'},\qquad
 J_C=\frac{W U_j}{-C'}.
$$
At the soft end,
$$
 W=25/36+O(t^4),\quad B=t^4+O(t^8),\quad
 C=\pi/2-(2/3)t^2+O(t^4).
$$
Here (2) cancels the $t^2$ terms in $Z$. Since $P_j,U_j=O(t^4)$, $J_A,J_C$ vanish at zero. Also
$$
 S_j=2\cos(j\pi/2)+(4j/3)\sin(j\pi/2)t^2+O(t^4).
$$
It follows that $J_B$ has singular terms
$$
 p_j B^{-3/4}+q_j B^{-1/4},\qquad
 p_j=\frac{25}{72}\cos(j\pi/2),\quad q_j=\frac{25}{108}j\sin(j\pi/2).
$$
The remainder is $O(t)$.

At the equal-input end put $C_*=C(T)$, $A_*=B_*=C_*/2$. Symmetry in the frequency fraction $u$ gives $C'(T)=0$, and $c_2=C''(T)/2>0$ (enclosed near 2.299). Writing $\delta=T-t$,
$C-C_*=c_2\delta^2+O(\delta^3)$.
The singular term of $J_C$ is $s_j(C-C_*)^{-1/2}$ with
$$
 s_j=\frac{W(T)((a(T)+b(T))e^{ijA_*}-1)}{2\sqrt{c_2}} .
$$
The three densities after these subtractions are smooth as functions of $t$ up to each end (one-sided). Section 16 verifies the estimates including the subtracted quotients; bounding only an asymptotic leading term would not control any specified finite frequency.

\newpage

## 8. A uniform estimate for large columns

Let $R_A,R_B,R_C$ denote the densities of Section 7 after subtraction. For each $j$ define $V_j$ by adding:

- the three total variations of the remainders and the absolute values of all six endpoint values;
- Twice the sum $|p_j|B_*^{-3/4}+|q_j|B_*^{-1/4}+|s_j|(\pi/2-C_*)^{-1/2}$.

The variation does not depend on the monotone parametrization. Write $\sum_j$ over all signed indices, with $f_0=1$. Our interval checks give
$$
 \begin{aligned}
 \sum_j |f_j|V_j &<33,\\
 \Gamma(3/4)\cos(3\pi/8)\sum_j |f_j q_j| &<0.55,\\
 \sqrt{\pi}\sum_j |f_j s_j| &<1.6 .
 \end{aligned} \tag{8}
$$
The factor two in the last bullet accounts for both the boundary value of the omitted tail and its remaining variation. For $0<\nu<1$, the improper transform on the half-line is $\Gamma(1-\nu)e^{i\pi(1-\nu)/2} m^{\nu-1}$ by exponential regularization. Integration by parts on $[L,\infty)$ gives the two terms just noted. Integration by parts on each finite remainder gives its endpoint and variation costs. Since $p_j,q_j$ are real, taking real parts gives the two cosines. Thus
$$
 L_{mj}=-d_j+\kappa m^{-1/4}\cos(j\pi/2)+E_{mj},\qquad
 \kappa=\tfrac{25}{72}\Gamma(1/4)\cos(\pi/8)<1.17 ,
$$
where for all $m\ge N$,
$$
 \sum_j |f_j|\sup_{m\ge N}|E_{mj}|
 \le 33/N+0.55/N^{3/4}+1.6/\sqrt N . \tag{9}
$$
The suprema are inside the sum: each cost above is a per-index bound. Conjugation gives identical costs at negative $j$.

\newpage

## 9. Positivity on the high block

Work in ordinary $\ell^2$ after conjugation by $\operatorname{diag}(w_m)$. Put $N=1600$. For inputs and outputs supported on $m\ge N$ there is no reflected term in (7). First omit the weights. By (9) the negative derivative has principal part
$$
 D(f)-H P,\quad
 H(\phi)=\frac{f(\phi+\pi/2)+f(\phi-\pi/2)}{2},\quad
 P_{mm}=\kappa m^{-1/4},
$$
where functions stand for multiplication compressed to these frequencies. The rest has norm bounded by (9): each diagonal is a shift times a bounded multiplier. This argument applies to a finite compression as well.

The checks in Section 17 give
$$
 f>0.009,\qquad D(f)-(3/16)H>0.11,\qquad
 \sum_j |j f_j|<10,\quad \sum_j j^2|f_j|<32. \tag{10}
$$
Since $H\ge0$ and $P_{mm}\le 3/16$, replace the symmetric part of $H((3/16)I-P)$ by
$((3/16)I-P)^{1/2} H ((3/16)I-P)^{1/2}$.
The latter is nonnegative. The difference on row $i$, column $m$, is bounded in absolute value by
$$
 |H_{i-m}|\,|P_{ii}-P_{mm}|/2,
$$
by the arithmetic-geometric mean identity for two nonnegative numbers. Its operator norm is below $0.001$ by (10) and the derivative bound $1.17/(4N^{5/4})$.

Reinstating the weights costs at most $4.56\cdot10/(1024+N)$: use $|w_i/w_m-1|=|i-m|/(1024+m)$ and (6). The lower bound for the real part of the conjugated negative derivative is therefore at least
$$
 0.11-0.001-33/N-0.55 N^{-3/4}-1.6 N^{-1/2}
 -45.6/(1024+N)>0.028 .
$$
In particular the slow $m^{-1/4}$ term has been retained as a multiplication operator with known angular shape. An absolute coefficient bound on that term would be too costly here.

\newpage

## 10. Low rows and a finite matrix test

Let $E=-\operatorname{diag}(w)J\operatorname{diag}(w)^{-1}$. We use a real left multiplier $P_0$ equal to the identity except in its first three rows. Replace those rows by the first three rows of the inverse of a numerical midpoint of the leading $32$ by $32$ block of $E$, extended by zeros. The midpoint entries are treated as exact binary numbers and its inverse is enclosed by ball arithmetic. This is merely a choice of test matrix. No inverse of an interval family is assumed.

Write $Y_0=P_0 E$. With $M=1900$, the certificate gives
$$
 \|P_0\|<200,\qquad
 \Re\langle z,Y_0 z\rangle\ge0.029\|z\|^2
 \quad\text{for support in }1,\ldots,M. \tag{11}
$$
For the first inequality the Frobenius norm of the replaced rows is less than 199. For the second, form the real symmetric part of the leading block and subtract $0.030 I$. A floating-point banded Cholesky factor merely supplies numbers for the next test. Interpret the retained entries as exact dyadics, giving a real lower triangular matrix $B_0$. Subtract $B_0 B_0^\top$ using ball operations on each product and sum. If every remaining entry is bounded by $\delta$ and $184\delta<0.001$, (11) follows by the absolute row-sum bound. This works even if the proposed factor is inaccurate.

### Checking the storage pattern

The input matrix has half-bandwidth 60 except that the first three rows now extend through column 92. In the lower triangle of its symmetric part, column $k$ can reach row $\min(M,\max(92,k+60))$. We keep only that part of column $k$ in $B_0$. Subtracting its outer product creates no entry outside the same pattern: the last allowed row is nondecreasing in the column. This proves that checking the stored entries is sufficient. The code has zero-based array indices.

For high support $P_0$ has no effect on the quadratic form. We now have overlapping estimates, not yet a bound on vectors meeting both blocks.

\newpage

## 11. Joining the estimates

Define $\tau_m=0$ through $N$, linear to $\pi/2$ at $M$, constant thereafter. Let $U,V$ be the diagonal matrices with entries $\cos\tau_m,\sin\tau_m$. Apply (11) to $Uz$ and Section 9 to $Vz$. The difference between $Y_0$ and $U Y_0 U+ V Y_0 V$ has entries
$$
 (Y_0)_{im}(1-\cos(\tau_i-\tau_m)).
$$
A nonzero difference requires at least one index above $N$ and both above $N-60$. The corrected rows and reflection term cannot enter. The ratio $w_i/w_m$ is below 1.04 there. Since $1-\cos b\le b^2/2$, summing bounds on the diagonals gives norm at most
$$
 1.04\cdot 4.56\cdot32\,\frac{\pi^2}{8(M-N)^2}<0.0021 .
$$
Thus $\Re\langle z,Y_0z\rangle\ge0.025\|z\|^2$ for all finitely supported vectors and then for all $\ell^2$. The operators are bounded by the finite bandwidth and the entry estimates.

### Invertibility

This inequality gives a closed range and the same inequality for the adjoint gives dense range. Hence $Y_0$ is bijective. So $P_0$ is onto and, differing from the identity only in its finite leading square, also invertible. We get
$$
 \|J^{-1}\|_{*\to *}\le 200/0.025=8000 . \tag{12}
$$
The restriction to reflection-even, mean-zero corrections is essential: the overall scale is fixed and the orientation is fixed. No inverse estimate on a rotation family is meant.

The overlap argument prevents an unverified boundary condition on the Fourier tail. Simply checking the first 1900 modes and a separate tail starting at 1901 would ignore the entries joining the two.
\newpage

## 12. Passing to an exact solution

The residual $Q(f)$ has degree at most $2K$ and mean zero. Its coefficients for $1\le i\le 2K$ are computed as
$$
 \frac12\left({\bf1}_{i\le K}f_i L_{0i}
     +\sum_{m=1}^K J_{im}f_m\right)
$$
by homogeneity. The checker gives $\|Q(f)\|_*<10^{-15}$. In particular it checks **all generated modes** through 120.

### Nonlinearity

For real even mean-zero inputs $\|\widehat h\|_{\ell^1}\le64\|h\|_*$, since $\sum_{j\ge1} w_j^{-2}\le1024$. Also $w_{|i+j|}\le w_{|i|}+w_{|j|}$. For the product of two translates, bound the full weighted sequence norm by convolution, putting the weight on one factor and then on the other. The full weighted norm of a mean-zero even input is $\sqrt2$ times the star norm. After reflection averaging and returning to the positive frequencies this yields
$$
 \|\mathcal B(h,g)\|_*\le 2.28\cdot128\,\|h\|_*\|g\|_*
 <300\,\|h\|_*\|g\|_*
$$
for nonzero inputs. Here we used that the bilinear output has mean zero by polarization of (3).

### Fixed point

Solve for $h$ by the map
$$
 h\ \longmapsto\ -J^{-1}(Q(f)+\mathcal B(h,h)).
$$
On the closed ball of radius $10^{-9}$ its norm is bounded by $8000(10^{-15}+300\cdot10^{-18})<10^{-9}$ and the Lipschitz bound is $8000\cdot600\cdot10^{-9}<1$. This proves existence and uniqueness there. The profile changes by at most $6.4\cdot10^{-8}$ uniformly. Since $5.01<f(0)<5.02$ and $0.009<f(\pi)<0.0095$ by direct summation, (10) and the first-coefficient check give the stated pointwise and directional conclusions.

\newpage

## 13. Smoothness and forward energy transport

For regularity, repeat the preceding argument in the star norm with weights multiplied by $\exp(\sigma j)$, $\sigma=10^{-7}$. The nonlinear bound is unchanged: the exponential part is submultiplicative on the signed indices, so use the convolution proof on exponentially weighted absolute coefficients. The $\ell^1$ estimate then applies to those weighted coefficients.

Under this additional isometry the derivative matrix is multiplied entrywise by $e^{\sigma(i-m)}$. Compared to the old weighted derivative, the change has norm at most
$$
 2\cdot 4.56\cdot1.06\cdot 10\,\sigma e^{60\sigma}<10^{-5}.
$$
Indeed $w_i/w_m\le1+60/1024$, and in either term of (7) the difference $|i-m|$ is at most the absolute coefficient index of $f$. Sum the shifts with (10), treating the reflected contribution as a second family of partial permutations. By (12) and a Neumann series the strengthened inverse bound is below $9000$. The residual increases by at most $e^{120\sigma}$. The same ball argument works and uniqueness in the weaker norm identifies the solutions. Exponential Fourier decay gives smoothness, even real analyticity.

### Sign of the flux

For $f$ let $R_f(\alpha)=1+2\sum_{j=1}^K f_j^2\cos(j\alpha)$. Translation invariance of the angular integral gives
$$
 \mathbb E_\pm \langle I_f\rangle
 =R_f(C)-t^{17} R_f(B)-v^{17/6}R_f(A).
$$
Direct integration by interval enclosure gives $0.001<\mathcal P(f)<0.004$. For the true profile, a product changes by at most
$(2\|f\|_\infty+\|h\|_\infty)\|h\|_\infty$.
Since all $f_j$ are positive, $\|f\|_\infty=f(0)<5.02$. Use $1+u^{17/6}+v^{17/6}\le2$, the half-unit bound on the log weight, and $\int W<0.57$. The flux error is less than $10^{-6}$. This proves the remaining claim of Theorem 1. The orientation could be rotated arbitrarily; it cannot be removed by a change of overall amplitude.

\newpage

## 14. A gap for profiles with no arrow

Write $g=F-1$ and use the full normalized $L^2$ norm. From (6), (9) and the finite tests,
$$
 |\lambda_m|>0.004\ (m\ne0),\qquad
 \lambda_m<-0.23\quad (|m|\ge4\text{ even}).
$$
Indeed $d_0>1$; at $|m|\ge1600$ use just $j=0$ in (9), with $f_0=1$. On the finite block we check the even indices and the first two modes; the separate direct harmonic check in Section 15 treats the remaining odd indices up to 1599. The diagonal equation and Section 4 already exclude $0<\|g\|_\infty\le0.001$.

Now assume half-turn symmetry and $\|g\|_\infty\le0.04$. Only even indices occur. Put $e=|g_2|\le0.04/\sqrt2$ by Parseval, $p=g_2 e^{2i\phi}+\bar g_2 e^{-2i\phi}$ and $z=g-p$, $s=\|z\|_2$. Use
$$
 Q(g)=Q(p)+\mathcal B(g,z)+\mathcal B(p,z).
$$
The only possible nonzero outputs of $Q(p)$ are at $\pm4$, with magnitude at most $0.142e^2$ by $|L_{2,2}|<0.284$. Hence
$$
 (0.23-2.28(0.04+2e))s\le\sqrt2\,0.142e^2,\qquad s\le21e^2.
$$
For the output at 2, the mixed term uses just $g_{-2}z_4 L_{4,-2}$, with $|L_{4,-2}|<0.034$. Directly from (3),
$$
 |Q(z)_2|\le s^2\int W(1+u^{17/6}+v^{17/6})
 |1-u e^{-2iA}-v e^{2iB}|\,dt <0.17s^2
$$
for $s>0$, by Cauchy–Schwarz on each product and the interval bound. Thus for $e>0$,
$$
 0.004\le 0.034s+0.17 s^2/e
 \le 0.034\cdot21 e^2+0.17\cdot441 e^3<0.003 ,
$$
a contradiction. If $e=0$ then $s=0$. No reflection parity of $g$ was used. This proves Theorem 2.

\newpage

## 15. Rigorous angular integration

**geometry.py**, **gauss.py**, **matrix.py**. These use real and complex ball arithmetic from python-flint. For a subinterval of half-length $h$, bound the analytic integrand on the complex disk of radius $3h$ about its midpoint. The test uses the enclosing complex square, requiring the real parts of $1-t^6$ and $Y$ positive, and $|c|,|t^4\sqrt{1-c^2}|<1$. All divisions must produce finite bounds. This keeps the cube root, half powers, square roots and inverse trig functions on analytic branches. The real center gives real angles.

Use first-order complex series in that square to enclose the angle derivatives; for $z=t^4\sqrt{1-c^2}$ use $B'=z'/\sqrt{1-z^2}$ and $C'=-c'/\sqrt{1-c^2}$. If $d$ bounds the three derivatives, then $3hd$ bounds the imaginary parts on the disk by integrating on straight segments. For $|m|+|j|\le M+K$ a common bound for (6), including the weight, is
$$
 H=8\sup|W|\,(1+\sup|a|+\sup|b|)
 e^{3h(M+K)d}.
$$
For real parts continue the **cosines** analytically, not the real-part operation. Each term has a phase of the corresponding frequency budget. The same majorant covers each $d_j$.

Approximate by Taylor through degree $2n-1$. The geometric tail on the real interval is at most $(3/2)H\,3^{-2n}$. Gaussian integration is exact on this polynomial, with positive weights summing to interval length. The error for the integral is therefore at most the length times $3H\,3^{-2n}$. Bisect until this last factor is below $10^{-22}$ with $n=40$; $T<1$. Nodes and weights are enclosed by the Legendre root routine. We obtained 6000 nodes. The signed mode products in (6) are accumulated by real ball matrix multiplication; the widths are checked after adding the integration error.

**linear.py** evaluates the alternative cosine formula in Section 6 directly for odd $m=3,5,\ldots,1599$. It uses $n=26$, frequency budget 1599 and tolerance $10^{-6}$. This independent sum is sufficient for the small-contrast claim without half-turn symmetry.

\newpage

## 16. Remainder variations at the endpoints

**variation.py**. Use $[0,1/32]$ at the left and $[T-1/512,T]$ at the right. For each basic analytic function the series coefficients over a cell mean enclosures of each normalized derivative $g^{(k)}/k!$ over that entire cell. Direct interval series evaluation works; to reduce widths, for $i<12$ use the Taylor series of the normalized derivative about the center with remainder at order $12-i$. In terms of coefficients $g_k$, the term at order $k-i$ is $\binom{k}{i}g_k$; take $g_{12}$ over the whole cell. The local coordinate has unit slope, reversed on the right. Horner evaluation uses a symmetric radius.

### Removing zeros without dividing by an interval containing zero

If $g$ has a zero of order at least $p$ at 0, the normalized derivative of order $i$ of $g(z)/z^p$ on $[0,b]$ lies in the convex hull of the normalized derivatives of order $i+p$ of $g$ there. Taylor's integral remainder gives a positive average: differentiate under the integral with the factor $s^i$ and normalize using the beta integral. This holds for complex rectangular enclosures componentwise.

At the left, replace $-A',B',-C',B$ by their quotients by $t,t^3,t,t^4$, respectively. Their constant coefficients over the cell are strictly positive. For $J_A$ remove the remaining factor $t$ from the numerator by shifting its series indices by one. For $J_B$ form
$$
 \frac{W S_j}{B'/t^3}
 -p_j(B/t^4)^{-3/4}-q_j t^2(B/t^4)^{-1/4}.
$$
The first three powers vanish by Section 7. Coefficients 3 and 4 therefore enclose the value and derivative of the remainder. For $J_C$ remove the factor $t$ before subtracting the nonsingular term at this end.

At the right use $\delta=T-t$. Divide $-C'(t)$ by $\delta$ and $C-C_*$ by $\delta^2$ in the same way. After subtracting $s_j((C-C_*)/\delta^2)^{-1/2}$ from $WU_j/((-C')/\delta)$, the numerator vanishes at zero. Shift by one. This enclosure also covers the finite right endpoint value, without assuming it is zero.

\newpage

## 17. Interior cells and other enclosures

For each endpoint cell we charge its length times the derivative bound and charge the outer endpoint value separately. Between the two cells use 256 subintervals with endpoints given by $3s^2-2s^3$ at $s=i/256$, affinely rescaled. The sign tests for $-A',B',-C'$ use whole cells. At interior half-width $h$, for each of the three remainders the total variation is bounded by
$$
 2h\left(\sum_{k=1}^5 |g_k(\text{center})|h^{k-1}
       +\sup_{\text{cell}} |g_6| h^5\right).
$$
Indeed integrate the absolute-value bound on the Taylor expansion of the **derivative**: the factor $k$ cancels the integral's $1/k$, including in the sixth-order remainder. This method uses $t$, avoiding inversion of three angle maps.

The first five weighted totals reported by the checker (rounded here) are:

| $R_A$ variation | $R_B$ variation | $R_C$ variation | endpoints | single tail cost |
|:--|:--|:--|:--|:--|
| 1.530 | 3.494 | 6.928 | 8.274 | 4.1502 |

The sum with the last entry **doubled** is below 29. The bound 33 in (8) leaves additional margin. The two other totals in (8) are below 0.527 and 1.547. The negative-index costs agree by conjugation.

### Pointwise inequalities and flux

The two inequalities in (10) for functions are checked by sampling the even polynomials at half of a 1024-point periodic grid including both ends of the half-circle. The possible drop between samples is at most $\pi^2\sum_{j>0}j^2|g_j|/1024^2$, by linear interpolation with a second-derivative bound. The lower bounds after this allowance exceed 0.00919 and 0.1209. The moment sums are below 9.14 and 31.01.

For the integral of $W$, the second-harmonic bound in Section 14 and the flux in Section 13, sum whole-cell enclosures on 8192 equal cells in $t$. Write $\log u=6\log t$ off the first cell, using $[0,1/2]$ for the full logarithmic weight on the first cell. All interval decisions precede any rounding for display.
\newpage

## 18. Independent checks and limitations

The search used signed modes $m+j=l$ and the coefficient of $f_m f_j$ from the weak formula (3), before symmetrization:
$$
 \Re\int W\left(e^{i(mA-jB)}-u^{17/6}e^{-ijB}
              -v^{17/6}e^{imA}\right)
 \left(1-u e^{-ilA}-v e^{ilB}\right)dt .
$$
That discretization uses the triangle directly, with a small-end approximation. Both the weak calculation and the strong matrix give the first five linear multipliers, to the digits shown,
$$
 0.01499445,\ -0.00431191,\ -0.13000008,\ -0.28343954,\ -0.31874368 .
$$
A search using coefficients seeded by $0.4^j$ finds a large-amplitude branch. Three Newton corrections on the leading 60 modes with ball midpoints give the dyadic center. The search is not required to succeed in order to check the certificate. The proof always recomputes the residual of the supplied integers, including frequencies beyond the search projection.

### What can go wrong

- A finite search can produce negative profiles, including profiles with an imposed half-turn symmetry. These fail the physical sign condition.
- One cannot use the sign of the first multiplier to claim growth in time for a perturbation of the stationary solution. The radial factors in the evolution equation matter.
- Averaging the collision integral over direction gives a scalar identity. It does not validate the angular dependence in a finite numerical cascade.
- Doubling a directional solution with its opposite by addition introduces cross terms in (5); the stationary equation is quadratic.

**Reproduction.** The accompanying guide lists software and commands. In addition to the positive checks, **reject.py** screens 16 altered inputs with a smaller matrix sufficient for the residual. Bounds on the Fourier tail are analytic with interval constants. Neither propagation of errors in physical time nor a finite-window simulation is part of the certification.
\newpage

## 19. Rotating and adding the directional spectrum

For $s\ge2$ an integer, let
$$
 F^{(s)}(\phi)=\frac1s\sum_{a=0}^{s-1} F(\phi+2\pi a/s)
$$
for the solution of Theorem 1. This is positive and keeps exactly the Fourier indices divisible by $s$. In particular $s=2$ appears to be a natural candidate for the open question.

**Corollary.** No such cyclic average is a nonconstant stationary profile.

For $2\le s\le8$ evaluate $Q(f^{(s)})_s$ by (6)–(7) with the polynomial coefficients at all other indices set to zero except the multiples of $s$. Only the first 60 input columns are needed. **fold.py** encloses every such coefficient strictly below $-0.003$.

| $s$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|:--|--:|--:|--:|--:|--:|--:|--:|
| Coefficient (rounded) | $-.00441$ | $-.03538$ | $-.04681$ | $-.02794$ | $-.01100$ | $-.00501$ | $-.00393$ |

Averaging is a contraction in the uniform norm. By (5) and Section 12, replacing $f$ by the actual solution changes each coefficient by less than
$$
 2.28(2\cdot5.02+6.4\cdot10^{-8})\,6.4\cdot10^{-8}<2\cdot10^{-6}.
$$
These seven profiles therefore fail stationarity.

For $s\ge9$, $2\sum_{j\ge9}|f_j|<0.028$ by the certificate. Hence $\|F^{(s)}-1\|_\infty<0.029$. All its nonconstant modes have $|\lambda_m|>0.12$ by (9), the even checks and **linear.py** (which verifies the stronger odd bound through 1599). For $g=F^{(s)}-1$ the stationary equation would imply
$$
 0.12\|g\|_2\le 2.28\cdot0.029\|g\|_2.
$$
Thus $g=0$ if stationary. This last argument allows a cyclic average to be identically constant; we do not need to decide that possibility.

\newpage

## 20. Literature and attribution

1. E. A. Kochurin and A. O. Korotkevich, [Simulation of non-stationary anisotropic capillary wave turbulence within the framework of the kinetic equation](https://arxiv.org/abs/2610.40090v1) (2026). The abstract gives the factorized spectrum; see the finite-band angular and collision diagnostics in Figs. 3–5. We distinguish directional stationarity from these observations.
2. E. A. Kochurin and A. O. Korotkevich, [Simulation of capillary wave kinetics in a turbulent state](https://arxiv.org/abs/2612.18493v1) (2026). See Eqs. (2)–(4) for the dispersion, three collision terms, vertex and isotropic exponent.
3. A. V. Kats and V. M. Kontorovich, [Symmetry properties of the collision integral and nonisotropic stationary solutions in weak turbulence theory](https://www.jetp.ras.ru/cgi-bin/dn/e_037_01_0080.pdf), Sov. Phys. JETP **37**, 80 (1973), especially Sections 2–3. Their drift construction for decay interactions is linearized and allows a different radial power in the angular correction. The later [nondecay paper](https://www.jetp.ras.ru/cgi-bin/dn/e_038_01_0102.pdf), **38**, 102 (1974), treats scattering.
4. S. Galtier, [Wave turbulence: the case of capillary waves (a review)](https://arxiv.org/abs/2001.10270v1), especially the isotropy assumption before the radial reduction. The present angular analysis retains both signs of the orientation at every triangle.
5. T. T. Nguyen and M.-B. Tran, [On the kinetic equation in Zakharov's wave turbulence theory for capillary waves](https://arxiv.org/abs/1702.03892v2), [journal](https://doi.org/10.1137/17M1125042). Radial evolution is a different problem. For local strong solutions see also J. Wang, [Local existence of strong solutions to the capillary wave kinetic equation](https://arxiv.org/abs/2607.04263v1) (2026).

The question of exact half-turn symmetry with nonconstant angular amplitude and forward flux is proposed here. We found no resolution in the works examined. The computer-assisted theorems in this note are supplied for review, not attributed to those authors.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST): equal proposer shares including guidance and computing resources. Model and software are recorded in the guide.
