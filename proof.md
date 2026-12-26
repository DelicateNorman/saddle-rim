# A floating disk on a saddle

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
*Equal contributions. Partial results for a proposed open problem.*

A membrane on a saddle can carry a finite hoop force on a circle of zero width. Allowing a little stretching spreads the force into a rim. There are two places where the usual description by narrow, independent radial strips becomes singular. Does their contribution survive optimization?

## 1. The question

Let $D$ be the open unit disk. Take smooth fields on its closure, displacement $u:D\to\mathbb R^2$ and height $w:D\to\mathbb R$. No boundary values are prescribed. Write
$$
 h=\frac{13x^2-9y^2}{16},\qquad
 E=e(u)+\tfrac12\nabla w\otimes\nabla w,\quad
 e(u)=\tfrac12(\nabla u+\nabla u^T).
$$
For a boundary function $g$ let $P g$ be its bounded harmonic extension outside the disk and write
$$
 B(g)=\frac12\int_{\mathbb R^2\setminus\bar D}|\nabla P g|^2
 =\pi\sum_{j\in\mathbb Z}|j|\,|\widehat g_j|^2
$$
with Fourier coefficients defined by angular averages. We feed boundary traces to $B$. Put
$$
\begin{aligned}
 {\cal F}_\epsilon(u,w)&=\frac12\int_D|\nabla(w-h)|^2+B(w-h)\\
 &\quad+\int_D\left(\frac{|E_+|^2}{2\epsilon^2}-\mathrm{tr}\,E\right),\qquad
 m_\epsilon=\inf_{u,w}{\cal F}_\epsilon(u,w).
\end{aligned} \tag{1}
$$
Here $E_+$ keeps the positive eigenvalues, setting the others to zero; the matrix norm is Frobenius. For $\epsilon>0$ define
$$
 R_\epsilon=m_\epsilon-\frac{27\pi}{128}+\frac{2\pi}{3}\epsilon .
$$

**Open question.** Does $R_\epsilon/\epsilon^{7/4}$ tend to a finite nonzero real number as $\epsilon\downarrow0$? Either sign is allowed. This is a question about the infimum over all fields, not an ansatz for the angular modes.

\newpage

## 2. Model and partial result

Use dimensionless variables of a shallow membrane, zero bending energy, unit liquid tension and tensile modulus $\epsilon^{-2}$. Compression is free, with no penalty on negative principal strains. This is a specified continuum model, with no claim that it is a simultaneous limit of finite bending and finite stretching. Curvatures are scaled: a common small slope factor has been removed. Exterior deformation relative to the bare quadratic saddle is harmonic. Only the *difference* field is continued with bounded values at infinity.

In (1), expanding the square and subtracting the trace cancels $|\nabla w|^2/2$. The remaining interior terms include the work $-\int_{\partial D}u\cdot n$, a bulk pressure term from $\Delta h=1/2$ and a boundary term from the slope of $h$. Equivalently start with the quadratic energy of the disturbance on the whole plane and replace the membrane's area cost by the strain cost minus the projected area change. Equation (1) fixes the additive constant; for instance the pointwise strain term is at least $-\epsilon^2$, so the infimum is finite. Both vertical translation and in-plane infinitesimal rigid motions are immaterial.

Schrecengost et al. [1] derive a cylinder and a line stress on saddles in the inextensible limit. With $H=1/4$ and curvature difference $11/4$ their Eqs. (7)–(10) give cylinder curvature $2$ and hoop force $3/4$. Ripp et al. [2], (B61), give the corresponding geometric energy $\pi(-9/8)^2/6=27\pi/128$. A finite stretched rim for an axisymmetric shell [3] motivates examining finite compliance. The two zeros below are particular to our anisotropic setting.

**Partial theorem.** For all sufficiently small positive $\epsilon$, with a fixed finite $C$,
$$
 -C\epsilon^{3/2}\le R_\epsilon\le C\epsilon^{7/4}. \tag{2}
$$
Thus the first finite-stiffness coefficient is sharp. The smaller upper error is one-sided. In particular (2) cannot exclude a negative remainder larger in magnitude than $\epsilon^{7/4}$.

**Method.** A displacement gives the upper bound. A positive equilibrated stress and a bound for the remaining height force give the lower bound. We will use the same displacement formulas at two different angular regularizations. Constants implicit in estimates are independent of $\epsilon$ and of those regularizations in the ranges indicated.

\newpage

## 3. Cylinder, stress, and the two exceptional points

Set
$$
 W=x^2,\quad u_0=(-2x^3/3,0),\quad A=D^2 W,\quad
 c=1/4,\quad\lambda=1-c.
$$
This pair has $E=0$. With $n=(\cos\theta,\sin\theta)$ and $\tau=\partial_\theta n$ put
$$
 \kappa=\tau^TA\tau=2\sin^2\theta .
$$
It vanishes quadratically at both ends of the horizontal diameter. Write $v=w-W$. Directly from (1) one has
$$
\begin{aligned}
 {\cal F}_\epsilon(u,w)-F_0
 &=\lambda\int_{\partial D}\kappa v-2\lambda\int_D v
   +\tfrac12\int_D|\nabla v|^2+B(v)\\
 &\quad+\int_D\left(\frac{|E_+|^2}{2\epsilon^2}-\mathrm{tr}\,E\right),\qquad
 F_0=27\pi/128 .
\end{aligned} \tag{3}
$$
Indeed $W-h=(3x^2+9y^2)/16$ has Laplacian $2\lambda$, trace with second harmonic $-3\cos(2\theta)/16$ and radial derivative $3/4-3\cos(2\theta)/8$ at the circle. The exterior operator adds twice the second harmonic to this derivative. The two unperturbed Dirichlet costs are $45\pi/256$ and $9\pi/256$.

As a check, impose the hard constraint $E\le0$ instead of the quadratic penalty. The stress measure
$$
 T_0=cI\,dX+\lambda\,\tau\otimes\tau\,d\theta
$$
on the closed disk equilibrates unit traction: pairing it with $e(U)$ gives $\int_{\partial D}U\cdot n$ by integration around the circle. Also $A:T_0=2c\,dX+\lambda\kappa\,d\theta$. For $U=u-u_0+v\nabla W$ one has
$$
 E=e(U)-vA+\tfrac12\nabla v\otimes\nabla v . \tag{4}
$$
Adding $\int E:dT_0\le0$ to the hard energy cancels all first variations by (3)–(4), leaving $F_0+B(v)+\tfrac12\int\nabla v\cdot dT_0\nabla v$. This proves optimality in the smooth hard class. The singular part is unusable in a quadratic stress penalty at finite stiffness.

\newpage

## 4. A radial profile and angular cutoff

Let $Q$ solve
$$
 Q'=-b(Q),\qquad b(q)=\frac{q-c}{\sqrt q},\quad Q(0)=1
$$
on the positive half-line. Set $g=Q-c$ and $f=2(\sqrt Q-\sqrt c)$. Primes on these functions mean differentiation in their scalar argument $z$. We use
$$
\begin{gathered}
 f(0)=1,\qquad f'=-g/Q,\qquad
 J(z)=\int_z^\infty f'(a)^2\,da
 =\frac{2(\sqrt Q-\sqrt c)^2}{\sqrt Q},\\
 f-J/2=b(Q),\quad J(0)=1/2,\quad
 I_*=\int_0^\infty b(Q)^2\,dz=\int_c^1 b(q)\,dq=\tfrac13.
\end{gathered} \tag{5}
$$
These follow by the change of variable $q=Q(z)$. Since $g'=-g/\sqrt Q$, $g$ decays exponentially. Derivatives of any fixed order of $f,g,b(Q)$ are bounded by constants times $g$.

For $\sqrt\epsilon\le\eta\le1$ use polar coordinates and write
$$
 k=\kappa+\eta,\quad t=\epsilon/k,\quad z=(1-r)/t,\quad
 a=\kappa/k .
$$
Here $t$ is a length and $0\le a\le1$. In particular $t\le k$, $t\le\sqrt\epsilon$, $|k'|\le C\sqrt k$ and $|k''|\le C$ with angular primes. For $p>1/2$,
$$
 \int_0^{2\pi} k^{-p}\,d\theta\le C_p\eta^{1/2-p} \tag{6}
$$
by comparison to $\eta+\mathrm{dist}(\theta,\pi\mathbb Z)^2$.

In estimates write $D_*=e^{-\alpha z}$, decreasing the fixed $\alpha>0$ as needed. An angular derivative at fixed $r$ costs at most $C/\sqrt k$ on the profiles and powers of $k$ (in absolute bounds), since $z_\theta=z k'/k$. Polynomial factors in $z$ are absorbed by decreasing $\alpha$. A radial integral from inside to $r$ gains a factor $t$ on such bounds. We work with finitely many derivatives only.

\newpage

## 5. Canceling radial and shear strains

Take a fixed smooth cutoff $\chi_0(r)$ which vanishes up to $1/2$ and equals one from $3/4$ on. Set
$$
 v=-\epsilon a f(z)\chi_0(r),\qquad U=N n+L\tau,
 \qquad u=u_0-v\nabla W+U .
$$
Define $N,L$ by integrating from zero data at $1/2$:
$$
\begin{aligned}
 N_r&=v A_{nn}-v_r^2/2,\\
 L_r-L/r&=2vA_{n\tau}-N_\theta/r-v_r v_\theta/r .
\end{aligned} \tag{7}
$$
The second equation is solved by integrating $(L/r)_r$. Extend by zero inside. These fields are smooth. Formula (4) gives zero radial and shear strains identically. The hoop strain is
$$
 e=E_{\tau\tau}=(N+L_\theta)/r-\kappa v+\tfrac12(v_\theta/r)^2 .
$$
The estimates needed below are
$$
\begin{aligned}
 v_r&=\kappa f'(z)+O(\epsilon^m D_*),\qquad
 |v_\theta|\le C\epsilon k^{-1/2}D_*,\\
 N&=-\tfrac12 t\kappa^2 J(z)+O(\epsilon t D_*),\qquad
 |L|\le C\epsilon t\sqrt k\,D_*,\\
 e&=\epsilon\frac{\kappa^2}{k}\,b(Q)+O(\epsilon^2 k^{-1}D_*).
\end{aligned} \tag{8}
$$
The first error holds for any fixed $m$ since $z\ge1/(4\sqrt\epsilon)$ on the cutoff region (including the region removed). In these and subsequent polar bounds involving $1/r$ we work on $r\ge1/2$.

Indeed $|N|\le C\epsilon k D_*$, using $\epsilon\le k^2$. Differentiating the integral gives $|N_\theta|\le C\epsilon\sqrt k D_*$ and $|N_{\theta\theta}|\le C\epsilon D_*$. Since $|A_{n\tau}|\le C\sqrt k$, (7) gives the stated bound on $L$ and $|L_\theta|\le C\epsilon t D_*$. Replacing $N/r$ by $N$ costs $O(\epsilon kt D_*)$. The two leading terms of $e$ combine by (5); all others are within the last error, including where $\kappa=0$.

\newpage

## 6. Energy of the trial

The trace $v|_{\partial D}=-\epsilon a$ has $B(v)\le C\epsilon^2\int k^{-1}$ by comparing the Fourier multipliers $|j|\le j^2$ and using (6). The volume integral of $v$, the integral of $e$, and the angular gradient energy are together bounded in absolute value by $C\int\epsilon^2/k\,d\theta$. For example on each ray the last costs $O(t\epsilon^2/k)$.

The radial gradient energy per angle is $\tfrac12 t\kappa^2 J(0)$ up to $O(\epsilon^2/k)$; the polar weight correction costs $O(t^2 k^2)$. The strain penalty per angle is
$$
 \frac{t}{2}\frac{\kappa^4}{k^2}I_*+O(\epsilon^2/k).
$$
Indeed the leading strain in (8) is nonnegative, so taking the positive part does not increase its error. After division by $\epsilon$ the leading term is $O(kD_*)$ and the error $O(tD_*)$, and $t\le k$. Squaring and integrating gives the stated error including the weight correction. Extending the leading integrals to infinite $z$ costs exponentially little.

Using (3), the resulting energy minus $F_0$ is
$$
 \epsilon\int_0^{2\pi}\!\!\kappa
 \left[-\lambda a+\tfrac12 aJ(0)+\tfrac12 a^3 I_*\right]\,d\theta
 +O(\epsilon^2/\sqrt\eta).
$$
The bracket is $-I_*+I_*(1-a)^2(1+a/2)$ by (5). Therefore
$$
 \left|{\cal F}_\epsilon(u,W+v)-F_0+\frac{2\pi}3\epsilon\right|
 \le C\left(\epsilon\eta^{3/2}+\epsilon^2/\sqrt\eta\right) . \tag{9}
$$
We used $\int\kappa=2\pi$ and $\kappa(1-a)^2\le\eta^2/k$. Setting $\eta=\sqrt\epsilon$ proves the upper side of (2).

The power $7/4$ comes from balancing the angular cutoff loss against the radial and angular approximation errors. The angular intervals of scale $\epsilon^{1/4}$ about the two zeros have $k$ of order $\sqrt\epsilon$, and the width $t$ there is also of order $\sqrt\epsilon$. This balance alone gives no lower bound on the magnitude of the infimum's remainder.

\newpage

## 7. A comparison with any equilibrated stress

For the lower bound we need no dual attainment theorem. Let a symmetric stress $T\ge c_0 I$ with $c_0>0$ satisfy $\mathrm{div}\,T=0$, $Tn=n$ at the circle. Assume enough regularity for integration by parts. For every symmetric $E$,
$$
 0\le d_T(E)=\frac{|E_+|^2}{2\epsilon^2}-T:E+\frac{\epsilon^2}{2}|T|^2
 \le\frac{|E-\epsilon^2T|^2}{2\epsilon^2}. \tag{10}
$$
The lower bound uses $T:E\le T:E_+$ and the upper uses $|E_+|\le|E|$.

Replacing $|E_+|^2/(2\epsilon^2)$ in (1) by $T:E-\epsilon^2|T|^2/2$ gives a lower functional $G_T(w)$ independent of $u$, since $T-I$ is self-equilibrated with zero traction. Its quadratic increment after subtracting the linearization is
$$
 \tfrac12\int_D T\nabla\xi\cdot\nabla\xi+B(\xi)
$$
for a height change $\xi$. Suppose at a trial height $W+v$,
$$
 |G_T'(W+v)[\xi]|\le d\,\|\nabla\xi\|_{L^2(D)}
$$
for all smooth $\xi$. Completing the square then gives
$$
 0\le{\cal F}_\epsilon(u,W+v)-m_\epsilon
 \le\frac1{2\epsilon^2}\int_D|E-\epsilon^2T|^2+\frac{d^2}{2c_0}. \tag{11}
$$
Thus only two estimates for explicit fields are needed.

For the rest of the proof let $\eta=M\epsilon^{1/3}$ with $M$ a sufficiently large fixed constant and $\epsilon$ small enough that $\eta\le1$. Use the same trial (7) with this $\eta$. Then
$$
 \frac{t}{k^2}=\frac{\epsilon}{k^3}\le M^{-3}.
$$
This extra separation permits a positive stress through the entire transition back to the interior. We do not have it for the cutoff that gave the upper bound.

\newpage

## 8. Spreading the line tension

Write $s=1-r$ here. Choose a smooth cutoff $\chi$ equal to one for arguments up to $1/2$ and zero from 1 on. Use the Airy function
$$
 \phi=-t\,\chi(12s/k)\int_0^z g(l)\,dl,
 \qquad T=cI+\mathrm{cof}\,D^2\phi. \tag{12}
$$
Its support as a potential is in $s\le k/12$, hence $r\ge3/4$. The cofactor is divergence free by commutation of derivatives. At $r=1$, $\phi=0$ and $\phi_r=g(0)=\lambda$. The polar formulas
$$
 T_{nn}=c+\phi_r/r+\phi_{\theta\theta}/r^2,\quad
 T_{n\tau}=-\phi_{r\theta}/r+\phi_\theta/r^2,\quad
 T_{\tau\tau}=c+\phi_{rr}
$$
give $Tn=n$ exactly.

On $r\ge1/2$ we have
$$
\begin{aligned}
 |\partial_\theta^j\phi|&\le C_j t k^{-j/2},\qquad
 |\partial_\theta^j(\phi_r-g)|\le C_j(t/k) k^{-j/2},\\
 |\partial_\theta^j(\phi_{rr}-b(Q)/t)|&\le C_j(t/k^2) k^{-j/2}
 \qquad(0\le j\le3).
\end{aligned} \tag{13}
$$
To see this, without the cutoff the radial derivatives are exactly $g,b(Q)/t$. In the transition, radial derivatives of $\chi$ cost $O(1/k)$ each. Angular derivatives cost $O(1/\sqrt k)$ as before. On $s\ge k/24$, $z\ge k/(24t)$; exponential tails, even after a fixed polynomial in $z$, cost at most $C_N(t/k)^N$ for any fixed $N$. This proves the bounds including beyond the transition.

In particular
$$
 T_{nn}=Q+O(t/k),\quad
 T_{\tau\tau}=c+b(Q)/t+O(t/k^2),\quad
 |T_{n\tau}|\le C\left(\frac{(1+z)g}{\sqrt k}
                         +\frac{t}{k^{3/2}}\right). \tag{14}
$$
For the first bound use $s g\le Ct$. For the mixed term retain $g$ rather than just a fixed slower exponential.

\newpage

## 9. Positivity and constitutive error

Since $Q\ge c$, $b(Q)\ge g$ and $t/k^2\le M^{-3}$, for $M$ large (14) implies
$$
 T_{nn}\ge 3c/4,\quad T_{\tau\tau}\ge 3c/4+b(Q)/t,\qquad
 \frac{|T_{n\tau}|^2}{c/4+b(Q)/t}
 \le C(t/k+t^2/k^3).
$$
Indeed $(1+z)^2g$ is bounded. The right side can be made smaller than $c/4$ uniformly. Thus $T\ge(c/2)I$ by the Schur complement. In the interior $T=cI$. This argument needs a sufficiently large multiplier, not just the power in $\eta$.

For the first error in (11) compare $E/\epsilon$ with $\epsilon T$. Only the hoop component has a leading part. On $r\ge1/2$ its difference is
$$
 (\kappa^2/k-k)b(Q)+O(t D_*+\epsilon)
$$
since $\epsilon/t=k$. The coefficient has absolute value at most $2\eta$. Squaring and integrating, including the bounded normal stress and the mixed component from (14), gives
$$
\begin{aligned}
 \int_D|E/\epsilon-\epsilon T|^2
 &\le C\left(\epsilon^2+
 \int_0^{2\pi}[\eta^2 t+t^3+\epsilon^2/k]\,d\theta\right)\\
 &\le C\left(\epsilon^2+\epsilon\eta^{3/2}
        +\epsilon^3\eta^{-5/2}+\epsilon^2\eta^{-1/2}\right)
 \le C_M\epsilon^{3/2}.
\end{aligned} \tag{15}
$$
In this estimate $|T_{n\tau}|^2\le C/k$ follows already from $t/k^2\le M^{-3}$ and $k\le3$. No sign of the actual hoop strain was assumed.

We still need to check the second error in (11). An estimate of the entire force flux by its pointwise magnitude would lose too much: a tangential component of order $\sqrt k$ in a strip of width $t$ has squared norm of order $\epsilon$. The derivative that it pairs with is angular, so its contribution can be estimated more accurately.

\newpage

## 10. Height residual: radial cancellation

At the cylinder the height derivative of $G_T$ is the linear term of (3) plus $\int_D(T-I)\nabla W\cdot\nabla\xi$. Integrating this last term by parts using $(T-I)n=0$ gives
$$
 G_T'(W)[\xi]=\lambda\int_{\partial D}\kappa\xi-2\int_D\phi_{yy}\xi
 =2\int_D\phi_y\,\partial_y\xi .
$$
Indeed $A:(T-cI)=2\phi_{yy}$ and $\phi_y=\lambda\sin\theta$ on the circle. Consequently
$$
 G_T'(W+v)[\xi]=\int_D Z\cdot\nabla\xi+B'(v)[\xi],\quad
 Z=T\nabla v+2\phi_y e_y. \tag{16}
$$
All the right-hand side annihilates constants. The harmonic extension trace bound gives
$|B'(v)[\xi]|\le C\sqrt{B(v)}\|\nabla\xi\|_2$: the exterior Dirichlet energy equals that of the harmonic disk extension of the same trace, which is at most the energy of $\xi$. By Section 6 the squared norm of this term is $O(\epsilon^2/\sqrt\eta)$.

Let $H_*=\mathbf1_{\{s\le k/12\}}$. From (13) and $\phi_y=\sin\theta\,\phi_r+(\cos\theta/r)\phi_\theta$,
$$
 |\phi_y-\sin\theta\,g|\le C(t/\sqrt k)(H_*+D_*). \tag{17}
$$
Beyond the support use exponential decay from $z\ge k/(12t)$ for the extra factor $t/k$. Here and below these bounds are on the outer half of the disk. On the inner half $Z=0$.

Since $Qv_r=-\kappa g$ up to a superpolynomial tail, the radial component cancels to leading order:
$$
 |Z_n|\le C t(H_*+D_*).
$$
Indeed $(T_{nn}-Q)v_r=O(tD_*)$, $|T_{n\tau}v_\theta/r|\le C\epsilon D_*/k$ and $2\sin^2\theta=\kappa$. Since the support indicator has radial length $O(k)$ and $D_*$ integrates over length $O(t)$, the squared $L^2$ norm of $Z_n$ is at most $C\int t^2\,d\theta$.

\newpage

## 11. Height residual: angular cancellation

In $Z_\tau$ remove the term $2\cos\theta(\phi_y-\sin\theta\,g)$. By (17) its squared $L^2$ norm is at most
$C\int (t^2/k)(k+t)\,d\theta\le C'\int t^2\,d\theta$.
The remainder is
$$
 P=T_{n\tau}v_r+T_{\tau\tau}v_\theta/r+2\cos\theta\sin\theta\,g .
$$
On $r\ge1/2$ we have
$$
 |P|\le C\sqrt k D_*,\qquad |\partial_\theta P|\le C D_* .
$$
Indeed (13) gives $|\partial_\theta T_{n\tau}|\le C/k$ and $|\partial_\theta T_{\tau\tau}|\le C/(t\sqrt k)$. From the trial, $|v_{r\theta}|\le C\sqrt kD_*$ and $|v_{\theta\theta}|\le C\epsilon D_*/k$. These bounds also cover the axes since $k\ge\eta$.

Replace $\xi$ by its zero-mean representative. By integration in $\theta$ on the fixed annulus,
$$
\begin{aligned}
 \left|\int_0^{2\pi}\!\int_{1/2}^1 P\,\partial_\theta\xi\,dr\,d\theta\right|
 &\le C\int_0^{2\pi}t\sup_{1/2\le r\le1}|\xi(r,\theta)|\,d\theta\\
 &\le C\left(\int_0^{2\pi}t^2\,d\theta\right)^{1/2}\|\nabla\xi\|_2 .
\end{aligned}
$$
The radial supremum is controlled in angular $L^2$ by one-dimensional Sobolev embedding along each ray followed by Poincaré on the disk. No angular integration by parts is taken across a variable cutoff boundary.

Hence in (11) we can take
$$
 d^2\le C\left(\int_0^{2\pi} t^2\,d\theta+\epsilon^2/\sqrt\eta\right)
 \le C_M\epsilon^{3/2}.
$$
This, (15), and (9) with $\eta=M\epsilon^{1/3}$ prove the other side of (2). All estimates concern the infimum; existence or regularity of an optimizer was not used.

\newpage

## 12. Checks and remaining gap

In addition to checking the cylinder and the exact profile identities, we integrated the two-dimensional trial using radial Gauss nodes in $z$ and Fourier differentiation in angle at fixed $r$ after accounting for the moving coordinate. The values below use $\eta=\sqrt\epsilon$. The scaled remainder is for the **trial**, not $m_\epsilon$.

$$
\begin{array}{rrrr}
 \epsilon & (F_0-{\cal F}_\epsilon)/\epsilon
 &\text{scaled, coarse}&\text{scaled, fine}\\ \hline
 10^{-4}&2.09200150&2.394&2.394\\
 10^{-6}&2.09432516&2.210&2.212\\
 10^{-8}&2.09439294&1.763&2.163
\end{array}
$$

The first column of estimates uses the fine grid. The last two columns subtract the leading shift and divide by $\epsilon^{7/4}$, using $56\times2048$ and $88\times16384$ nodes. Agreement on the leading coefficient does not mean that the remainder is resolved. Changing the multiplier in $\eta$ changes the scaled trial result. In a separate sampled stress test with the cutoff specified in the guide, multiplier 16 in $\eta=M\epsilon^{1/3}$ even produced **negative** hoop stress in the return to the bulk. The proof uses sufficiently large $M$ and does not infer positivity from sampling.

To prove the proposed limit one could seek a rescaled problem near each exceptional point, including a stress extension compatible with the bulk, and match both bounds through the required order. A nonzero limit for one trial family is insufficient. Conversely, even a one-sided construction with the scaled infimum going to $-\infty$ along a sequence would disprove it. Formula (11) gives a way to control both sides using a displacement and an equilibrated stress without knowing the actual minimizer.

## References

1. Z. S. Schrecengost et al., [Shape of a membrane on a liquid interface with arbitrary curvatures](https://arxiv.org/abs/2409.13042), Phys. Rev. Lett. **134**, 188202 (2025), especially (7)–(10) and Appendix A.4.
2. M. M. Ripp et al., [Curvotaxis of floating sheets and shells](https://arxiv.org/abs/2612.30446), preprint (2026), Appendix B.
3. Y. Timounay et al., [Sculpting liquids with ultrathin shells](https://arxiv.org/abs/2107.09128), Phys. Rev. Lett. **127**, 108002 (2021), especially (5)–(6).
