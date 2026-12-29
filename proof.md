# How many density jumps can minimize a stellar tide?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

## 1. Results

We study [Physics Commons PC-91256](https://github.com/OpenRSI-Foundation/physics-commons/issues/11235). The fluid is static, isotropic and barotropic, with $d\rho/dp\ge1$ on the smooth pieces and upward density jumps as the pressure increases. We use the full class of the question, with no radial stability condition. Write $\rho_s>0$ for the fluid surface density, and $p_c,\rho_c$ for the central pressure and density.

**Finite-layer theorem.** For every fixed $B>1$, the infimum of the dimensionless quadrupolar tidal deformability $\Lambda$ subject to
$$
                 \frac{\rho_c+p_c}{\rho_s}\le B                 \tag{1}
$$
is attained. Every minimizer is a finite stack of layers of slope one, $\rho=p+\text{constant}$, with a number $j$ of interior jumps satisfying
$$
                  2^j<\frac{\rho_c+p_c}{\rho_s}\le B .
$$
For $1<B\le2$ this gives equality with the minimum on the linear family under the same restriction. More generally one needs at most $\lceil\log_2 B\rceil$ layers including the innermost one.

The separation is local. From each interior jump radius $r_1$ to the next larger jump radius $r_2$, using the surface as the last endpoint, we have
$$
 \frac{r_2}{r_1}>e^{1/2},\qquad
 \frac{(\rho+p)(r_1+)}{(\rho+p)(r_2-)}>2 .                      \tag{2}
$$
Thus only the change within one smooth layer enters the second ratio. Both inequalities also hold for every minimizer of the unrestricted problem if there is one, since such a star minimizes under its own finite bound.

\newpage

### Relation to the open problem

Let $\lambda(B)$ denote the minimum in (1). We have
$$
               \inf_{\rm all}\Lambda=\lim_{B\to\infty}\lambda(B).
$$
This follows by inclusion since each model has finite contrast. The theorem gives exact finite-dimensional optimization at each bounded stage, even when the admissible equations of state have no prescribed bound on their number of pieces. We do not establish that the limit equals the infimum on $\rho=1+p$.

Here are the earlier inputs and the points of contact.

* [Proposal by Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/11235), [fixed proof](https://github.com/DelicateNorman/causal-tidal-floor/blob/498ea2bcfb68d135f4faa314ed2db0da33c70c20/proof.md). We use the variables for the mass-ordering argument, the continuous tidal equation through density jumps and the exterior matching formula.
* [Sun #12137](https://github.com/OpenRSI-Foundation/physics-commons/issues/12137), [fixed proof](https://github.com/DavetheSlayer/physics-commons-solutions/blob/8efbc6f81ac7824ec263e99ceff31cd3cad938dd/pc-91256/proof.md), Sections 2, 3 and 7. We use the certified interior field bound in Section 3. The linear-star adjoint in Section 7 motivates considering arbitrary material variations.
* [Ma #12418](https://github.com/OpenRSI-Foundation/physics-commons/issues/12418), [fixed proof](https://github.com/yuema137/physics-commons-tasks/blob/2b75116746fe404d9c703493b917bb438027661c/results/pc-091256-tidal-barrier/tide.md). This gives a second check on the field bound and equality of the unrestricted infimum with a countable infimum over finite stiff stacks by approximation. Our result controls actual minimizers and gives a layer bound in terms of (1).

Our main step is to use the density offset as a function of radius. Two state equations then have no explicit material dependence. A strict sign in the adjoint equations forces separation of the points where the offset can change. This also excludes continuous variation on the relaxed class used for compactness.

\newpage

## 2. State variables

Use $G=c=1$ and set $t=\log r$, with dots denoting $t$ derivatives. Recall
$$
 \begin{aligned}
 u=m/r,\quad v=4\pi r^2p,\quad w=4\pi r^2\rho,\quad
 D=1-2u,\quad a=(u+v)/D,\quad z=u/D,\\
 \dot u=w-u,\qquad \dot p=-(\rho+p)a,\qquad
 \dot v=2v-(w+v)a .
 \end{aligned}
$$
With the regular central limit $Y=1$, the tidal equation is
$$
 \dot Y=4/D-Y^2+(3+2z-K)Y,\qquad
 K=\frac{(w+3v)(2-a)}{u+v}.
$$
The variables $u,v,Y$ are continuous at jumps, including the limiting fluid values used at the surface $t=T$. Define
$$
 Z=4+4z-Y,\qquad
 Q(u,Y)=\frac{u^5}{D^3 Z}-\int_0^u\frac{s^4\,ds}{(1-2s)^3}.
$$
At the surface $Q=1/(15\Lambda)$. We will maximize $Q$.

Take the offset $c(t)=\rho-p$, using $c$ for a function from here on. It is positive and nonincreasing outwards. Write
$$
 d=\sqrt D,\quad A=\frac{1-u+v}{d}=d(1+a),\quad
 U=d(A-d)^2Y,\quad g=4\pi e^{2t}c(t).
$$
For $r>0$, $d>0$ and $A-d>0$. This change is invertible by
$$
       u=(1-d^2)/2,\quad v=Ad-(1+d^2)/2,\quad
       Y=U/[d(A-d)^2].
$$

\newpage

The state evolves by
$$
 \begin{aligned}
 \dot d&= f=(1-g)/d-A,\\
 \dot A&= F=4A-2d-(A^2+1)/d,\\
 \dot U&= G=\left(AU+4(A-d)^2-U^2/(A-d)^2\right)/d .
 \end{aligned}                                                     \tag{3}
$$
In the first equation use $u-w=1-Ad-g$. In the second use $d\dot A=2v-(u+v)a$. In the third the logarithmic derivative of $d(A-d)^2$ is $-3-2z+K+1+a$, canceling the material term in the tidal equation. Only $f$ depends on the offset. Useful identities are
$$
       F_d=a^2+2a+2z>0,\qquad F_A=2-2a,\qquad
       f_d=w/D-a-z-1 .
$$
Here subscripts are partial derivatives in the new variables, holding time and offset fixed.

### Scaling and relaxed controls

Dividing $\rho,p$ by $\rho_s$ and multiplying $r,m$ by $\sqrt{\rho_s}$ preserves the dimensionless variables. An original model satisfying (1) can therefore be treated with
$$
             0<p_c\le (B-1)/2,\qquad
             1\le c(t)\le B-2p_c .                              \tag{4}
$$
For compactness allow any nonincreasing measurable function in this box, defined on the whole radial half-line $r>0$. Only values up to the first pressure zero matter, and values at individual jumps can be ignored. In particular a limiting control may have surface offset larger than one. This is harmless since its contrast remains at most $B$. A step control with finitely many drops before the surface gives an admissible equation of state by reading its pressure at each drop. Pressure is strictly decreasing at positive radii. The realized law can be extended with slope one above the central pressure.

\newpage

## 3. Existence in the relaxed class

We give details at the two endpoints since limiting sequences can acquire thin layers at either end.

For fixed $p_c>0$ and an offset as in (4), write $c_r=c(\log r)$ and solve
$$
 m(r)=4\pi\int_0^r s^2(p(s)+c_s)\,ds,\qquad
 p'(r)=-(2p+c_r)\frac{m/r^2+4\pi r p}{1-2m/r} .
$$
Here $c_s$ inside the integral denotes the offset at radius $s$. Near zero the integrated pressure equation is a contraction for the continuous pressure on a sufficiently short interval in a fixed bounded neighborhood of $p_c$. Indeed the right side is bounded by $C_B r$, and the difference for two pressures at the same offset is at most $C_B r$ times the running supremum of their difference, by the mass integral. Denominators there are bounded below by $1/2$. Local continuation away from zero uses the ordinary integral equations with bounded measurable coefficients.

On the positive pressure interval,
$$
              v\le w\le3u,\quad a/4\le z\le a,\quad
              a\le A_0:=27/20 .                                 \tag{5}
$$
The first two follow by monotonicity. For the last bound first use monotone step offsets. On any regular prefix Sun's field bound gives $a<1.3401$. We give an independent polynomial replay in the accompanying files, with the slightly weaker cutoff $27/20$. The argument uses only the equations up to the point being bounded, including each earlier drop of offset. For a general offset use step approximations converging almost everywhere, bounded in the same box. On each compact prefix with strictly positive pressure and $D>0$, solutions converge uniformly. This follows near the center by dominated convergence in the contraction and then by the integral equations and Grönwall away from zero. Thus (5) holds and $D\ge(1+2A_0)^{-1}$.

\newpage

Since $\rho\ge1$ and $p\ge0$ we have $-p'(r)\ge 4\pi r/3$ before the first zero. The upper bound $-p'(r)\le C_B r$ follows from (5), bounded density and the mass integral. There is a unique first zero $R$ at finite positive radius, with
$$
                 c_B p_c\le R^2\le C_B p_c .
$$
The lower bound on $D$ prevents a premature horizon. Pressure and mass have continuous limits at $R$ and pressure crosses transversally, using the left limit of $c$ at $T$. For continuity under changes of parameters one may continue slightly through zero with the given bounded offsets. Continuous dependence in the integral equations on any compact regular interval, including on $p_c$ and almost everywhere convergence of offsets in (4), then gives convergence of the first radii. This argument only needs negative pressure on a short continuation of the limiting trajectory.

### The tidal variable at the center

Since the offset has a finite limit as $r\downarrow0$, $w/u\to3$, $a,z\to0$ and $K\to6$. Thus the limiting vector field for $Y$ is $4-Y^2-3Y$. The regular branch with limit one exists and is unique. For detail, $0\le K\le6$, and the field points up at $Y=1$. Start at one at increasingly negative times. For each small $\epsilon>0$ the field points down at $1+\epsilon$ sufficiently far to the left, which traps these solutions there. Boundedness on the rest of the interval follows from the negative quadratic term. Taking subsequences on compact intervals gives the desired limit, and the difference equation has coefficient tending to $-5$ at the free left end, proving uniqueness.

For convergence under varying offsets we cannot assume this initial trapping to be uniform. Instead use
$$
        \dot Z=4w/D^2+KY-(5+6z)Z+Z^2 .
$$
It keeps $Z>0$ from its central limit three. Thus $1\le Y<4+4z$ uniformly.

\newpage

On compact intervals away from zero, local uniform subsequential limits satisfy the limiting equation by dominated convergence. Any such limit lies between one and a common upper bound all the way back to $t=-\infty$. It must tend to one there. Indeed the field is uniformly negative for $Y\ge1+\epsilon$ in this bounded range sufficiently far left, so a value above that level there would force unbounded growth going backwards. This proves convergence to the regular branch, also at varying surface times by the uniform derivative bound near the limiting surface.

### A bound linking density to the tide

For $q=w/u$ we have
$$
                    Z\ge q/2.                                  \tag{6}
$$
First take step controls. Between jumps $\dot q\le q(3-q-a)$ by $\dot w\le2w-(w+v)a$. At a drop of density $q$ decreases. At $Z=q/2$, use $K\ge q(2-a)$ since $w\le3u$. Then
$$
 \frac{\dot Z-\dot q/2}{q}
 \ \ge\ 4+9z+8z^2-\frac72 a-4az+
                             \left(\frac a2-\frac14\right)q .
$$
This is strictly positive. Indeed $z\ge a/4$, $q\le3$ and $9-4a>0$, so the right side is at least $4-5a/4-a^2/2-3/4>0$ for $0\le a\le A_0$. At the center $Z\to3$ and $q\to3$. Comparison proves (6), and passage to step limits gives the same estimate at every continuity point of the control and by one-sided limits at its drops and the surface. In particular $q\ge3/B$ by the mass formula.

\newpage

### Attaining a maximum of the surface quantity

At the surface $Z>0$. Continue into vacuum, setting $w=v=0$. There $\dot u=-u$ and
$$
 \dot Z=-(1/D+Y)Z,\qquad
       \frac{d}{dt}\left(D^3Z/u^5\right)=(D^3 Z/u^5)Z .
$$
These relations follow by substitution. The lower barrier $Y\ge1$ persists in vacuum, so $Z$ is integrable out to infinity. Thus $D^3 Z/u^5$ has a finite positive limit. Also $Q$ is constant in vacuum by differentiation. It equals the reciprocal of this positive limit. This proves positivity for the relaxed class and reconfirms the surface formula.

As $p_c\to0$, $R^2=O_B(p_c)$ and $u(R)=O_B(p_c)$. Equations (5) and (6) give $0<Q=O_B(p_c^5)$. Any maximizing sequence therefore stays away from zero central pressure, since positive trial values exist. The same bounds keep $Q$ bounded above. Pass to a subsequence with $p_c$ convergent, and by Helly selection for bounded monotone functions on compact intervals and a diagonal extraction let the offsets converge almost everywhere on $r>0$. The limit still satisfies (4). The continuity established above gives an actual maximum.

We now prove that the maximizing control on the interior consists of finitely many steps. This will return the maximizer to the original class and prove that the relaxation has not changed the extremal value.

\newpage

## 4. Moving a drop of the offset

Fix any relaxed maximizer. We work with its original $p_c$ and both bounds in (4) fixed. The independent variable remains log radius. Extend the offset constantly with its fluid left limit beyond the surface before doing variations. Define a nonnegative finite measure $\mu$ on $(-\infty,T)$ by the drops of the monotone offset, so $-dc=d\mu$ there. Take right-continuous representatives. We will transfer part of the drop measure between interior locations, leaving the offset unchanged outside a compact interior interval.

### Adjoint at a moving pressure zero

Write $X=(d,A,U)$ and $V=(f,F,G)$ from (3). View $Q$ and surface pressure variable $v$ as smooth functions of $X$ near the surface state. Define a column $\lambda=(l,m_*,n)$ by
$$
 \dot\lambda=-(D_X V)^{\mathsf T}\lambda,\qquad
 \lambda(T)=\nabla Q-\frac{\nabla Q\cdot V}{\nabla v\cdot V}\nabla v .
                                                                    \tag{7}
$$
Use the terminal fluid vector field in this expression. The denominator is $-wa<0$. On every compact interval ending at $T$ this adjoint is absolutely continuous with bounded one-sided derivatives from the corresponding field values.

For a bounded offset change $c+\epsilon h$ supported in a compact interior interval, along feasible $\epsilon$ the first variation of the surface $Q$ is
$$
                -\int_{-\infty}^T \frac{4\pi e^{2t}}{d(t)}l(t) h(t)\,dt.
                                                                    \tag{8}
$$
Indeed start the variation at a fixed time before its support. The initial state is unchanged. In a neighborhood of the remaining compact path the vector field is smooth in state and affine in the offset with uniformly bounded derivatives. The usual integral equation for the state difference, followed by Taylor expansion and Grönwall, gives the linearized solution $\eta$ with zero initial data and forcing $(-4\pi e^{2t}h/d,0,0)$.

\newpage

The shift in terminal time is
$-\epsilon\nabla v\cdot\eta(T)/(\nabla v\cdot V)+o(\epsilon)$ by transversality and uniform linearization through a short continuation. The baseline state is differentiable at $T$ because of the constant extension with the fluid limit. Substituting the shift gives the terminal pairing in (7). Integrating the derivative of $\lambda\cdot\eta$ proves (8).

Two endpoint facts are particularly useful:
$$
                      l(T)=0,\qquad n(t)>0\quad(t\le T).           \tag{9}
$$
Indeed $\lambda(T)$ annihilates $V$ by construction. It also annihilates the vacuum vector at the same state because both $Q$ and $v=0$ are constant along the vacuum trajectory. These two vectors differ only in their first component by a nonzero amount since $w>0$ on the fluid side. This proves $l(T)=0$. Also $v$ is independent of $U$ and
$$
          Q_U=\frac{u^5}{D^3 Z^2 d(A-d)^2}>0 .
$$
Since $\dot n=-G_U n$, the sign persists.

### A common maximum for all drops

Put $k(t)=4\pi e^{2t}/d(t)$ and
$$
                   S(s)=\int_s^T k(t)l(t)\,dt .
$$
When $\mu\ne0$, each point in $\operatorname{supp}\mu$ in the open interior is a global maximum of $S$ among interior times. To check this, take any compactly supported restriction of $\mu$ of positive mass and normalize it to a probability $\xi$. Replace $\mu$ by $\mu+\epsilon(\delta_y-\xi)$ with $y<T$ arbitrary and $\epsilon>0$ small. This remains nonnegative with the same total mass, so the offset stays in its box. Its change is supported in a compact interior interval.

\newpage

The derivative in (8) is $S(y)-\int S\,d\xi$ by integration of the cumulative change. Maximality forces it to be nonpositive. Concentrate $\xi$ in arbitrarily small neighborhoods of any support point and use continuity of $S$. In particular for each interior support point $s$,
$$
                            l(s)=0 .                             \tag{10}
$$
This argument includes continuous, even singular, drop measures. It does not require the total drop to be freely variable.

## 5. Strict forcing in the adjoint

The important sign comes from a second component of the adjoint. Put
$$
             h=m_*+\frac{G_d}{F_d}n,\qquad
             J= F_d^2\left[\frac{d}{dt}\left(\frac{G_d}{F_d}\right)
                        +(F_A-G_U)\frac{G_d}{F_d}-G_A\right] .
$$
Here $h$ is now an adjoint variable. In the derivative use the state equations (3). The first two adjoint equations become
$$
 \begin{aligned}
            \dot l&=-f_d l-F_d h,\\
            \dot h&=l-F_A h+(J/F_d^2)n.
 \end{aligned}                                                    \tag{11}
$$
We prove $J<0$ throughout, also at each one-sided field value. No derivative of the control is present since $G,F$ are independent of $c$.

### Algebraic sign test

Write $W=w/D=qz$, so $0<W\le3z$. Expansion gives
$$
              J=2d^2[-a\,P+(W-3z)M],
$$
where
$$
 M=(a^2+10a+6z)Y^2+2a^2(1+a)Y+
                        4(a^2+2a-2z)(1+2z)>0 .
$$

\newpage

In this identity $P$ is
$$
\begin{aligned}
 P={}&[10a^3+7a^2+16az-10(a+z)]Y^2\\
    &+[2a^3+36a^2 z+16a^2+32(a+z)(1+2z)]Y\\
    &+8a^2 z+4a^2+32az^2+32az+8a+16z^2+8z .
\end{aligned}
$$
One way to verify the expansion is to take $F_d\dot G_d-G_d\dot F_d+F_dG_d(F_A-G_U)-F_d^2G_A$, substitute $A=d(1+a)$, $U=d^3a^2Y$, $f=d(z-W)$ after differentiation, and replace $d^2$ by $1/(1+2z)$.

If $Y\le3+4z$, then
$$
 P\ge (a+z)Y[32(1+2z)-10Y]>0.
$$
If $Y>3+4z$, we have $Z<1$ and hence $q<2$ by (6), so $3z-W>z$. Moreover
$$
          \frac{z(10a+6z)}{a(a+z)}\ge\frac{23}{10}
$$
by $z/a\ge1/4$ and monotonicity of $x(10+6x)/(1+x)$. Thus
$$
 \begin{aligned}
       aP+(3z-W)M
         &\ge a(a+z)Y
                    \left[32(1+2z)-\frac{77}{10}Y\right]>0 ,
 \end{aligned}
$$
using $Y\le4+4z$. This proves the strict sign in both cases.

In particular, in any bounded interior time interval, if $l=h=0$ at a point, both one-sided derivatives of $h$ there are strictly negative. This strict inequality will prevent continuous changes of the optimal material.

\newpage

## 6. Separation of consecutive drops

At each interior support point $s$ we have $l(s)=0$ and $S'=-kl$. The first equation in (11) gives the common one-sided derivative $\dot l(s)=-F_d(s)h(s)$, since the coefficient that may jump multiplies zero. Maximality of $S(s)$ implies $\dot l(s)\ge0$. In fact
$$
                  h(s)<0,\qquad\dot l(s)>0.                      \tag{12}
$$
For if $h(s)=0$, its two one-sided derivatives are strictly negative by Section 5. Thus $h>0$ just before $s$ and $h<0$ just after. Solving the first equation in (11) with integrating factor from $l(s)=0$ gives $l>0$ on both sides near $s$. Then $S$ decreases up to $s$, contradicting its maximum.

Take the first return $\tau$ of $l$ to zero after $s$, which exists by (9) and (12). Every later interior support point and the surface occur at or after $\tau$. On $(s,\tau)$ we have $l>0$. The ratio
$$
                             y=h/l
$$
starts at $-\infty$ and tends to $+\infty$ at $\tau$. Indeed $\dot l(\tau-)\le0$, so $h(\tau)\ge0$. If equality holds, $\dot h(\tau-)<0$ gives $h(t)$ of positive first order in $\tau-t$, while $l(t)=o(\tau-t)$ since its derivative vanishes there.

By (11), $J<0$ and $n>0$, on this interval
$$
 \dot y < 1+(f_d-F_A)y+F_d y^2 .
$$
For $y\ge0$, $f_d-F_A=W+a-z-3\le3a-3$ and $F_d\le a(4+a)$ give
$$
              \dot y\le1+(3a-3)y+a(4+a)y^2 .                   \tag{13}
$$
All integrations below use absolutely continuous functions on compact subintervals, and require no monotonicity of $y$.

\newpage

### Radius ratio

Use (13) from the last zero of $y$ through its divergence. With $A_0=27/20$, $b_0=3A_0-3$, $c_0=A_0(4+A_0)$, integration of the primitive of the reciprocal quadratic gives
$$
 \tau-s\ \ge\ \int_0^\infty \frac{dy}{1+b_0 y+c_0 y^2}
     = \frac{2}{\sqrt\Delta}
       \left(\frac\pi2-\arctan\frac{b_0}{\sqrt\Delta}\right)
     >\frac12,\qquad \Delta=4c_0-b_0^2 .
$$
For the strict numerical comparison use $5.27<\sqrt\Delta<5.28$, $\pi>3.14$ and $\arctan x\le x$ for $x>0$.

### Pressure and density ratio

From the last crossing of $1/3$ onward the term $1-3y$ is nonpositive. Dividing (13) by $a>0$ therefore gives
$$
 \frac{\dot y}{a}\le
      \frac1{A_0}+(3-3/A_0)y+(4+A_0)y^2 .
$$
Use the same integration argument and then $x=1/y$. It follows that
$$
 \int_s^\tau a(t)\,dt\ge
    \int_0^3\frac{dx}{4+A_0+(3-3/A_0)x+x^2/A_0}
                    \ \ge\ \frac{212355}{577576} .
$$
The rational bound uses Jensen's inequality for the reciprocal on $[0,3/2]$ and $[3/2,3]$ separately, averaging the quadratic exactly on each. Twice this bound exceeds $\log 2$, as is seen by retaining terms through degree three in the exponential series.

\newpage

The uniform time separation implies that the interior support is discrete. Every compact interval contains at most finitely many of its points. Each support point is an atom, and if there is any support after $s$, there is a next point. Between $s$ and this next point $s'$ (or $T$ if none) the offset is constant. Since $s'\ge\tau$, the radius bound in (2) follows. On this whole layer
$$
        \frac{d}{dt}\log(\rho+p)=-2a .
$$
Thus the ratio of the two one-sided values in (2) is greater than two. Every outward jump itself further decreases $\rho+p$. Chaining the bounds over any finite list of consecutive drops and their following layers gives $2^j<B$ for a list of length $j$, using $\rho_c+p_c\le B$ and the terminal lower bound one in (4). This rules out infinitely many drops towards the center.

The relaxed maximum therefore comes from an admissible finite stack, and its value is the maximum in the original constrained problem. Every original minimizer rescales to such a relaxed maximum, so the same jump bound applies using the actual contrast of that star by the very same multiplication. For zero jumps the strict inequality follows from $p_c>0$. This proves the theorem.

## 7. Checks and limitations

The accompanying calculations check the state transformation, adjoint residual and field estimates by exact rational operations. The two signed terms in the adjoint are essential. In particular the pressure-zero correction in (7) gives the vanishing terminal first component used to force a return even in the outermost layer.

The theorem does not bound $B$ along an unrestricted minimizing sequence. It also does not show that a stack with a positive number of jumps can beat the linear sequence. The remaining comparison concerns the values of these finite-layer optimizations as the contrast bound grows.

\newpage

## Appendix. Replay of the field bound

For clarity we detail the version of Sun's polynomial test used in (5). Only monotone step offsets are needed before passage to the relaxed limit. Set $x=u/(u+v)$ and $b=(3u-w)/(w+v)$. On each step, directly from Section 2,
$$
 \begin{aligned}
 \dot a &=a[(1+a)(1+2x)/(1+b)+1-2x-2a],\\
 \dot x &=(1+2x)[ax-b(1-x)]/(1+b),\\
 \dot b &=a+(2a-3)b .
 \end{aligned}
$$
At an outward jump $b$ increases, and $a,x$ stay continuous. The center has $a,b\to0$, and $b>0$ at positive radii since the density decreases strictly. Use $e=21/25$ and
$$
 H=5b+\frac1{500}\sum_{i=2}^6 b^i(c_i+d_i x+f_i x^2),
 \qquad
 \begin{pmatrix}
 -5580&2358&466\\9304&-9773&-856\\-10751&16333&1004\\
 7682&-13899&-783\\-2571&5172&99
 \end{pmatrix}
$$
for the coefficient rows of [Sun's Theorem 1](https://github.com/DavetheSlayer/physics-commons-solutions/blob/8efbc6f81ac7824ec263e99ceff31cd3cad938dd/pc-91256/proof.md). These coefficients are taken from that theorem. Define
$$
 \begin{aligned}
 E={}&H_x(1+2x)[Hx-b(1-x)]\\
      &-H[(1+H)(1+2x)+(1-2x-2H)(1+b)] .
 \end{aligned}
$$
In the square brackets $Hx$ means the product. The script **field.py** checks that on $0\le b\le e$, $0\le x\le1$,
$$
                H_b>0,\qquad
             [E+H_b(H+(2H-3)b)(1+b)]/b^2>0
$$
after exact cancellation at zero.

\newpage

At $b=e$ it also checks
$$
 E>0,\qquad H(2H+2x-1)-H_x(1+2x)(1-x)>0,\qquad
                       27/20-H>0.
$$
The script scales to a unit square. A monomial $x^i$ has Bernstein coefficients $\binom{k}{i}/\binom{n}{i}$ indexed by $0\le k\le n$ at degree $n\ge i$, by the binomial formula. Use products in two coordinates, then subdivide at halves by de Casteljau averaging until all coefficients are strictly positive. This suffices by the nonnegative partition of unity. Each of the five checks uses rational arithmetic, with respectively $10,25,1,1,1$ accepted boxes.

For $\delta=H(\min(b,e),x)-a$, on the uncapped part $(1+b)\dot\delta$ at $\delta=0$ is the numerator in the second check. On the capped part use the expression for $E$ with $H,H_x$ frozen at $b=e$. It is affine in the actual $b$, positive at $e$ with positive slope by the endpoint checks. Either one-sided calculation works at the cap.

For the start near the center, consider $\dot\delta$ as a function of $a,b,x$ in the uncapped equations. Its derivative in $a$ at $a=b=0$ is three, uniformly in $x$. Thus near the center $\dot\delta\ge-\delta$ whenever $\delta\le0$, by comparison with its value at $a=H$. The function $e^t\delta$ tends to zero as $t\to-\infty$ and cannot become negative there. The strict contact test excludes a later crossing from above, and jumps cannot decrease $\delta$. This proves the needed prefix bound.
