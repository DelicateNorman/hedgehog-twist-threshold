# How cheap must twist be to beat a radial hedgehog?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST). Equal proposers. Supporting analysis for review, 27 December 2026.

## 1. A lower bound in the large bend limit

Bogdan Rubtsov [R, §8, question 3] asks for the asymptotics of the twist threshold $\kappa(K)$ as the relative bend modulus $K$ tends to infinity. His Theorem 1.1 gives positivity at each finite $K$ and convergence to zero.

**Partial theorem.** In the normalization of §2,
$$
               \liminf_{K\to\infty} K^6\kappa(K)\ge 2^{-30}.
$$
In fact for all sufficiently large $K$ there is a competitor with energy strictly below the hedgehog at relative twist $2^{-30}K^{-6}$. We give no explicit onset value of $K$ and no matching upper bound. The exponent six is a sufficient construction exponent, not a prediction of optimality.

The construction starts from the thin equatorial layer of [R, §3]. We use a closed form for a bend-free planar arc, a smooth rise in thickness before it, and two independently moving widths. The thinner transition controls twist. A different scale for recovery of the radial director pays for bend near a rapid change of slope. In particular estimates with an unspecified dependence on fixed $K$ would not suffice.

Sections 2–10 define an actual three-dimensional field. Sections 11–21 estimate its energy. The rest describes checks, limitations and sources.

\newpage

## 2. Model and sign of the bound

In the open unit ball $B\subset\mathbb R^3$ take the class of $H^1$ maps $u:B\to S^2$ with trace $u(x)=x$. Put $e=x/|x|$ off the origin and write
$$
 \sigma=\operatorname{div}u,\quad \tau=u\cdot\operatorname{curl}u,\quad
 b=(u\cdot\nabla)u=-u\times\operatorname{curl}u.
$$
Use the energy without a factor $1/2$,
$$
 \mathcal E_{\lambda,K}(u)=\int_B
           (\sigma^2+\lambda\tau^2+K|b|^2)\,dx .
$$
Thus the splay coefficient is one. The radial field has $\sigma=2/|x|$, $\tau=b=0$ and energy $16\pi$.

For $K>0$ define $\kappa(K)$ as the infimum of the positive $\lambda$ for which $e$ is a global minimizer. This convention matches [R]. Increasing $\lambda$ cannot hurt the hedgehog. For a single strict competitor at $\lambda_0>0$, continuity in $\lambda$ for that field excludes minimality even on a right neighborhood of $\lambda_0$. Such a competitor therefore gives a **lower** bound on $\kappa$.

The admissible class allows singularities. Our competitor is axisymmetric under simultaneous rotations about one axis, with a nonzero azimuthal component. It need not obey reflection symmetry. This distinction matters when comparing with minimization in more restricted equivariant classes [N].

\newpage

## 3. Excess on an unscaled space

Construct $u$ on $\mathbb R^3$ with $u=e$ outside a bounded set and $u\in H^1_{\rm loc}$. On any ball $B_R$ containing the change in its interior, the energy difference from $e$ is
$$
 X=\int_{\mathbb R^3}\left[
  (\sigma-2/r)^2+K|b|^2+\lambda\tau^2
                   -2|u-e|^2/r^2\right]dx,\qquad r=|x|.
$$
This is the centered version of [R, Lemma 2.3]. Indeed the two splay and distance terms combine to $\sigma^2-4\operatorname{div}(u/r)$. The outer flux of $u/r$ is $4\pi R$. The omitted inner flux is $O(r)$ on a small sphere since $|u|=1$. All integrals are locally finite, and outside the modified set the displayed integrand vanishes.

The map $x\mapsto u(Rx)$ on the unit ball has excess $X/R$. The size of the modified region may thus diverge as $K$ increases: for each fixed $K$ we choose a suitable finite $R$. There is no requirement to fit profiles for every $K$ in one unscaled ball.

Use a small parameter $c>0$ and set
$$
 K=\frac1{16c^2},\qquad \lambda=\frac{c^{12}}{64},
                 \qquad w=c^5 .
$$
We will show $\limsup_{c\downarrow0} X/(4\pi w)\le -59/192$. All generic constants in the estimates below are independent of sufficiently small $c$. All limiting statements are as $c\downarrow0$ unless specified.

\newpage

## 4. Meridional slope and rotation

Write $(\rho,\phi,z)$ for cylindrical coordinates with frame $(e_\rho,e_\phi,e_z)$. Work on $\rho>0$ and put
$$
 \rho_0=\sqrt{1+c^2},\qquad t=\log(\rho/\rho_0),\qquad Z=z/\rho .
$$
Use a slope $S(t,Z)$ and angle $P(t,Z)$, with $S$ odd and $P$ even in $Z$. Define
$$
 f=(1+S^2)^{-1/2},\quad f_0=(1+Z^2)^{-1/2},\quad
 u=f\cos P(e_\rho+S e_z)+\sin P\, e_\phi .
$$
The radial field has $S=Z$, $P=0$. We will specify only $Z\ge0$.

A dot denotes differentiation in $t$, holding $Z$ fixed for a function of both variables. Use
$$
 D=\partial_t-Z\partial_Z,\qquad
 \mathcal L=D+S\partial_Z=\partial_t+(S-Z)\partial_Z.
$$
Physical radial differentiation at fixed $z$ is $\rho^{-1}D$; vertical differentiation is $\rho^{-1}\partial_Z$. The operator $\mathcal L$ follows the meridional slope.

Write $A=\rho\sigma$, $C=\rho\tau$, and $B_1,B_2$ for components of $\rho b$ specified next. Reflection leaves the squared terms invariant. Using $d\rho=\rho\,dt$ and $dz=\rho\,dZ$ at fixed radius, the excess divided by $4\pi w$ has integration measure
$$
                 \rho\,dt\,dZ/w
$$
on the upper half, with density $(A-2f_0)^2+K(B_1^2+B_2^2)+\lambda C^2-2f_0^2|u-e|^2$.

\newpage

## 5. Exact differential identities

Put $a=\cos P$, $b_0=\sin P$ locally on this page, and take the orthonormal tangent directions
$$
 v_1=-b_0 f(e_\rho+S e_z)+a e_\phi,\qquad
 v_2=f(-S e_\rho+e_z).
$$
Then $B_i=\rho b\cdot v_i$, and the formulas we need are
$$
 \begin{aligned}
 A&=f[(1+S_Z)a-b_0\mathcal L P]-S f^3 a\mathcal L S,\\
 B_1&=f(a\mathcal L P+b_0),\\
 B_2&=f^3 a^2\mathcal L S+Sf b_0^2,\\
 C&=-f^{-1}P_Z+ f S\mathcal L P
                        +a b_0(S f-f^3\mathcal L S).
 \end{aligned}
$$
To see this, in cylindrical components write $U=(fa,b_0,Sfa)$. At azimuth zero the scaled gradient has columns
$$
             DU,\qquad(-b_0,fa,0)^T,\qquad U_Z.
$$
This includes the rotation of the basis. The trace gives $A$ using $df/dS=-Sf^3$. Multiplication by $U$ gives $fa\mathcal L U+b_0(-b_0,fa,0)^T$, yielding both bend projections. For twist take the dot product of $U$ with
$$
          (-(b_0)_Z,\ (fa)_Z-D(Sfa),\ Db_0+b_0).
$$
The terms differentiating the angle are $f(SDP-P_Z)$, which gives the first two terms in $C$. The distance term uses $u\cdot e=ff_0 a(1+SZ)$.

In particular a large transverse angle derivative need not enter splay or bend if the transition coordinate is transported by $\mathcal L$.

\newpage

## 6. Longitudinal profiles

Write $Y=c^{-3}$ and $T=\log(\sqrt{1+Y^2}/\rho_0)$. Use profiles $\psi,H$ and $F=H/\rho$, $h=\dot H/H$. The central layer has physical half-thickness $wH$.

**Rise, $t\le0$.** Put $x=t/c^2$. Set
$$
 \begin{aligned}
 H&=(1-c^2)(1-x)e^x+c^2(2e^t-e^{2t}),\\
 \psi&=\arctan(1/c).
 \end{aligned}
$$
The slow positive term regularizes the innermost part. At $t=0$ we have $H=1$, $\dot H=0$.

**Arc, $0\le t\le T$.** Use $y=\sqrt{\rho^2-1}$, which runs from $c$ to $Y$ and satisfies $\dot y=y+1/y$. Set
$$
             H=\frac{(y+c)^2}{4cy},\qquad
             \psi=\arctan(1/y).
$$
Again $H(0)=1$ and $\dot H(0)=0$. This explicitly integrates a choice of the zero planar bend profiles in [R, §3.2]; we choose the entry thickness and angle together rather than prescribing an initial energy.

**Exit, $T\le t\le T+1$.** Put $s=t-T$, $u_1=h(T)-1$. Set
$$
 H=H(T)\exp(s+u_1(s-s^2/2)),\qquad
 \psi=(1-s)\arctan(1/y).
$$
Continue thereafter with $\psi=0$ and $F$ constant. Thus $H>0$ is $C^1$; the angle is continuous and piecewise smooth. We only differentiate piecewise in the estimates.

\newpage

## 7. Three widths

Let $r_*(t)=x(2-|x|)$ for $x$ equal to $t$ clipped to $[-1,1]$. Define
$$
 g(t)=(c^4+r_*(t)^2)^{1/4},\qquad
 g_0(t)=\sqrt{|r_*(t)|}.
$$
This $g$ is positive, $C^1$ and piecewise smooth. It is constant for $|t|\ge1$. On $|t|\le1$ it is comparable, uniformly, to $(c^2+|t|)^{1/2}$. The following are widths in $Z$, not physical $z$:
$$
 D_0=wF,\qquad V=\tfrac12 w c^2 g,\qquad W=D_0+V,\qquad
                            \ell=c g^2 .
$$
Use a core $0\le Z\le D_0$, an angle transition $D_0\le Z\le W$, and a recovery interval $W\le Z\le W+\ell$.

In the core the longitudinal angle gradient can become large, but the planar bend cancels on the arc. This cancellation does not survive throughout an angle interpolation. The factor $g$ reduces the cost of that interpolation without making the reciprocal width nonintegrable in the twist estimate. The recovery interval does not change the angle; its task is to return the meridional slope to $Z$.

Near $t=0$ the three widths have orders $c^5,c^8,c^3$, respectively. In particular one cannot replace either of the outer two widths by a constant fraction of the first and reuse the estimates below.

\newpage

## 8. The director in each region

Within each region use its own coordinate $q\in[0,1]$. Specify the graph $Z(t,q)$, the slope and the angle as follows:
$$
 \begin{array}{c|c|c|c}
      & Z & S & P\\ \hline
 \text{core}& qD_0 & Z+q\dot D_0 & \psi\\
 \text{transition}&D_0+qV&Z+\dot D_0+q\dot V &(1-q)\psi\\
 \text{recovery}& W+q\ell & Z+(1-q)\dot W &0
 \end{array}
$$
For $Z\ge W+\ell$ take $S=Z$, $P=0$, giving $e$. All values match between the rows, including at $t=0,T,T+1$ since the widths are $C^1$. The description agrees with the odd and even extension of §4 at the midplane.

In the first two rows $S-Z=\partial_t Z(t,q)$ at fixed $q$. Consequently $\mathcal L q=0$ and $\mathcal L$ is simply differentiation at fixed $q$ there. In particular
$$
 \begin{aligned}
 &\mathcal L S=q(\dot D_0+\ddot D_0) &&\text{in the core},\\
 &\mathcal L S=\dot D_0+\ddot D_0+q(\dot V+\ddot V)
                                      &&\text{in the transition}.
 \end{aligned}
$$
The corresponding $\mathcal L P$ values are $\dot\psi$ and $(1-q)\dot\psi$. Hence no reciprocal $V$ enters these four expressions. It will enter $P_Z=-\psi/V$ in the transition. Also $S_Z=h$ in the core and $S_Z=1+\dot g/g$ in the transition.

\newpage

## 9. Recovery and admissibility

In the third row $q=(Z-W)/\ell$. Unlike the first two rows, this coordinate is not transported. Direct differentiation gives
$$
 \begin{aligned}
 S_Z&=1-\dot W/\ell,\qquad
 \mathcal L q=-q(\dot W+\dot\ell)/\ell,\\
 \mathcal L S&=(1-q)(\dot W+\ddot W)
                  +q\dot W(\dot W+\dot\ell)/\ell.
 \end{aligned}
$$
These identities include both moving endpoints.

For fixed sufficiently small $c$, all widths are bounded above and bounded away from zero on $-\infty<t\le T+1$. In particular $F$ tends to $2c^2/\rho_0>0$ at the negative end. The profiles and slopes used in the table have bounded piecewise first derivatives for this fixed $c$; this follows directly from §6, including after division by $\rho$ at the negative end. At $t\ge T+1$ all widths are constant and $u=e$.

Thus the changed region has bounded $\rho$ and bounded $|Z|$ and lies in a finite ball. Away from the origin the field is locally Lipschitz: across each graph the two Lipschitz formulas have equal trace, and near a nonzero point on the axis the field is radial. On the changed region $|\nabla u|\le C(c)/\rho$, so its squared integral at the origin is finite by the cylindrical volume element and $|z|\le C(c)\rho$. The unchanged radial part also has finite local energy. A cutoff about the origin, or removal of a small sphere in the weak derivative formula, proves $H^1_{\rm loc}$ membership. Null interfaces introduce no jumps of the director.

\newpage

## 10. Uniform profile bounds

Use $E(t)=\exp(-\max(t,0))$. The symbol $\lesssim$ hides absolute constants. Almost everywhere,
$$
 \begin{aligned}
 &F\lesssim c^{-1},\quad |h|\lesssim c^{-2},
       \quad |\psi|\lesssim E,\quad |\dot\psi|\lesssim E/g,\\
 &|\dot F|\lesssim E/(cg),\qquad |\ddot F|\lesssim E/(cg^3),\\
 &|\dot g|\lesssim {\bf1}_{|t|<1}/g,\qquad
   |\ddot g|\lesssim {\bf1}_{|t|<1}/g^3 .
 \end{aligned}
$$
The last line follows by differentiation. For $t\le0$, $h$ is a weighted average of logarithmic derivatives between zero and $c^{-2}$. In $F$, the fast term is proportional to $(1+v)e^{-(1-c^2)v}$ with $v=-t/c^2$. Its derivatives of orders $j=1,2$ are bounded by $C c^{-2j}(1+v)e^{-v/2}$. Use $g\lesssim c\sqrt{1+v}$.

On $0\le t\le1$, $y\asymp g$, $\dot y=O(1/y)$ and $\ddot y=O(1/y^3)$. Apply these to $H=(y+2c+c^2/y)/(4c)$; in particular $h=(1+y^2)(y-c)/(y^2(y+c))$. On $1\le t\le T$, use $y/\rho=\sqrt{1-\rho^{-2}}$ in $F$, and $\dot\psi=-1/y$. On the exit, $u_1=O(c/Y+Y^{-2})$ and $1/Y\asymp E$, giving the same bounds.

We will integrate with $\rho\,dt$. For $p=1$ or $p>2$,
$$
 \int_{\mathbb R}\rho E^2g^{-p}\,dt\lesssim_p
          \begin{cases}1 & p=1,\\ c^{2-p}&p>2.\end{cases}
$$
Only $|t|<1$ needs checking; integrate $(c^2+|t|)^{-p/2}$.

\newpage

## 11. The planar functional

Separate out the idealized core. Following [R, §3], define
$$
 \begin{aligned}
 A_*&=(1+h)\cos\psi-\dot\psi\sin\psi,\\
 B_*&=\dot\psi\cos\psi+\sin\psi,\\
 J&=\int H\left[(A_*-2)^2+KB_*^2-4(1-\cos\psi)\right]dt .
 \end{aligned}
$$
Here and below the active interval of integration is $-\infty<t<T+1$, unless another interval is specified. All these contributions vanish beyond it. The weight is $H$ because $\rho D_0/w=H$.

For the integral $J(t)$ stopped at $t$, use the exact flux formula
$$
 J(t)=\int_{-\infty}^t H(A_*^2+KB_*^2)\,dt'
                     -4H(t)\cos\psi(t).
$$
Indeed $(H\cos\psi)^{\cdot}=H(A_*-\cos\psi)$ and $H\to0$ at the lower endpoint. The nonnegative integral and the flux can both become large: discarding either before cancellation would give no useful bound.

Let $P_0$ denote the nonnegative integral through the rise, stopping at $t=0$ without the flux. On the arc,
$$
 A_*=\frac{2\rho}{y+c},\qquad B_*=0,\qquad
                  H A_*^2\,dt=dy/c ,
$$
using $\cos\psi=y/\rho$, $\sin\psi=1/\rho$ and §10. Thus
$$
 J(T)=P_0+\frac{Y-c}{c}-\frac{(Y+c)^2}{c\sqrt{1+Y^2}}
              =P_0-3+o(1).
$$
The error is $O(1/(cY)+c/Y)$ since $Y=c^{-3}$.

\newpage

## 12. What the rise costs

Throughout $t<0$, $\cos^2\psi=c^2/(1+c^2)$ and $\dot\psi=0$. Define $M=\int_{-\infty}^0H\,dt$ and $I=\int_{-\infty}^0\dot H^2/H\,dt$. Direct integration gives
$$
 M=c^2(7/2-2c^2),\qquad
 P_0=\frac{c^2}{1+c^2}(M+2+I)+\frac{M}{16c^2(1+c^2)}.
$$
Here $2$ comes from the integral of $2\dot H$. Split $H$ into the two positive terms of §6. Cauchy–Schwarz shows $I$ is at most the sum of the separate costs. The slow term contributes at most $3c^2/2$ since its logarithmic derivative is at most one. The fast term contributes
$$
 \frac{1-c^2}{c^2}J_0,\qquad
 J_0=\int_0^\infty\frac{v^2 e^{-v}}{1+v}\,dv\le1,
$$
where $v=-t/c^2$. Conversely in $c^2 I$ after this substitution the nonnegative integrand tends pointwise to $v^2e^{-v}/(1+v)$. Fatou's lemma gives the reverse limit bound.

Consequently $P_0\to J_0+7/32$. The nonvanishing thickness floor relative to $\rho$ at $t=-\infty$ costs part of the term $7/32$; it has not been dropped as negligible.

\newpage

## 13. Exiting the arc

Uniformly for $s=t-T\in[0,1]$,
$$
 \begin{aligned}
 &y/Y\longrightarrow e^s,\qquad c^4 H\longrightarrow e^s/4,\\
 &Y\psi\longrightarrow (1-s)e^{-s},\qquad
           Y\dot\psi\longrightarrow -(2-s)e^{-s}.
 \end{aligned}
$$
These follow from §6 and $u_1=O(c^4)$. In particular $YB_*\to-e^{-s}$, and $A_*-2=O(c^4+Y^{-2})$. The integral of $H(A_*-2)^2$ is $O(c^4)$; that of $H(1-\cos\psi)$ is $O(c^2)$. The bend integral has the limit
$$
       \int_T^{T+1} HK B_*^2\,dt\longrightarrow
                  \frac{1-e^{-1}}{64}.
$$
It follows that
$$
          J\longrightarrow J_0+\frac7{32}-3+\frac{1-e^{-1}}{64}.
$$
For use in controlling errors, we record
$$
 \int H\,dt=O(c^{-4}),\qquad
 \int H[(A_*-2)^2+KB_*^2]\,dt=O(c^{-1}).
$$
For the first, use $H\lesssim\rho/c$ and the terminal radius $O(c^{-3})$. For the second, add back the negative term in $J$; by §10 its absolute integral is bounded by a constant times $\int \rho E^2\,dt/c=O(c^{-1})$.

This cancellation is why we estimate errors against $A_*-2$, and not just the uncentered splay.

\newpage

## 14. The true core has the same limit

Throughout the core and transition, §§8–10 give
$$
 |Z|\lesssim c^4,\quad |S|\lesssim c^3,\quad
                |\mathcal L S|\lesssim c^4 E/g^3\lesssim c .
$$
In the core, $S_Z=h$, $\mathcal L P=\dot\psi$, so §5 implies
$$
 |A-2f_0-(A_*-2)|\lesssim c^4 .
$$
Indeed $|1-f|=O(c^6)$ multiplies $O(c^{-2})$, and $|S\mathcal L S|=O(c^4)$. The perturbation has squared norm $O(c^4)$ for weight $H$. By Cauchy–Schwarz and §13 the integrated change of squared splay is $o(1)$. The distance term differs from $-4(1-\cos\psi)$ by $O(c^6)$ pointwise, hence by $O(c^2)$ after integration.

For $B_1=f B_*$ the change in weighted bend energy is $O(c^6/c)$. For $B_2$ use
$$
 |B_2|\lesssim c^4 E/g^3+c^3 E^2,\quad
 K\int H B_2^2\,dt\lesssim c^5\int\rho E^2 g^{-6}dt
                                      +c^3\int\rho E^4dt=O(c).
$$
These estimates are uniform in $q$. Twist in the core contributes $o(1)$ since $P_Z=0$ and $|C|\lesssim c^3/g+c=O(c)$, with $\lambda=c^{12}/64$.

Integrating $0\le q\le1$ completes the comparison: the full normalized contribution from this region is $J+o(1)$.

\newpage

## 15. The angle transition: regular terms

Write $p=1-q$, so $P=p\psi$ and $\mathcal L P=p\dot\psi$. The weight in this row is
$$
                    \rho V/w=\tfrac12 c^2\rho g .
$$
For the centered splay,
$$
                |A-2f_0|\lesssim E/g^2 .
$$
To verify this, $S_Z=1+\dot g/g$, where $|\dot g/g|\lesssim {\bf1}_{|t|<1}/g^2$. Also $|1-\cos P|\lesssim E^2$, $|\mathcal L P|\lesssim E/g$, and $|S-Z|\lesssim c^4 E/g$ by §10. Thus $|f-f_0|\lesssim c^4 E/g$, while $|S\mathcal L S|\lesssim c^7 E/g^3$. Together these give the stated estimate even at large positive $t$.

Consequently the integrated squared splay term is $O(c^2\int \rho E^2g^{-3}dt)=O(c)$. The distance term is $O(c^2)$ in absolute integral since $|u-e|\lesssim E$ throughout.

For the second bend component use the pointwise bound of §14 again. After multiplication by $K$ and the transition weight, the integral is bounded up to a constant by
$$
      c^8\int\rho E^2g^{-5}dt+c^6\int\rho g E^4dt=o(1).
$$
The first component and the twist do survive. We retain their limiting integrals separately since their dependence on the angle cutoff is different.

\newpage

## 16. The first component of bend

For $t\ne0$ let
$$
 \Psi(t)=
 \begin{cases}
    \pi/2,&t<0,\\
    \arcsin(e^{-t}),&t>0 .
 \end{cases}
$$
At fixed $t\ne0$, $\psi\to\Psi$, $\dot\psi\to\dot\Psi$. Since $f\to1$ and $Kc^2/2=1/32$, the normalized first bend component tends to
$$
 M_b=\frac1{32}\int_{\mathbb R}e^t g_0(t)
 \int_0^1[\sin(p\Psi)+p\dot\Psi\cos(p\Psi)]^2\,dp\,dt .
$$
Extend by zero outside the active interval. The integrand before passage to the limit is bounded by a constant times $e^t E^2(1+1/g_0)$, integrable since $g_0\ge\sqrt{|t|}$ on $|t|\le1$ and equals one elsewhere. This proves convergence by domination.

For a simple upper bound, $\Psi(t)\le(\pi/2)E(t)$ by the chord bound for arcsine. Thus $\int e^t g_0\Psi^2\,dt\le\pi^2/2<5$. Also
$$
 \int e^t g_0\dot\Psi^2\,dt=
       \int_0^\infty \frac{g_0(t)}{e^t-e^{-t}}\,dt
       \le \sqrt2+\frac{e^{-1}}{1-e^{-2}}<2.
$$
Use $g_0\le\sqrt{2t}$ and $e^t-e^{-t}\ge2t$ up to one, then the exponential tail. Squaring the two summands with a factor two gives $M_b\le14/32$.

\newpage

## 17. The surviving twist

The transition carries a large transverse derivative. By §§5 and 8,
$$
               C=f^{-1}\psi/V+\mathcal R,\qquad
               |\mathcal R|\lesssim c E .
$$
For the remainder use $|S\mathcal L P|\lesssim c^3 E/g$, $|S|\lesssim c^3$ and $|\mathcal L S|\lesssim c^4 E/g^3$, recalling that $\sin P=O(E)$ and $g\ge c$.

For the principal part the multiplier simplifies exactly:
$$
                      \frac{\lambda}{w V}=\frac1{32g}.
$$
Thus the normalized twist contribution tends to
$$
                 M_t=\frac1{32}\int_{\mathbb R}
                               e^t\Psi(t)^2/g_0(t)\,dt .
$$
Indeed the squared principal part, with the energy weight, is bounded by a constant times $e^t E^2/g_0$. The weighted integral of $\mathcal R^2$ tends to zero directly since $\int \rho g E^2 dt$ stays bounded. Cauchy–Schwarz handles their cross term.

For an upper bound, $e^t\Psi^2\le(\pi^2/4)e^{-|t|}$. The integral of $e^{-|t|}/g_0$ is at most $4+2/e<6$, using $g_0\ge\sqrt{|t|}$ on $[-1,1]$. Therefore $M_t\le15/32$.

The limiting integrals in §§16–17 are finite for complementary reasons: near $t=0$ the bend estimate uses the smallness of $g_0$ and the twist estimate uses the integrability of $1/g_0$.

\newpage

## 18. Localizing the recovery cost

In the recovery interval $P=0$. Hence $B_1=C=0$,
$$
 B_2=f^3\mathcal L S,\qquad A-2f_0=
   2(f-f_0)-f\dot W/\ell-S f^3\mathcal L S .
$$
Unlike the transition, its main cost comes from $|t|=O(c^2)$. First we bound the tails rigorously.

Here $|Z|+|S|\lesssim c$ and, by §10,
$$
 |\dot W|\lesssim c^4 E/g,\quad
 |\ddot W|\lesssim c^4 E/g^3,\quad |\dot\ell|\lesssim c .
$$
Using $\ell=cg^2$ in §9, and $|\dot W|\lesssim c^3$, yields $|\mathcal L S|\lesssim c^4 E/g^3$. The distance $|u-e|$ is at most $|S-Z|\le|\dot W|$ by the slope parametrization. Thus
$$
 |A-2f_0|+\sqrt K|B_2|+|u-e|\lesssim c^3 E/g^3 .
$$
After weighting by $\rho\ell/w$, the absolute energy density with respect to $dt\,dq$ is at most a constant times
$$
                          c^2 \rho E^2/g^4 .
$$
For $|t|>1$ this integrates to $O(c^2)$. For $|t|\le1$ put $t=c^2 x$. The density with respect to $dx\,dq$, extended by zero, is bounded by $C_1(1+|x|)^{-2}$. This integrable majorant allows us to use the following fixed-$x$ expansions under the integral, without a claim of uniform approximation over the full layer.

\newpage

## 19. The inner scale of recovery

Let $L(x)=\sqrt{1+4x^2}$ and define
$$
 U(x)=
 \begin{cases}
 (1-x)e^x,&x\le0,\\
 (y_*+1)^2/(4y_*),\quad y_*=\sqrt{1+2x},&x>0 .
 \end{cases}
$$
Primes in §§19–20 denote $x$ derivatives. At $t=c^2x$,
$$
 \frac{W}{c^5}\to U,\qquad \frac{\ell}{c^3}\to L
$$
with two derivatives on compact subintervals of either half-line. For $x>0$, $y/c\to y_*$ follows by expanding $(1+c^2)e^{2c^2x}$; for $x<0$ the fast term is exact. Also $\rho\to1$, $V/c^5=c^2g/2$, and $r_*(c^2x)/c^2\to 2x$. These same smooth expressions justify differentiation away from zero.

In particular $\dot W/c^3\to U'$, $\ddot W/c\to U''$ and $\dot\ell/c\to L'$. Thus
$$
 A-2f_0\to-U'/L,\quad
 \mathcal L S/c\to(1-q)U''+q U'L'/L .
$$
In the second formula $\dot W^2/(\ell c)=O(c^2)$ at fixed $x$, so no extra squared slope survives. The distance term tends to zero. With $\rho\ell c^2/w\to L$, the limiting cost is
$$
 M_r=\int_{\mathbb R}\left[
 \frac{U'^2}{L}+\frac L{16}
       \int_0^1\left((1-q)U''+q\,U'L'/L\right)^2dq\right]dx .
$$

\newpage

## 20. Bounding the recovery integral

We give coarse rational bounds. On $x<0$ write $v=-x$. There $U'=v e^{-v}$, $|U''|\le(1+v)e^{-v}$ and $1\le L\le1+2v$. Thus
$$
 \int_{-\infty}^0 U'^2/L\,dx\le1/4,\qquad
 \int_{-\infty}^0 L U''^2\,dx\le
 \int_0^\infty(1+2v)(1+v)^2e^{-2v}dv=7/2 .
$$
On $x>0$ use $y=y_*$ from §19, so $dx=y\,dy$. Then
$$
 U'=\frac{1-y^{-2}}{4y},\quad
 U''=\frac{3y^{-5}-y^{-3}}4,\qquad
             y^2/\sqrt2\le L\le y^2 .
$$
In particular $|U''|\le1/(2y^3)$ for $y\ge1$. The two integrals on the positive half are at most $\sqrt2/32$ and $1/8$ respectively by integration of $y^{-3}$.

Consequently $\int U'^2/L<1/3$ and $\int L U''^2<4$. By convexity the $q$ integral in §19 is at most the average of the endpoint squares. Using the loose bound $|L'|\le3$ (in fact at most two) gives
$$
                 M_r\le \frac13+\frac{4+9/3}{32}.
$$
In particular we did not need to infer the recovery cost by subtracting two numerically large absolute energies.

\newpage

## 21. Combining the estimates

The regions of §8 are disjoint up to null interfaces. The core gives §13, the transition gives §§16–17, and recovery gives §19. Thus
$$
 \lim_{c\downarrow0}\frac{X}{4\pi w}
  =J_0+\frac7{32}-3+\frac{1-e^{-1}}{64}+M_b+M_t+M_r .
$$
Everything on the right has been estimated analytically. With $J_0\le1$,
$$
 \begin{aligned}
 \limsup_{c\downarrow0}\frac{X}{4\pi w}
 &\le 1+\frac7{32}-3+\frac1{64}+\frac{14}{32}\\
 &\qquad+\frac{15}{32}+\frac13+\frac7{32}\\
 &=-\frac{59}{192}<0.
 \end{aligned}
$$
This proves strict improvement for every sufficiently small positive $c$, without passing to a subsequence. Use §3 to compress to the unit ball. Since
$$
 K=(16c^2)^{-1},\qquad
        \lambda=c^{12}/64=2^{-30}K^{-6},
$$
§2 gives $\kappa(K)>2^{-30}K^{-6}$ for all sufficiently large $K$, proving the stated lower limit bound.

The scaling is worth recording. The core gain before compression has order $w$. A recovery interval with width $\ell$ localizes a second derivative cost near the rapid rise. The angular transition instead pays a twist cost of order $\lambda/(w c^2)$. Matching this against $w=c^5$ leads to the twelfth power of $c$. This is a balance in the chosen family only; a different class of fields could improve the power.

\newpage

## 22. Computational checks

The argument does not use floating point inequalities. We include the following independent ways to check parts of it.

**identities.py** takes the Cartesian derivative at a point on the positive first cylindrical ray, including the azimuthal derivative of the frame. It checks the divergence, curl contraction, bend projections and the cross product identity. It also differentiates the two moving coordinates, checks the exact arc and takes its terminal flux limit.

**limits.py** checks the rational margin and the conversion of powers. Its optional probe integrates the limiting expressions with the transverse square integrated analytically. **direct.py** instead integrates across the transition and recovery without the analytic square integration. Representative numerical contributions to $X/(4\pi w)$ are

| term | approximate limit |
|:--|--:|
| core including rise and exit | $-2.175026$ |
| transition bend | $0.013499$ |
| transition twist | $0.182187$ |
| recovery | $0.125401$ |
| total | $-1.853940$ |

The transition probes truncate the tails in $t$; the displayed values are diagnostics, not certified decimals. The estimates of §§16–20 use no numerical integrations.

One useful check is to separate the two terms in the moving endpoint speed $\dot W+\dot\ell$. The limit takes $\dot\ell$ at order $c$ whereas $\dot W$ has order $c^3$. Retaining both at the same order changes the last positive contribution in the table. The independent finite calculation in §23 detects this discrepancy.

\newpage

## 23. Finite bend diagnostics

**finite.py** integrates the actual field at finite $K$, using $q$ for quadrature. It differentiates the director components by the chain rule at fixed physical coordinates and forms the square of the directional derivative directly. In particular it does not replace any layer by its limit. It uses two Gauss orders, splits near $t=0$ and neglects the negative tail below $t=-42$.

| $K$ | recovery | total |
|---:|---:|---:|
| 4 | 0.110994 | $-1.882656$ |
| 16 | 0.121512 | $-1.859837$ |
| 64 | 0.124379 | $-1.853601$ |
| 256 | 0.125135 | $-1.852678$ |
| 1024 | 0.125332 | $-1.852969$ |
| 4096 | 0.125383 | $-1.853352$ |

These are sample outputs at order 32, to illustrate scales, not error bounds. Cancellations and resolution matter, especially when the angle transition is narrow. No threshold at any of these particular moduli is deduced from this table.

**Scope of the open question.** A field that beats the radial solution gives a lower bound only. For example, writing $D,T,B_*$ here for integrated squared splay, twist and bend, a candidate with $T>0$ gives
$$
                  \kappa(K)\ge\frac{16\pi-D-K B_*}{T}.
$$
A corresponding upper bound must deal with every admissible field, including changes in the number and positions of defects. Neither axisymmetry nor a single point singularity is imposed in the question.

\newpage

## 24. Attribution and sources

**[R]** Bogdan Rubtsov, *Minimality and stability of the radial hedgehog for the Oseen–Frank energy with unequal elastic constants*, [Zenodo 25564308](https://doi.org/10.5281/zenodo.25564308), 23 December 2026. The question is §8, item 3 on printed p. 32. We use (1.1), Theorem 1.1, Lemma 2.3 and the construction idea in §3. In particular the equatorial layer mechanism and the flux reduction are due to [R]. The uniform power bound in this note is offered for review.

**[BL]** Pierre Bousquet and Xavier Lamy, *On the minimality of the radial singularity in nematic liquid crystals*, [arXiv:2609.36972v1](https://arxiv.org/abs/2609.36972v1), September 2026. See Theorem 1.1 for minimality extending beyond twist at least as large as splay. The neighborhood there is not a sharp description of the small twist, large bend regime.

**[N]** Luc Nguyen, *Zero-homogeneous and $O(2)$-equivariant critical points of the Oseen-Frank energy with multiple Frank constants*, [arXiv:2503.22599v1](https://arxiv.org/abs/2503.22599v1), March 2025. See Theorem 1.1, especially part (iv). Reflections exclude the azimuthal tilt used here; the allowed perturbations in that comparison also preserve the field near the origin.

The normalization of the three moduli, the full fixed-trace class, and the absence of a core energy or fourth power of twist are part of the question. The result need not hold for models with additional length scales. See the guide for code, checks, contributions and licenses.
