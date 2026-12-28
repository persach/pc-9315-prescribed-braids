# An additional retrograde solution

## Corollary 3

For the second and third rows of Theorem 1 there are respectively at least **three** and **five** distinct motions if the indicated braid is read over a period, allowing a repeated traversal. Increase the eight in any applicable assertion of Theorem 2 to **nine** with the same convention. For reduced $k/n$ with **odd** $k$, all the indicated motions have the displayed braid over their **least** inertial periods. For $k/n=-18/115$ the extra orbit has class $[a^{115}z^{-62}]$ over its least period. Its fourth traversal contributes to the count of nine, only eight being asserted there over least periods.

The added solution is an application of the retrograde variational construction of K.-C. Chen and its development by Chen and Y.-C. Lin. We include the estimates on the exact range we need to make the conventions, full-twist integer and nonduplication transparent. We make no priority claim for existence of these action minimizers.

### A one-meridian orbit

Write $s=(2n-k)/(4n)$. The entire outer interval maps into $[117/256,9/16]$. The following argument works for every real $s$ in this interval and $|m_i-1|\le10^{-6}$. Set $M=\sum m_i$ and $m=m_2+m_3$. Consider paths in the center-of-mass plane of configurations on $[0,T]$, $T=1/2$, with all positions collinear on the real axis at time 0 and on its rotation by $\pi s$ at time $T$. Order the bodies in increasing coordinates along the respective axes as 123 and 132. Use the collision-free path component of the following trial path, described in Jacobi coordinates.

$$
\begin{aligned}
 r&=(m_2q_2+m_3q_3)/m-q_1=R e^{2\pi i s t},&
 R^3&=M/(2\pi s)^2,\\
 d&=q_3-q_2=D e^{-2\pi i(1-s)t},&
 D^3&=m/(2\pi(1-s))^2.
\end{aligned}
$$

In fact $x=r-(m_3/m)d$, $y=r+(m_2/m)d$, and $\lambda_j=(m_j/m)D/R<0.52$ for $j=2,3$ by the bounds on $s,m_i$.

Minimize the doubled action $2\int_0^T(K+U)\,dt$ on the uniform closure of this component among $H^1$ paths. Here $K=\sum m_i|\dot q_i|^2/2$ and $U=\sum_{i<j}m_im_j/|q_i-q_j|$. To see coercivity, let $v=q_i$ be a single position with $v(0)=a$ and $v(T)=b e^{i\theta}$, where $a,b$ are real and $\theta=\pi s$. Then

$$
 (1-|\cos\theta|)(a^2+b^2)
 \le a^2+b^2-2ab\cos\theta
 =|v(T)-v(0)|^2
 \le T\int_0^T|\dot v|^2\,dt .
$$

The left factor is uniformly positive on the stated interval. The kinetic integral bounds the derivative of each position in $L^2$ since the masses are positive. The endpoint estimate and $\|v\|_\infty\le |v(0)|+\sqrt{T}\|\dot v\|_2$ then bound the full $H^1$ norm on each action sublevel.

A minimizing sequence therefore has a weakly convergent $H^1$ subsequence converging uniformly, and lower semicontinuity of the kinetic integral and Fatou's lemma give a minimizer. Any collision-free limit is in the same component by straight interpolation to a sufficiently close approximant.

### Collision exclusion

The center-of-mass identity decomposes the undoubled action into pair contributions, each $m_im_j/M$ times

$$
 \int_0^T\left(\tfrac12|\dot v|^2+M/|v|\right)dt,\qquad v=q_j-q_i .
$$

For a collision, on each nonempty side of one collision time let $\ell$ be the length of that side and $A$ the maximum of $u=|v|$. Infinite action needs no estimate. Otherwise use

$$
 \tfrac12\dot u^2+M/u\ \ge\
 |\dot u|\sqrt{2M(1/u-1/A)}+M/A.
$$

Since $u$ runs between 0 and $A$, integration gives at least $\pi\sqrt{MA/2}+M\ell/A$. One may first truncate the integrand in the variation term at zero radius. Minimizing over $A$ gives $\tfrac32(M\pi)^{2/3}\ell^{1/3}$. Summing the sides gives at least this expression with $\ell=T$.

For any pair, even allowing the endpoints to move freely on the two lines, the bound is $\tfrac32(M\gamma)^{2/3}T^{1/3}$ with $\gamma=\pi\min(s,1-s)$. Indeed a minimizer exists by the same compactness argument. Collisions satisfy the stronger bound just proved. A regular minimizer is a Kepler arc with zero radial velocities at its ends by free endpoint variation. Its angular momentum cannot vanish since the lines are distinct. With polar angle $\psi$ the Kepler equation gives $1/u=c+A_1\cos(\psi-\psi_0)$, by the linear equation $(1/u)''+1/u=M/h^2$ in angle for angular momentum $h$. Unless circular, its apsides differ in angle by an integer multiple of $\pi$, impossible here. A circular arc has absolute angular displacement at least $\gamma$ and satisfies the stated bound.

Divide the doubled action by $\tfrac32(2\pi)^{2/3}/M^{1/3}$. A collision then costs more than

$$
 0.99999\left(1+2(7/16)^{2/3}\right)>2.15.
$$

For the trial, use $2K=(m_1 m/M)|\dot r|^2+(m_2m_3/m)|\dot d|^2$. The doubled half-interval average for either outer inverse distance, multiplied by $R$, equals

$$
 J(\lambda)=\frac{1}{2\pi}\int_0^{2\pi}|1-\lambda e^{i\psi}|^{-1}\,d\psi
 =\sum_{j\ge0}\left(\binom{2j}{j}/4^j\right)^2\lambda^{2j}
 \le 1+\frac{\lambda^2}{4(1-\lambda^2)}<1.093 .
$$

The reflection of the half circle gives the full average, and either sign of $\lambda$ gives the same answer. The series follows by multiplying the two binomial expansions and taking the constant term. The ratios in the parentheses decrease from $1/2$ for $j\ge1$. The normalized trial action equals

$$
 m_2m_3(M/m)^{1/3}(1-s)^{2/3}
 +\tfrac23 m_1 s^{2/3}
 \left(m/2+m_2J(\lambda_3)+m_3J(\lambda_2)\right).
$$

It is less than $1.146(1-s)^{2/3}+2.125s^{2/3}$. This majorant is increasing on the indicated interval by differentiation. At $9/16$ it is below $1.146(0.577)+2.125(0.682)<2.111$. The strict gap excludes all collisions.

### Period and separation from the other solutions

The minimizer satisfies Newton's equations. At either endpoint $t_*$ let $\tau$ be a unit vector along the prescribed line. The strict ordering of the bodies allows independent variations at that endpoint of the form $\delta q_i=\alpha_i\tau$, where $\alpha_i$ are real and $\sum_i m_i\alpha_i=0$. Such variations extend to small perturbations within the same component, keeping the other endpoint fixed. Stationarity gives

$$
 \sum_i m_i \alpha_i\,(\dot q_i(t_*)\cdot\tau)=0
 \quad\text{whenever}\quad \sum_i m_i\alpha_i=0 .
$$

Thus the three tangential velocity components agree. Their mass-weighted sum vanishes in the center-of-mass frame, so all three are zero.

Reflection in each line together with time reversal therefore extends the minimizer to a smooth solution. The two reflections compose to rotation by $2\pi s$ after one unit of time. The same reflection rule gives a homotopy of continuous paths back to the trial, with the same endpoint rotation. For the trial we may further decrease $D$ toward zero, keeping it positive. After undoing the rotation $e^{2\pi i st}$, $x$ has zero winding and $w-1=d/x$ winds once negatively in a small disk about zero. The rotating word is thus $a^{-1}$.

Reverse time. The word is now $a$, and the angle in turns is $-s$. Following $4n$ cycles gives $[a^{4n}z^{k-2n}]$. Relative periods form a closed additive subgroup, discrete since the shape is nonconstant. The winding of $w-1$ over one unit of time is 1, excluding any shortening. For comparison under relabeling, consider the shape sphere punctured at $0,1,\infty$. The shape loop over a **least relative period** in each construction is conjugate to a power of a small meridian about a single puncture. A permutation induces a Möbius map permuting the punctures. It carries a meridian to a meridian up to conjugacy. Reflection or reversal may change the sign of the exponent, and Newtonian similarity only rescales time and lengths. Consequently the absolute exponent per least relative period is invariant under all the stated identifications. It is one for this minimizer and four for every satellite counted above, even if the total traversal times are rescaled to agree.

For reduced $k/n$ the number of cycles in the least inertial period of the new motion is

$$
 \frac{4n}{\gcd(4n,2n-k)}=\frac{4n}{\gcd(4,2n-k)}.
$$

In particular odd $k$ gives the full $4n$, and $(-18,115)$ gives only 115. The distinction between a proper power in the group and a repeated dynamical trajectory is essential here.
