# Eight labeled solutions in a narrow interval

Optional proof of [Theorem 4](PROOF.md). This part uses prior computer-assisted results. The 35 Fourier cells in Theorems 1 and 2 are independent of them. Letters P and S in this appendix are local. We make no identification between the roots of the scalar calculation and the old shooting solutions.

## 1. Inputs and conventions

Use the [accepted PC-14356 contribution, issue 10732](https://github.com/OpenRSI-Foundation/physics-commons/issues/10732) at [revision c2907d9](https://github.com/persach/pc-14356-bhh45/tree/c2907d9513dbdbdeb6c433fa43eeaaca2d6288f1). The references to sections in this paragraph refer to PROOF.md **there**. We use the following specific inputs under that proof's arithmetic assumptions.

* Sections 1–6 give nonsingular bordered systems on the entire indicated patches, their adjacent joins and the two attachments to the symmetric curves. We use the symmetric isosceles piece SI, parameterized by the angle $\theta\in[-1,0]$ in radians, and the two symmetry-breaking pieces called I and C in the earlier work. Here call these last two pieces $P_I,P_C$. This notation distinguishes them from the independently computed I and C of Theorem 1.
* The angles at the two attachments are within $2\cdot10^{-15}$ of $-0.982987804453503$ and $-0.984041647405407$. Both pieces pass through the same orbit P after the alignments in §6, with $\theta_*=-36\pi/115$. On $P_I$ the angle residual at the ends of the narrow bracket has opposite strict signs. The enclosures used for the alignment and §8 cover any zero in that bracket. We can therefore choose a sign-changing zero.
* Section 7 gives the $4.4\cdot10^{-12}$ state and $2.7\cdot10^{-13}$ period bounds at A, the angle-zero member of SI. Section 8 gives eight syzygies for P. The normalized cyclic gap list is separated from each nontrivial shift by more than $0.03188$ and from each reflection by more than $0.0259$ in the maximum norm. We use only strict positivity. This corrects the upward rounding of the first lower bound in the earlier §8. No Floquet calculation is needed here.

**Gap calculation for P.** Run `python gaps.py imported`. In `imported/spectrum/certificate_115.txt` take the two phase endpoints in each of lines 10–17. We use the earlier event enclosures and widen each printed interval by $10^{-15}$ on each side for decimal output. Write $t_i$ for the eight normalized phases in order, indexed from zero, put $t_8=t_0+1$ and let $g_i=t_{i+1}-t_i$. For a permutation $\sigma$ let $I_i$ enclose $g_i-g_{\sigma(i)}$ over the resulting box. Then

$$
 \|g-g\circ\sigma\|_\infty\ \ge\ \max_i\operatorname{dist}(0,I_i).
$$

The script collects coefficients of each phase before evaluating the affine range with exact rational arithmetic. For $\sigma(i)=k+i$ modulo eight, $1\le k\le7$, the smallest right side is at $k=4$ and is at least $0.03188115509692178$. For $\sigma(i)=k-i$ modulo eight, $0\le k\le7$, it is at $k=6$ and is at least $0.02593079904908845$. Both displayed lower bounds are rounded down. The script uses no precomputed gap bounds.

All uses of the earlier result rely on its mathematical proof and archived computation. The supplementary calculations reuse its integer interval code, one predictor and its phase enclosures. The subsequent [Linux reproduction](REPRODUCTION.md) reran the original GNU C++ continuation and compared its results with the archived enclosures.

## 2. The lift and a half-period obstruction

In the chart of the main paper write $a$ for a positive 23 meridian. Earlier notation for the other meridian is immaterial. The four projected turns of BHH:45 by themselves do not give the integer in the central factor.

**Anchor calculation.** Run `python anchor.py imported`. The integer interval arithmetic in syzygies.py has lattice spacing $10^{-55}$. With the decimal seed period $T_{\rm dec}$, the script takes 1000 Taylor steps of length $h=T_{\rm dec}/1000$ with an order 23 remainder on an enclosing tube. It expands each step enclosure by $0.0002$ in each position coordinate and $0.002$ in each velocity coordinate **before** bounding the acceleration derivative. The same enlarged boxes are used to count syzygies and ray crossings. The padded initial and final points are included only in these crossing tests. For each pair, consecutive cells possibly meeting the real line must have fixed signs of horizontal separation and vertical relative speed. Neighboring strict signs must be opposite. Such a cluster contains a single crossing, counted with the sign of the speed when the horizontal separation is positive. Other cells exclude crossings. The first and last cells avoid the line. The same test applies to the small closing segment of the decimal trajectory.

To transfer the result to A, the script verifies a vector-field bound of 20 per coordinate in the box of radius $10^{-6}$ around the decimal initial state. That box misses all syzygies and the three counting rays. The state and period bounds in §1 give $4.4\cdot10^{-12}+20(2.7\cdot10^{-13})<10^{-6}$, so a first exit during the period mismatch is impossible, for either sign of the mismatch. The decimal return discrepancy is below $10^{-12}$ per coordinate. Hence at both ends of the decimal interval, each of the two six-vector errors in position and velocity is bounded in Euclidean norm by $\sqrt{6}(4.4\cdot10^{-12}+20(2.7\cdot10^{-13})+10^{-12})<10^{-10}$.

Let $d$ be a lower bound for all pair distances on the **enlarged** step box. Up to the first possible exit from the prescribed error radii the segment joining corresponding positions lies in this box by convexity. The acceleration Jacobian on the entire segment has Euclidean operator norm at most $6/d^3$. This follows from the kernel bound $2/d^3$ and $\sum_{i<j}|v_i-v_j|^2\le3\sum_i|v_i|^2$. If the incoming errors are $r,v$, upper bounds for the position and velocity errors over the step are

$$
 R=(r+h v)/(1-h^2 K),\qquad V=v+h K R,\qquad K=6/d^3.
$$

Indeed the two suprema up to a putative first exit satisfy the inequalities $R_{\rm sup}\le r+hV_{\rm sup}$ and $V_{\rm sup}\le v+hK R_{\rm sup}$. The denominator is positive on every step. The script checks both strict radius bounds at every update, excluding such an exit. Over 500 steps from each end the upper bounds for (position, velocity) in units of $10^{-6}$ are $(75,722)$ forward and $(55,630)$ backward. Both pairs lie strictly within the radii $(200,2000)$.

The counts are $(-2,-2,+2)$ and the middle bodies alternate 23232323, first crossing upward in the signed area. Indeed $\operatorname{Im}w$ has the sign of that area. Middle body 2 is the cut $w>1$ and middle body 3 is the gap $0<w<1$. Thus the full braid of A is $B=z^{-2}a^4$.

De-rotate each relative cycle by $\exp(-i\theta t/T)$ with the real angle used in the earlier proof. The lift is constant on SI and then along both asymmetric arcs. At the interior join the change in time origin and common orientation only changes the base point or the constant rotation. Positive scaling does not change the class. The optional interchange of 2 and 3 preserves this class by §2 of the main paper. No reflection to the positive-momentum convention of the old catalog endpoint is used. Consequently every reduced rational slope $k/n=\theta/(2\pi)$ on these arcs gives $[B^nz^k]$ over $n$ cycles.

**Half-period calculation.** At $\theta_*$ on SI put $r=(q_2+q_3)/2-q_1$, $u=(q_2-q_3)/2$ and $H=T/2$. We establish

$$
 |r(0)|<1.75,\qquad |r(H)|>2.04.
$$

The script half.py uses the first four polynomial rows $U,v,w_{\rm vel},H$ of SI-32--28. Each coefficient is the sum of the two stored binary numbers, evaluated as exact rationals. The chart coordinate is $16(15/16-36\pi/115)$. Machin's identity with 40 terms of each alternating arctangent series gives error below $10^{-54}$ in $\pi$ by the next-term bound. The sum of absolute inputs per row is below 20 and the degree is 14. The error from this substitution and grid rounding is below $10^{-49}$. The earlier bound $2Y<3.62\cdot10^{-14}$ applies to each scalar. The input positions are $(-2U/3,0),(U/3,1),(U/3,-1)$, velocities $(0,v),(w_{\rm vel},-v/2),(-w_{\rm vel},-v/2)$. Hence $1.2\cdot10^{-13}$ bounds either initial Euclidean error. The displayed $U$ is positive with ample margin.

We apply the same Taylor enclosure and comparison on 2048 steps to the predicted half time. Position padding is $10^{-3}$. Only the position error must fit this padding since acceleration is independent of velocity. The pre-overhang errors are at most $535\cdot10^{-9},862\cdot10^{-9}$. The period discrepancy in half time is below $4\cdot10^{-14}$. The endpoint box inflated by 0.01 in position and 2 in velocity has field norm below 100 componentwise, so $10^{-10}$ extra position allowance suffices by first exit. The resulting separation proves the two strict inequalities.

## 3. Distinct motions at the specified fraction

Normalize the relative time variable to one cycle. For equal masses use the group generated by the label exchange $S=(23)$ and $R$, time reversal together with complex conjugation. Both preserve the rotation angle and preserve $[B]$ on rotating loops. For $R$, time inversion and reflection each reverse the peripheral orientation and the central sign. These two commuting involutions act on solutions modulo time shift and rotation.

Use the periodic record

$$
 G(t)=(|x|^2,|y|^2,\operatorname{Re}(\bar x y),\operatorname{Im}(\bar x y)).
$$

It determines the instantaneous configuration up to a common rotation. For two versions of a motion related by $S,R$ or a shift, angular momentum is unchanged. If their records agree, the connecting rotation is constant since a variable angle $\phi$ would change angular momentum by $\dot\phi$ times the positive moment of inertia. In particular any period of this record is a relative period. The record is nonconstant since $w-1$ has degree 4. If its fundamental period were $1/l$ for $l>1$, winding additivity would give $l\mid4$. Thus every shortening forces a half shift.

At $\theta_*$ the SI solution is primitive modulo rotation by the two half-flight inequalities. A symmetry $S$ up to shift would square to a pure shift and so have shift 0 or $1/2$. Zero shift would imply $w=1/w$ identically, impossible. Half shift would preserve $|r|$, also impossible. The SI solution is fixed by $SR$ from its reversing initial conditions. It and its $S$ partner therefore contribute two and neither is fixed by $R$.

The independent real-coefficient family C of Theorem 1 provides two primitive solutions at the same angle fixed by $R$, distinct under $S$ by $D_0$. Finally P has no shortening and no nonidentity stabilizer in this group. A nontrivial shift would permute its transverse syzygies by a nonzero cyclic shift. Reversal would reflect the gaps. Both are excluded by the imported gap bounds, and zero-shift exchange is impossible as above. Its orbit under the group has four members. These three sets have distinct stabilizers in an abelian group, so the count is $2+2+4=8$.

All comparisons can be made with the relative period normalized to $2\pi$ by Newtonian scaling. The fraction $-18/115$ is reduced. Thus $115$ cycles give the least inertial period. The exponents are $4\cdot115=460$ and $-2\cdot115-18=-248$. This proves the assertion at the specified braid even though the group element has a nontrivial root.

## 4. Why the count holds away from at most finitely many slopes

The old bordered systems have invertible derivatives on the certified solutions. Indeed the contraction proof bounds the derivative defect there strictly below one, and eliminating the successive node equations is nonsingular block elimination. The Newtonian flow is real analytic away from collisions. The solutions therefore depend real analytically on the continuation parameter on neighborhoods of each closed piece. At a join of adjacent patches on a piece the same equations and local uniqueness identify the germs. On $P_I,P_C$ use the signed square root of the amplitude parameter at the fork. The even and divided odd equations extend analytically because the two ordinary flights are exchanged under the sign change. Only closed subarcs from each fork to P are needed. No analytic continuation through a change of section is assumed.

On SI the analytic function $|r(0)|^2-|r(1/2)|^2$ of the angle is nonzero at $\theta_*$ and therefore has only finitely many zeros on the compact interval of interest. This suffices for the SI pair.

For clarity, we give an analytic test that excludes a *moving* symmetry shift on either asymmetric arc. The integral of the squared difference between $G(t)$ and $G(t+1/2)$ is analytic and nonzero at P. Outside its finite zero set, exchange symmetry would have shift zero or half. The first is impossible, and the second is excluded up to a finite set by the same squared-difference test with $SG$. Here the induced transformation of the record interchanges its first two entries and negates its fourth.

For $T=R$ or $SR$, at P the two compact translation orbits of $G$ and $TG$ are disjoint. Let $G_*$ be the record at that witness in the chosen chart. Write $d(V)=\int_0^1 |V(t)-G_*(t)|^2\,dt$ and $\tau_s V(t)=V(t+s)$. For a constant $L$ larger than both maxima at the witness, consider

$$
 J_m(V)=\int_0^1 (L-d(\tau_s V))^m\,ds .
$$

This polynomial functional is translation invariant. At the witness the minimum distance on the first orbit is zero and on the second it is strictly positive. For sufficiently large integer $m$ the integrals differ, by bounding below on a small interval about zero on the first orbit and above everywhere on the second. Fix such an $m$. The analytic scalar $J_m(G)-J_m(TG)$ then vanishes at every symmetry of that type and is nonzero at P. Analyticity of the integrals follows from the joint real-analytic dependence on the parameter and time on compact sets. This proves finiteness without following individual syzygies through possible tangencies.

The continuous union of the two asymmetric arcs covers the interval between the fork angles, which contains $[-0.9840,-0.9830]$. The images of all the finite excluded sets are finite. Both angle maps are nonconstant since their endpoints have different angles. We may further discard their finitely many critical values and endpoint values. Thus all remaining angles have the required four asymmetric solutions, two SI solutions and two C solutions.

## 5. Persistence under independent mass changes

We give details because a symmetry interchanging two equal masses is lost under independent variations.

Use the old Jacobi difference coordinates $r,u$ even for unequal masses, translating the positions and velocities to set the mass center and its velocity to zero. Retain the old initial relative velocities, in particular $\dot r=-3(a,v)/2$. The parametrization need no longer describe the velocity of body 1. In either section let $S_0$ denote the old reversing map, spatial reflection with velocity reversal, including the exchange in the isosceles section. If $\pi$ is its permutation part, the correct two flights use masses $m$ and $\pi m$. Put $F_m=R_{-\theta/2}\Phi_H^m$ on the differences. Then

$$
 S_0F_{\pi m}S_0=F_m^{-1},\qquad
 F_m X=S_0 F_{\pi m}S_0 X
 \quad\Longleftrightarrow\quad
 \Phi_{2H}^m X=R_\theta X .
$$

Here $R_\gamma$ is a common rotation, unrelated to the involution $R$ above. The two endpoints on the left have identical energy and angular momentum for masses $m$. Use four position differences and the two velocity differences selected by the old boundary rows. The last two velocity differences vanish when the determinant formed from energy and angular momentum at the mean velocity is nonzero. This is precisely the determinant test of the earlier argument at unit masses and is open in all variables. Energy and angular momentum in difference coordinates vary analytically with the masses. At a positive amplitude the even and divided odd rows at equal masses differ from these six differences only by nonsingular row operations.

On either asymmetric arc write $s=\sqrt{\sigma}>0$, and retain the relation $a=\beta s$, $b=Bs$ for the two odd velocity components in the appropriate sign chart. For fixed $s$ the six equations have nonsingular derivative in $(U,v,w_{\rm vel},H,\theta,B)$. Where $d\theta/ds\ne0$, one may instead fix $\theta$ and solve for $s$ along with the other five variables. Hence these orbits persist locally at the prescribed angle under arbitrary small mass changes. The same holds for each partner, either by changing the sign chart or by permuting the input masses and using time reversal with reflection.

On SI at equal masses use the ordinary, undivided six rows. In the four even and two odd variables the derivative splits into the invertible four-row symmetric derivative and a $2\times2$ odd block $O(\theta)$ (the endpoint odd positions differentiated in $a,b$). The latter is analytic on SI. To see it is not identically singular, restrict the earlier desingularized system at the SI fork to $\sigma=0$. Eliminate the four even variables using the SI equations. The remaining system is exactly

$$
 O(\theta)(\beta,B)^{\mathsf T}=0 .
$$

Its two columns of derivatives in $\theta,B$ are independent by the verified nonsingularity of the six-variable system at the fork. In particular the second column of $O$ is nonzero. At the root, differentiating the determinant of $O$ gives

$$
 (\det O)'=\beta^{-1}\det\big(O'(\beta,B)^{\mathsf T},O(0,1)^{\mathsf T}\big)\ne0.
$$

This follows by replacing the first column by the indicated linear combination with constant coefficients at the root. The remaining velocity test is likewise nonzero at the fork by the earlier determinant bound. Both analytic tests can therefore vanish at only finitely many angles on the interval. Discard these as well. The full six-row system now persists by the implicit function theorem. This step does not impose an exchange symmetry on the perturbed SI orbit.

The two real-coefficient solutions C already persist by Theorem 1. All eight solutions remain distinct locally since their phase and rotation orbits, after common time normalization, are pairwise disjoint compact sets. Their classes stay fixed, and the obstruction to a half shift is open. Cover a compact subset of the remaining angle set by finitely many such neighborhoods and take the smallest available mass radius. This proves the asserted persistence. Its radius is existential and need not equal $2^{-35}$.

**At the specified fraction.** The exact SI count at equal masses used no rank assumption at $\theta_*$. For an additional uniform statement, choose the sign-changing zero on $P_I$ described in §1. The six-row fixed-$s$ system persists for all nearby masses on a short closed interval about that zero. Shorten it so the two endpoint angles still straddle $\theta_*$ and every orbit there is near P. The straddling remains strict for all sufficiently close masses and all angles in a smaller open interval about $\theta_*$. The intermediate value theorem supplies a primitive orbit for every such angle. Using the four transformations with the appropriate permuted mass input gives four distinct nearby orbits, still disjoint from the two C solutions. This gives **at least six** for all sufficiently close masses on some interval about $\theta_*$. For equal masses the two SI solutions persist there as well by the half-flight inequality. This argument by itself supplies no numerical endpoints for that last open interval. The independent proof of Theorem 2 gives the stronger uniform count of eight on its explicit interval including that slope.
