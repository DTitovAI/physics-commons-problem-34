# A sharp radius bound for eight equal masses in a central configuration

In the normalization of Physics Commons Problem 34 (unit masses, centre of mass at the origin, multiplier one), the largest possible distance of any body from the origin is the outer coordinate of the collinear central configuration. Its value lies in **(2.47582027675262, 2.47582027675264)**. Every noncollinear configuration has strictly smaller radius. The comparison applies to every solution, including any configurations still undiscovered by numerical searches. The task statement uses 11.9372 as its initial outer radius for eight bodies. [Official statement](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/blob/main/tasks/central-configurations-n8/environment/task/task.md)

## Projection theorem

Let $q_1,\ldots,q_n$ be distinct points in Euclidean space satisfying the normalized equal-mass Newtonian equations

$$
q_a=\sum_{b\ne a}\frac{q_a-q_b}{|q_a-q_b|^3}.
$$

Let $c_1>\cdots>c_n$ be the normalized collinear equilibrium, in decreasing order on the real line. Fix a unit vector $e$ and relabel the bodies so that $x_a=q_a\cdot e$ is decreasing, allowing ties. Define $U_i=\sum_{a=1}^i x_a$ and $V_i=\sum_{a=1}^i c_a$. Then

$$
U_i\le V_i \quad (1\le i<n),\qquad U_n=V_n=0.
$$

All proper-prefix inequalities are strict unless the bodies lie on a line parallel to $e$. Thus every projection is majorized by the collinear equilibrium. The $i=1$ case gives the sharp radius bound by taking $e$ in the direction of an outermost body. More generally, every subset $S$ of $i$ bodies satisfies $|\sum_{a\in S}q_a|\le V_i$, by projecting in the direction of its sum.

### The collinear comparison configuration

On the chamber $z_1>\cdots>z_n$ consider

$$
\Phi(z)=\tfrac12\sum_a z_a^2+\sum_{a<b}(z_a-z_b)^{-1}.
$$

It tends to infinity at collisions and at infinity. Its Hessian is the identity plus a sum of positive semidefinite matrices $2(z_a-z_b)^{-3}(e_a-e_b)(e_a-e_b)^T$. The unique minimum $c$ solves the normalized collinear equations. Its entries sum to zero. Strict ordering gives $V_i>0$ for $0<i<n$. This is the classical ordered collinear solution. [Moulton (1910)](https://www.jstor.org/stable/2007159)

### Force across a cut

Set $U_0=V_0=0$. Given a prefix vector $w$ with $w_0=w_n=0$, write $z_a=w_a-w_{a-1}$. For an ordered $z$ and a cut with $z_i>z_{i+1}$, define

$$
H_i(w)=\sum_{a\le i<b}h(z_a-z_b),\qquad h(s)=s^{-2}.
$$

Projecting the equilibrium equations onto $e$ and summing over the first $i$ bodies cancels every internal force. For $x_i>x_{i+1}$ this gives

$$
U_i=\sum_{a\le i<b}\frac{x_a-x_b}{|q_a-q_b|^3}
\le \sum_{a\le i<b}(x_a-x_b)^{-2}=H_i(U).
$$

For the collinear solution $V_i=H_i(V)$. At any positive projected cut, equality in the displayed inequality forces every crossing pair to have identical components perpendicular to $e$. Since every point on one side is paired with every point on the other, all perpendicular components coincide.

### Comparison at an extremal prefix

For a fixed value of $w_i$, the derivative of $H_i$ with respect to each other prefix coordinate is nonnegative in the ordered chamber with a positive cut gap. Indeed, $h'(s)=-2s^{-3}$ increases on the positive half-line. For $j<i$ the derivative is

$$
\sum_{b>i}\big[h'(z_j-z_b)-h'(z_{j+1}-z_b)\big]\ge0.
$$

For $j>i$ it is

$$
\sum_{a\le i}\big[h'(z_a-z_{j+1})-h'(z_a-z_j)\big]\ge0.
$$

If all projections vanish, the claimed inequalities follow from $V_i>0$. Otherwise let $\kappa=\max_{0<j<n} U_j/V_j$ and take an index $i$ attaining it. The projected coordinates sum to zero, so $\kappa>0$. At this cut the gap is positive even if other projections tie, since

$$
x_i-x_{i+1}=2U_i-U_{i-1}-U_{i+1}
\ge\kappa(2V_i-V_{i-1}-V_{i+1})=\kappa(c_i-c_{i+1})>0.
$$

Interpolate linearly from $U$ to $\kappa V$. The reconstructed coordinates stay ordered along the segment and the gap at $i$ stays positive. The $i$th prefix is fixed and every other prefix increases weakly. Integrating the derivative inequalities along this segment yields $H_i(U)\le H_i(\kappa V)$. Homogeneity now gives

$$
\kappa V_i=U_i\le H_i(U)\le H_i(\kappa V)=\kappa^{-2}V_i .
$$

Consequently $\kappa\le1$. Equality forces the crossing pairs to satisfy the equality condition above. Conversely, the collinear solution along $e$ attains the bounds. This proves the theorem for every $n\ge2$.

## Verification for eight bodies

Run from the directory containing this file with standard Python 3.

~~~sh
python3 -I verify_radius.py
~~~

The script constructs a rational approximation $v$ to the ordered collinear zero. The Hessian bound $\nabla^2\Phi\ge I$ along the segment from $v$ to $c$ gives $|c-v|_2\le|\nabla\Phi(v)|_2\le|\nabla\Phi(v)|_1$. The script evaluates the latter quantity exactly with rational arithmetic and certifies that it is below $10^{-21}$. It also verifies strict subset-sum bounds on all 4,826 nonempty proper subsets of the 19 noncollinear interval boxes in our submission. The proof for arbitrary configurations is the comparison argument above.

Our search used 20,000 deterministic starts for the gauge-fixed Newton equations and produced 20 boxes. The unmodified official checker independently certified a unique zero in each and proved pairwise inequivalence. It assigned L2 and reported completeness as false. Another contributor had already submitted interval certificates for 20 classes. The theorem above concerns the full search domain. [Earlier issue 37](https://github.com/OpenRSI-Foundation/physics-commons/issues/37)

~~~sh
clang++ -std=c++17 -O3 search.cpp -o /tmp/openphysics-cc8
/tmp/openphysics-cc8 20000 341203 > submission/ccs.json
python3 -I /path/to/official/check.py submission
python3 -I verify_radius.py
~~~

The official checker is available from its dataset. The run outputs are supplied with the research materials. [Official checker](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/blob/main/tasks/central-configurations-n8/tests/check.py)

## Related work

Moczurad and Zgliczyński use cancellation of internal cluster forces in Section 3.2. Their Theorem 11 bounds the radius in terms of the number of bodies and total mass. They also report that numerical examples up to ten equal masses have substantially smaller radii. Our comparison identifies the configuration attaining the maximum and bounds every directional partial sum. Ferrario studies central configurations by symmetry and fixed-point methods. Drory derives bounds on the extent of collinear solutions and geometric restrictions for noncollinear configurations. [Moczurad and Zgliczyński (2019)](https://doi.org/10.1007/s10569-019-9920-6) · [Ferrario (2002)](https://arxiv.org/abs/math/0204198) · [Drory](https://arxiv.org/abs/2410.14736)

After deriving the comparison, we checked the recent coordinate-ordering criterion of Sun and Zhao. Their Theorem A proves collinearity when the two Cartesian orderings agree. Their work was used solely for a retrospective comparison, after the benchmark's literature cutoff. In the sources and issue abstracts examined, we found no statement giving all directional prefix bounds above. Historical priority remains for independent review. [Sun and Zhao, Theorem A](https://arxiv.org/html/2611.28724v1)
