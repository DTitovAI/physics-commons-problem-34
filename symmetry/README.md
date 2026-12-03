# Exactly eight planar central configurations of eight equal masses have at least two lines of reflection

**Theorem.** Consider eight distinct unit masses in the plane interacting by Newtonian gravity. Up to similarity, reflection and relabelling, exactly **eight** central configurations have at least two distinct lines of reflection symmetry. Any configuration outside the twenty previously found classes therefore has at most one line of reflection symmetry.

We use the normalization $q_i=\sum_{j\ne i}(q_i-q_j)/|q_i-q_j|^3$. The eight classes are the 1st, 2nd, 4th, 11th, 14th, 18th, 19th and 20th entries of our own [eight-body input](../submission/ccs.json). These numbers index this file. The new claim is the exclusion of every further class with the stated symmetry. The full eight-body classification remains open. [Physics Commons Problem 34](https://openrsi.foundation/openrsi-physics/#task-central-configurations-n8)

![Eight equal-mass configurations at the same scale, with two reflection axes shown for each](eight-classes.svg)

The dots show the midpoints of the certified coordinate intervals, plotted on a common scale. Dashed lines show two reflection axes in each panel. The numbers identify the corresponding boxes in the input. [Figure source](figure.py)

## Which configurations must be covered?

Summing the equations places the centre of mass at the origin. Every reflection preserving the set fixes its centre of mass. Its axis therefore passes through the origin. For a noncollinear configuration, the orthogonal symmetry group acts faithfully on a finite set. Its rotations form a finite cyclic group of order $m$. The product of two distinct reflections is a nonidentity rotation, so $m\ge 2$. Every nonzero point has exactly $m$ different images under these rotations. At most one point is at the origin. Consequently $m$ divides either 8 or 7, giving $m=2,4,7,8$.

* If $m=7$, there is one regular heptagon and a body at its centre. Its radial force is positive and constant around the heptagon by symmetry. Homogeneity fixes a unique normalized radius.
* For even $m$, the symmetry group contains the half-turn. Composing any reflection with the half-turn gives the reflection in the perpendicular axis. Choose these two axes as the coordinate axes. An even-sized configuration invariant under the half-turn has no body at the origin.
* A collinear configuration is treated separately. On each ordered line chamber the function $\frac12\sum z_i^2+\sum_{i<j}|z_i-z_j|^{-1}$ tends to infinity at finite collisions and at infinity. Its Hessian is the identity plus a sum of positive semidefinite pair matrices. It has exactly one critical point. Equal masses make all orders equivalent and uniqueness makes the set invariant under reversal about the origin. It has two lines of reflection. [Moulton](https://www.jstor.org/stable/2007159)

For the perpendicular axes a point generates one of three orbits. An $X$ orbit consists of $(\pm a,0)$, a $Y$ orbit consists of $(0,\pm b)$, and an $R$ orbit consists of the four corners $(\pm a,\pm b)$, with both parameters positive. The partitions of eight into 2s and 4s give all rows of the table, after exchanging axes and setting aside the collinear case. Repeated axial pairs are ordered by their radii. For the two rectangles we allow both orders. Every row has four real coordinates.

| Orbits | Positive reduced roots in this coordinate convention | Full eight-body box numbers |
| --- | ---: | --- |
| Three $X$ pairs, one $Y$ pair | 1 | 11 |
| Two $X$ pairs, two $Y$ pairs | 1 | 19 |
| Two $X$ pairs, one rectangle | 1 | 2 |
| One $X$ pair, one $Y$ pair, one rectangle | 5 | 4, 18, 20 |
| Two rectangles | 4 | 18, 19 |

Changing the axes or exchanging the rectangles can represent the same shape more than once. The twelve reduced roots represent six noncollinear classes. The collinear class and the heptagon with its centre give the other two.

## Global domain and collisions

The following coarse bound suffices and has a short derivation. Project onto the direction of an outermost body and sort the projections $x_1\ge\cdots\ge x_8$. Set $U_j=\sum_{a\le j}x_a$, $V_j=j(8-j)/2$, with $U_0=U_8=V_0=V_8=0$. Choose $i$ maximizing $\kappa=U_i/V_i$ over $1\le i<8$. Since $x_1>0$, $\kappa>0$. At this cut

$$
x_i-x_{i+1}=2U_i-U_{i-1}-U_{i+1}\ge\kappa(2V_i-V_{i-1}-V_{i+1})=\kappa.
$$

Summing the projected equations over the first $i$ bodies cancels the internal forces. Each of the $i(8-i)$ remaining summands is at most $(x_a-x_b)^{-2}\le\kappa^{-2}$. Thus $\kappa V_i\le i(8-i)\kappa^{-2}$, so $\kappa^3\le2$. The radius satisfies $x_1\le(7/2)\sqrt[3]{2}<9/2$. Every required orbit parameter lies in the initial box $[0,9/2]^4$.

Taking the scalar product of each normalized equation with $q_i$ and summing gives $I=\sum_i|q_i|^2=\sum_{i<j}|q_i-q_j|^{-1}=U$. Consequently $I<8(9/2)^2=162$ and every pair distance exceeds $1/162$. The programs use the weaker exact dyadic cutoff $1/256$. Cells reaching a possible collision can still use this bound to test forces at feasible zeros. A mean-value or uniqueness test is used only if the entire cell is separated from all collisions by at least the cutoff.

## Certifying the five covers

Let $v$ be the four orbit parameters. Each component occurs $w_k$ times, counting signs, with $w_k=2$ or 4. If a pair of points has difference $(d_x,d_y)=(a\cdot v,b\cdot v)$ and distance $r$, its contribution to the potential is $r^{-1}$. Grouping equal distance expressions with multiplicity $M$ gives the reduced gradient

$$
F_k(v)=w_kv_k-\sum M(a_kd_x+b_kd_y)/r^3.
$$

The points on an axis have zero transverse force by symmetry. At each rectangle the four point equations are reflected copies of those at one corner. Thus $F=0$ is equivalent to all the full equations in that orbit family. The second implementation constructs the physical action on one representative body for each positive coordinate and differentiates those forces directly.

For a cell $B$, the programs can remove portions violating the required order, the distance bound, the force equations or $I=U$. They also intersect $B$ with the right side of each fixed-point equation $w_kv_k=\mathrm{force}_k$. On collision-free cells let $c\in B$ be its centre, $J(B)$ a matrix enclosing all Jacobians, and $C$ a floating-point preconditioner treated as an exact constant matrix. Each zero in $B$ belongs to

$$
K(B)=c-CF(c)+(I_4-CJ(B))(B-c).
$$

This follows by integrating the Jacobian on the segment from $c$ to the zero. An empty intersection excludes a cell. Otherwise the intersection retains all its zeros. A remaining cell can also be assigned to an already isolated root when it lies entirely inside that root's proven uniqueness region. Every other remaining cell splits into two closed subcells sharing the cut plane. Reaching a depth or node limit is an explicit program failure.

For each root the program verifies both $K(B)\subset\operatorname{int}(B)$ and $\sup\|I_4-CJ(B)\|_\infty<1$ on a small root box and a larger enclosing box. The map $v\mapsto v-CF(v)$ then has exactly one fixed point there by contraction. The norm bound also implies $C$ is nonsingular, so this fixed point is a zero of $F$. The larger boxes in a chart are disjoint. The initial guesses were generated from our own earlier certified coordinates. They only accelerate isolation. In a negative control, removing the octagon guess from the mixed pair-and-rectangle case caused the covering run to stop with an unresolved cell.

Two runs use different algebraic forms and rounding schemes. The tree subdivision and interval Newton routine are shared.

| Run | Force and Jacobian | Interval arithmetic | Visited nodes | Unresolved leaves |
| --- | --- | --- | ---: | ---: |
| Potential | Derivatives of grouped pair potentials | Binary64 round-to-nearest, expand each arithmetic bound outwards | 827,233 | 0 |
| Forces | Direct sum over the seven other bodies at each representative | Hardware rounding toward $+\infty$, sign duality for lower bounds | 613,151 | 0 |

Both use correctly rounded binary64 square root and outward endpoint bounds. Compile with contraction and fast-math disabled. The direct-force build also enables dynamic rounding and tests the rounding mode at startup. The transcripts list each certified small root box in lossless hexadecimal floating-point notation and the subdivision counts for each family. [Potential run](cover-potential.txt) · [Direct-force run](cover-forces.txt)

## Identifying the roots and checking the original equations

The separate Python script interprets the endpoints as exact rationals. For each root it generates eight points and tries each nonzero point as the body placed on the positive $x$-axis. Dot products, oriented areas and an enclosure of the anchor norm give a rigorously bounded rotation. It also tests reflection. The eight transformed intervals must each fit inside a distinct labelled point box of the original full-space certificate, including the exact gauge coordinate $y_1=0$.

The collinear identification uses the exact residual bound in the parent directory. For the heptagon the script isolates $\cos(2\pi/7)$ as the unique root in $(1/2,1)$ of $8t^3+4t^2-4t-1$. With $u_j$ the unit heptagon directions and $u_0=(1,0)$, the normalization is $r^3=1+\frac12\sum_{j=1}^6|u_j-u_0|^{-1}$. These give a rational enclosure tight enough to identify box 14. [Identification code](identify.py) · [Potential-run matches](matched-potential.txt) · [Direct-force matches](matched-forces.txt)

The unchanged official checker certifies one solution in each of the 20 full-space boxes and proves their pairwise inequivalence. The exact inclusion matches above therefore identify identical configurations across the different charts. The official output is L2 with $\mathrm{complete}=\mathrm{false}$ for the unrestricted problem. Exhaustion within the two-reflection class is established by the two covers described here. [Official checker output](official_check.txt)

## Reproduction

From the root of the materials, with Python 3.9+ and a C++17 Clang compiler on an IEEE binary64 platform, run

~~~sh
python3 -IB symmetry/reproduce.py
~~~

To replay the full-space checker as well, add its path. The default uses two simultaneous cover processes. Use the original dataset checker with the recorded SHA-256 in the work log. [Official checker](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/blob/main/tasks/central-configurations-n8/tests/check.py)

~~~sh
python3 -IB symmetry/reproduce.py --jobs 2 --checker /path/to/official/check.py
~~~

## Comparison with earlier work

Ferrario and Doicu, Zhao and Doicu report numerical catalogues. Moczurad and Zgliczyński prove global planar classifications for five, six and seven equal masses and certify examples without reflection symmetry for eight bodies. Montaldi proves existence results for prescribed symmetry types. Zhou and Xia analyze the dihedral Hessian at regular polygons. The public Math Lab project reports a proof for an aligned-square subfamily. Among the sources and Physics Commons submissions examined, we found no exhaustive classification covering *all* eight-body configurations with two reflection axes. The proof and its historical priority remain open to independent assessment. [Ferrario](https://arxiv.org/abs/math/0204198) · [Doicu, Zhao and Doicu](https://doi.org/10.1007/s10569-022-10075-7) · [Moczurad and Zgliczyński](https://doi.org/10.1007/s10569-019-9920-6) · [Montaldi](https://arxiv.org/abs/1408.5854) · [Zhou and Xia](https://arxiv.org/abs/2404.08790) · [Math Lab summary](https://joe975.github.io/math-lab/central-configurations-8.html)
