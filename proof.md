# The overlap prefactor for a displaced vacancy

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

## 1. Result

We answer our [question about a half-filled chain](https://github.com/OpenRSI-Foundation/physics-commons/issues/14215). Put $p(n)=\sin(\pi n/2)/(\pi n)$ with $p(0)=1/2$. The occupied projector with an empty vacancy at $j$ is
$$
 P_j(x,y)=p(x-y)-p(|x-j|+|y-j|),\qquad x,y\in\mathbb Z .
$$
The second term cancels the first term across the vacancy and at the vacancy. On each half-line this is the sine projection onto $(0,\pi/2)$. For even $d>0$ write $Q=P_d-P_0$.

**Theorem.** For some constant $0<C<\infty$,
$$
 F_d=\det(I-Q^2)^{1/2}\sim C d^{-1/2}.
$$
The square root is positive. The proof gives an operator expression for $C$ in Section 9. With the sudden change of vacancy, $F_d$ is the probability of no excitation.

The [initial note](https://github.com/DelicateNorman/vacancy-overlap/blob/1f115607a236a41abcb1bd60d3df3d414ca5122c/proof.md) controlled the leading logarithm and the largest excitation probability. We use its sign change, single-vacancy solution and logarithmic coordinate, reprised below. We do not use its spectral asymptotics.

There are two long intervals in logarithmic coordinates. We impose artificial Dirichlet conditions to compute a reference determinant and restore both ends by a compact correction. Each of two resonances removes one power of the interval length. To see that a resonance is present at the scale of the separation, we change the occupation of just one site and use an exact zero of the resulting determinant.

\newpage

## 2. Signs and the exact zero

Change basis by $(-1)^{\lfloor x/2\rfloor}$ and an extra minus at odd sites outside $(0,d)$. Keep the name $Q$. The diagonal is $1/2$ at zero, $-1/2$ at $d$, and zero elsewhere. For even $x$ and odd $y$ set
$$
 k_j(x,y)=1/[\pi(|x-j|+|y-j|)] .
$$
Then $Q(x,y)$ is $k_0+k_d$ for $0<y<d$, $k_0-k_d$ for $y<0$, and $k_d-k_0$ for $y>d$. Indeed before the extra sign, the reflected sine at even $j$ has transformed sign $\operatorname{sign}(y-j)$. Other off-diagonal entries follow by symmetry or vanish at equal parity. The off-diagonal entries are nonnegative.

The operator is trace class. Removing all sites in $[0,d]$ costs finite rank. The remaining two half-lines do not interact. On each, between opposite parities at distances $r,s>0$ from the nearer vacancy the kernel is
$$
 \frac1\pi\int_0^\infty e^{-ur}e^{-us}(1-e^{-2du})\,du .
$$
The integral converges in trace norm by the geometric series for the squared norms. At zero their product of norms is $O(1/u)$, compensated by the last factor. At infinity there is exponential decay.

In particular $\operatorname{tr}Q=0$. By reflection in the original basis the spectrum is symmetric. The projections give $\|Q\|\le1$, so
$$
 F_d=\det(I-Q)\ge0.
$$
For $A=Q+|d\rangle\langle d|$ we have $\|A\|\le1$ and $\operatorname{tr}A=1$, since filling the vacancy still gives an orthogonal projection. A difference $P-R$ of projections has opposite eigenvalue pairs inside $(-1,1)$ away from zero, by anticommutation with $P+R-I$ whose square is $I-(P-R)^2$. Hence
$$
                         \det(I-A)=0. \tag{1}
$$

\newpage

For completeness, $Q$ cannot have eigenvalue one. Its eigenvector would have to vanish at $d$ and also maximize the form of $A$. Taking absolute values gives another such maximizer by nonnegativity, impossible since the graph of $A$ is connected. Every even site connects to any interior odd site, and every exterior odd site connects to an even site. Symmetry excludes eigenvalue minus one as well.

## 3. Two intervals and the reference determinant

Write
$$
 R=\lfloor d/16\rfloor,\qquad B=R+1,\qquad T=\log B .
$$
All estimates are for sufficiently large $d$. At each center $j=0,d$ take the four sequences of sites
$$
 j\pm(2n+\sigma),\qquad 1\le n\le R,\quad \sigma=0,1.
$$
Represent their coordinates by constant functions on $[n,n+1)$ with Lebesgue measure, then apply the unitary change $r=e^s$ with multiplier $e^{s/2}$. This gives four components on $(0,T)$ per center. Operators are extended by zero off embedded lattice subspaces. Keep the six sites $j,j\pm1$ separately. Section 5 specifies the remaining coordinates.

In each group of four let $J$ have entries $1/2$ between opposite parities and zero otherwise, with eigenvalues $1,-1,0,0$. Its positive unit vector is $a=(1,1,1,1)/2$. Put
$$
 k(s)=\frac1{2\pi\cosh(s/2)},\qquad
 \widehat k(\xi)=\operatorname{sech}(\pi\xi).
$$
The transform follows by the beta integral with variable $e^s$. The term from the nearer vacancy has continuum kernel $1/[2\pi(r+r')]$ across opposite parities before taking logarithms. This yields $Jk(s-s')$.

\newpage

Take as reference $D_T$ on each of the two intervals the kernel
$$
 J\sum_{l\in\mathbb Z}[k(s-t+2lT)-k(s+t+2lT)].
$$
It vanishes on the other coordinates. Odd periodic extension gives the sine basis with matrix multipliers $J\operatorname{sech}(\pi^2 n/T)$ for $n\ge1$. Thus $D_T$ is trace class of trace zero, $\|D_T\|<1$, and
$$
 \det(I-D_T)=\prod_{n\ge1}\tanh^4(\pi^2 n/T)
       \sim \frac{4T^2}{\pi^2} e^{-T/2}.                  \tag{2}
$$
To verify the constant put $b=\pi^2/T$. Subtract $\log(x/\sqrt{1+x^2})$ from $\log\tanh x$. The remainder extends smoothly to zero with value zero, decays as $O(x^{-2})$ and has integrable second derivative. Its sum at $nb$ equals its integral divided by $b$ up to $O(b)$ by the trapezoid estimate. The subtracted function has integral $-\pi/2$ by integration by parts. Its sum is $-\tfrac12\log(\sinh(\pi/b)/(\pi/b))$ by the product for the hyperbolic sine. Finally $\int_0^\infty\log\tanh x\,dx=-\pi^2/8$ by expanding the two logarithms in $e^{-2x}$. Combining gives (2).

## 4. Fixed coordinates for both ends

Split each interval into two halves. At the microscopic end use coordinate $s$, and at the macroscopic end use $T-s$. Both distances, generically denoted by $x$, lie in $[0,T/2]$. Embed each half into a fixed copy of $[0,\infty)$, extending by zero. Keep the six special coordinates and the other spaces from Section 5. Write all operators in these fixed spaces, putting
$$
 W(x)=e^{-x/32}
$$
on the half-lines and $W=1$ on all other coordinates.

\newpage

Define $G_T=W(I-D_T)^{-1}W$, including the identity inverse on the unused portions. We claim
$$
 G_T=G-\frac{2}{\pi^2T}LL^*+O(e^{-cT}).                  \tag{3}
$$
The error is in Hilbert–Schmidt norm, hereafter denoted by $\|\cdot\|_2$, and $c>0$ can decrease between estimates. The two columns of $L$ correspond to the two intervals. A column is $xW(x)a$ at the microscopic end, $-xW(x)a$ at the macroscopic end of its interval and zero otherwise.

The operator $G$ is block diagonal between ends, equals identity on all other coordinates and satisfies $G-W^2$ Hilbert–Schmidt. In each half-line block it is the half-line Dirichlet inverse between weights. To specify this and prove (3), the two nontrivial inverse multipliers are
$$
 \begin{aligned}
 (1-\operatorname{sech}\pi\xi)^{-1}&=1+2/(\pi^2\xi^2)+r_+(\xi),\\
 (1+\operatorname{sech}\pi\xi)^{-1}&=1+r_-(\xi).
 \end{aligned}
$$
The remainders, obtained from $1/(\cosh(\pi\xi)-1)$ by pole subtraction and $-1/(\cosh(\pi\xi)+1)$ respectively, are analytic on $|\Im\xi|\le1/2$ and decay there as $O((1+|\xi|)^{-2})$. Their inverse transforms decay exponentially by contour translation. For each remainder use the same odd image formula as for $k$. Up to exponential error after weighting, only the half-line difference of the direct and reflected kernels at each end survives. Indeed for $x,y<T/2$ on opposite ends the nearest distance is at least $T-x-y$, and the weights supply $e^{-(x+y)/32}$. Omitted tails of weighted half-line corrections are exponentially small as well.

The pole uses the Dirichlet Green function of $-\partial_s^2$, namely $\min(s,t)-st/T$. For arguments at the same end this is $\min(x,y)-xy/T$, and across ends it is $xy/T$.

Thus the correction to the two half-line kernels $\min(x,y)$ is precisely the signed outer product in (3). Extending this correction beyond the split costs exponentially little by the weights. These formulas define $G$. In particular $G\ge W^2/2$ by passage from $G_T$.

\newpage

## 5. Convergence of the end perturbations

Use $H=Q$ or $A$. Write
$$
 H=D_T+WE_TW .
$$
In this equation $E_T$ is the conjugated difference using $W^{-1}$ on the full half-intervals $[0,T/2]$ and all extra spaces, extended by zero on unused tails. It is trace class for each finite $T$. We prove
$$
                        \|E_T-E\|_2=O(e^{-cT}).           \tag{4}
$$
The limit is the direct sum of two microscopic blocks and **one** macroscopic block connecting the two centers. Here are precise definitions.

**Microscopic blocks.** Keep all integer distances from one vacancy, with the same four sequences now running to infinity in the cell representation of Section 3. The unweighted operator $H_{\rm mic}$ on the lattice is
$$
 (H_{\rm mic})_{00}=\pm1/2,\qquad
 (H_{\rm mic})_{xy}=\frac1{\pi(|x|+|y|)}
 \quad(x,y\text{ of opposite parity}),
$$
zero otherwise. Use plus at both centers for $A$. For $Q$ change the second to minus. Let $D_\infty$ on each half-line of four components have kernel $J[k(x-y)-k(x+y)]$, vanishing on extra coordinates. The corresponding block of $E$ is $W^{-1}(H_{\rm mic}-D_\infty)W^{-1}$.

**Macroscopic block.** Use the spatial coordinate measured in units of $2B$. The limiting centers are $0,8$. For each parity use Lebesgue measure on the real line. Within distance one of either center use the two sides as separate components at distance $r=e^{-x}$, making the unitary logarithmic change with multiplier $\sqrt r$. This gives the four components per center at the macroscopic ends.

\newpage

Use the remaining regions $(-\infty,-1),(1,7),(9,\infty)$ directly. On these regions identify each remaining lattice coordinate of the corresponding parity with a normalized constant on a cell, in increasing order, starting at the finite boundary on each infinite tail. Use width $1/B$ on the tails and equal widths filling $(1,7)$ in the middle. The latter are $1/B+O(B^{-2})$ since the count per parity is $6B+O(1)$. All assigned points differ from their lattice location divided by $2B$ by $O(1/B)$, uniformly even on the tails.

Before the logarithmic change define $H_{\rm mac}$ between even coordinate $u$ and odd coordinate $v$ by Section 2's sum and differences with centers $0,8$ and with
$$
 \kappa_j(u,v)=\frac1{2\pi(|u-j|+|v-j|)}
$$
in place of $k_j$. Use the transpose in the reverse block and zero on like parities. This kernel is nonnegative. The block of $E$ is $W^{-1}(H_{\rm mac}-D_\infty)W^{-1}$, where $D_\infty$ acts separately at the two macroscopic arms.

### Proof of (4)

Separate out the nearer-vacancy term for pairs in one of the four-component neighborhoods, including the special coordinates at that center. Keep also the special diagonal. These terms agree exactly with the unweighted microscopic operators truncated at radius $B$ in the cell variable. Within the four sequences the unweighted difference from the direct convolution $Jk(s-t)$ in logarithmic coordinates is bounded by
$$
 C\,\frac{e^{(s+t)/2}}{(e^s+e^t)^2}\le C e^{-\max(s,t)}.
$$
Indeed the denominators in cell variables differ by a bounded amount and are comparable. Against a special coordinate the bound is $Ce^{-s/2}$. The reflected images at the near end have bound $Ce^{-(s+t)/2}$. These differences remain square integrable after multiplication by $e^{(s+t)/32}$, with exponentially small tails when either variable exceeds $T/2$. On the finite interval the inverse weights are no larger. Hence they give precisely the two microscopic corrections up to the claimed error.

\newpage

For the rest work in the scaled spatial variables. In the continuum subtract the direct $\kappa_j$ when both variables belong to the unit neighborhood of $j$. This is exactly the same direct convolution removed above, since the map $s\mapsto T-s$ reverses logarithmic coordinates. The remaining kernel is bounded on compact sets, with each remaining denominator bounded away from zero. The inverse weight is $r^{-1/32}$ in the four inner spatial intervals, whose square is integrable there.

Here are the tail and discretization estimates in detail.

* For two variables in the same infinite exterior tail let $u',v'$ be their distances from the adjacent center. The kernel difference of two reciprocals is bounded by $C(1+u'+v')^{-2}$ because the distance sums differ by a constant. Its error under a shift of arguments and centers by $O(B^{-1})$ is at most $CB^{-1}(1+u'+v')^{-2}$ by differentiation. Opposite tails give zero.
* With just one variable in a tail the bound is $C/(1+u')$ using that tail distance. The error is at most $CB^{-1}/(1+u')$, including the relative cell normalization error. In bounded regions both bounds hold with distance zero. In these comparisons the cells are on the prescribed sides of the centers, so the choices of signs are constant. Cell kernels use division by the square root of the two widths. This converts the factor $1/\pi$ at physical distances $2B$ times the scaled distances to $1/(2\pi)$ up to relative error $O(B^{-1})$.
* The preceding bounds are square integrable with both inverse weights. The part with a spatial distance $r<B^{-1/2}$ from a center has weighted Hilbert–Schmidt norm $O(B^{-(1-2/32)/4})$ by integrating $r^{-2/32}$. Thus discarding this part from either comparison costs exponentially little in $T$. On the lattice side the actual inverse weight there is bounded by $r^{-1/32}$. The remaining matrix entries involving one special coordinate have unweighted row norm $O(B^{-1/2})$ by summing the bounded-scale and one-tail estimates, and the inverse weights cost at most $B^{1/32}$. Entries between special sites at different centers are $O(B^{-1})$.

\newpage

This leaves the reflected image at each macroscopic end, which gives exactly the reflected term there up to an exponentially small tail, as at the microscopic ends. All further images have kernel $O(e^{-T/2})$ on the two-variable interval by geometric summation. These estimates prove (4), including the decoupling between the three limiting blocks.

Write $H_\infty=D_\infty+WEW$ on the fixed space. This is exactly the direct sum of the unweighted limits above. It has norm at most one, since on vectors supported on bounded portions of the ends the quadratic forms are limits of those of $H$ by (4) and the image formula. These vectors are dense. The limit acts in the full space, with microscopic operators zero off their embedded lattice spaces.

## 6. The equation on an end

Consider
$$
                  {\cal N}=\ker(I-EG).
$$
We use the real space when discussing signs. All operators are real, so complexification preserves the dimensions. For $f\in{\cal N}$ put
$$
                    u=W^{-1}G f .
$$
Then $f=EWu$ and
$$
 (I-D_\infty)u=W f,\qquad H_\infty u=u.                 \tag{5}
$$
On each arm $u$ is a constant times $a$ plus a remainder that is square integrable with a small positive exponential weight. The coefficient is
$$
                \frac{2}{\pi^2}\int_0^\infty yW(y)a^* f(y)\,dy .       \tag{6}
$$
On the other coordinates it is square integrable. Indeed the inverse from Section 4 applied to $Wf$ has precisely these properties. The pole contributes $\min(x,y)$, whose replacement by $y$ costs an exponentially decaying error, and the regular convolutions preserve exponential square integrability at a sufficiently small exponent. Identity (5) follows from the sine multipliers. More explicitly, for compactly supported inputs the odd extension of the pole term solves the second derivative equation on the line. Multiplication by $1-\widehat k$, vanishing quadratically at zero, removes its pole, giving the inverse identity with the regular terms. Approximate general weighted inputs in these formulas by truncation.

\newpage

Conversely any solution of $H_\infty u=u$ of the stated form gives a member $f=EWu$ of ${\cal N}$ with $G f=Wu$. To see this, the difference from $W^{-1}G f$ solves the homogeneous reference equation. Odd extension on each arm gives a tempered distribution annihilated by $I-J\widehat k$. Its Fourier support lies at zero, so it is a polynomial in position. The growth class and oddness force zero. On the other coordinates the homogeneous reference equation simply sets the difference to zero. Here and in (5) the integral operations on this growth class are well defined by the weighted bounds or exponential decay of $k$.

### Microscopic ends

At the positive microscopic end the sequence
$$
 u(0)=2,\qquad u(x)=c_{\lfloor |x|/2\rfloor}\ (x\ne0),
 \qquad c_j=4^{-j}\binom{2j}{j}
$$
satisfies $H_{\rm mic}u=u$. In fact
$$
 \sum_{j\ge0}\frac{c_j}{n+j+1/2}=
 \int_0^1 t^{n-1/2}(1-t)^{-1/2}dt=\pi c_n .
$$
The two sides of the line supply the factor two, replaced at index zero by the value $u(0)$. By Stirling, in logarithmic coordinates all four components tend to $1/\sqrt\pi$ with error $O(e^{-x})$. This gives a nonzero member of ${\cal N}$ with nonzero moment (6).

It is unique up to scale. Any other solution from (5) lies on the embedded lattice by the kernel equation and differs from a multiple of this one by an $\ell^2$ eigenvector. There is no such nonzero vector. For a finitely supported $v$ and the positive sequence $u$ above,
$$
 \langle v,(I-H_{\rm mic})v\rangle=
 \tfrac12\sum_{i,j}(H_{\rm mic})_{ij}u_i u_j
       |v_i/u_i-v_j/u_j|^2.
$$
This extends to square summable vectors by expansion, since the pure squares are summable. An eigenvector must be proportional to $u$ by connectivity, which is impossible in $\ell^2$.
\newpage

For the negative microscopic end a term $|v_0|^2$ is added to this nonnegative form. This rules out even the solutions with a nonzero constant at infinity. We supply the cutoff argument next.

## 7. The macroscopic equation

Let $\chi_n$ be one on all extra coordinates and up to distance $n$ along the logarithmic arms, decreasing linearly to zero from $n$ to $2n$. For microscopic lattice cells take its value at the logarithm of the left cell boundary. If $H_\infty u=u$ as in (5), then
$$
              \langle\chi_n u,(I-H_\infty)\chi_n u\rangle=o(1).       \tag{7}
$$
Indeed by symmetry and (5) the left side is the integral of
$$
 \tfrac12 H_\infty(x,y)u(x)u(y)(\chi_n(x)-\chi_n(y))^2
$$
including sums over components. All terms before symmetrization are integrable at fixed $n$. The $WEW$ part tends to zero by dominated convergence using $Wu\in L^2$ and (4). For $D_\infty$ the kernel is bounded by $Ce^{-|x-y|/2}$ on an arm. The squared cutoff difference there is bounded by $C(1+|x-y|)^2/n^2$ and vanishes if both distances exceed $2n+1$. Using $2|u(x)u(y)|\le |u(x)|^2+|u(y)|^2$ and the constant plus square integrable description gives $O(1/n)$. This proves (7). On the negative microscopic block the added term forces $u_0=0$ and the nonnegative edge squares force all ratios equal by Fatou. Thus that block gives no solution.

### Sign and dimension

On the macroscopic block the kernel is nonnegative. Replacing $\chi_n u$ by its absolute value can only decrease the form, which stays nonnegative by the norm bound. By (7) and Fatou there are no interactions between sets where a real solution has opposite strict signs. More explicitly $H_{\rm mac}|u|\ge |u|$, with equality wherever $u\ne0$ almost everywhere, by the equality condition in the triangle inequality there.

\newpage

To include its zero set, note that
$$
 \|(I-H_{\rm mac})|\chi_n u|\|^2
 \le 2\langle|\chi_n u|,(I-H_{\rm mac})|\chi_n u|\rangle\longrightarrow0.
$$
Taking an almost everywhere convergent subsequence and using monotone convergence for the nonnegative kernel gives $H_{\rm mac}|u|=|u|$. In spatial coordinates all even points couple to every odd point in $(0,8)$, and exterior odd points couple to even points inside. Thus any nonzero nonnegative solution is strictly positive almost everywhere, by iterating the equation. The positive and negative parts of $u$ are themselves solutions, hence one vanishes. The solution space in (5) on this block has dimension at most one, since two nonproportional strictly positive functions have a sign-changing linear combination.

### Nonzero moments on both arms

A positive solution cannot have zero coefficient (6) on even one arm. On that arm use a test function $\phi(x)a$ with $\phi(x)=(x-R_0)_+$ and $R_0$ large, zero elsewhere. On the arm the macroscopic kernel differs from $Jk(x-y)$ by at most $C e^{-(x+y)/2}$ componentwise. This follows from the bounded other-center term in Section 5. For $x\ge R_0$,
$$
 \int_0^\infty k(x-y)\phi(y)\,dy-\phi(x)
 =\int_{-\infty}^{R_0}k(x-y)(R_0-y)\,dy
 \ge c e^{-(x-R_0)/2},
$$
using the zero first moment and unit mass of $k$. The error after integrating the other-center term is at most $C'e^{-(x+R_0)/2}$. Consequently $(H_{\rm mac}-I)(\phi a)$ is strictly positive there in each component, and nonnegative elsewhere. If the coefficient on this arm vanished, $u$ would have exponential square integrability there. Hence $\langle u,\phi a\rangle$ would be finite. Symmetry, Tonelli and the equation imply $\langle u,H_{\rm mac}(\phi a)\rangle=\langle u,\phi a\rangle$, a contradiction. In particular the two moments are both strictly positive for a positive solution.

\newpage

## 8. A finite-dimensional test and the exact zero

For clarity, the weighted determinant comparison uses the regularized determinant
$$
 \det{}_2(I-X)=\det((I-X)e^X)
$$
for Hilbert–Schmidt $X$. The operator inside the last determinant differs from identity by trace class by the power series starting at order two. This also gives analyticity and local Lipschitz continuity in Hilbert–Schmidt norm by the usual trace-norm continuity bound for Fredholm determinants. For trace class $X$ the correction factor to the ordinary determinant is $e^{\operatorname{tr} X}$.

For $H$ either $Q$ or $A$, write $\tau=\operatorname{tr}H$, respectively zero or one. Factoring out the reference and cycling the factors gives exactly
$$
 \frac{\det(I-H)}{\det(I-D_T)}
  =\det(I-E_T G_T)
  =\det{}_2(I-E_T G_T)
      \exp[-\tau-\operatorname{tr} E_T(G_T-W^2)] .          \tag{8}
$$
Indeed $\operatorname{tr} E_T W^2=\operatorname{tr}(H-D_T)=\tau$. For $z=2/(\pi^2 T)$ put $G(z)=G-zLL^*$ and define
$$
 {\cal D}_H(z)=\det{}_2(I-EG(z))
      \exp[-\tau-\operatorname{tr} E(G(z)-W^2)] .            \tag{9}
$$
By (3) and (4) the last expression of (8) differs from (9) by $O(e^{-cT})$, since products of Hilbert–Schmidt errors and bounded Hilbert–Schmidt factors are small in trace norm. The subscript in (9) selects the limiting blocks and trace. No dependence on $d$ remains in this function.

In fact (9) is a polynomial of degree at most two. Approximate $E$ in Hilbert–Schmidt norm by finite rank $E_j$. For the approximants (9) is an ordinary determinant times $\exp[-\tau+\operatorname{tr} E_j W^2]$. Only two columns of the perturbation are needed, so multilinearity gives the degree bound. Pointwise convergence preserves this polynomial space.

\newpage

**Order of vanishing.** If $L^*$ is injective on $\mathcal N=\ker(I-EG)$, the order of (9) at zero equals $\dim\mathcal N$, counting a nonzero value as order zero. To verify this, the adjoint nullspace of $I-EG$ is $G\mathcal N$ by self-adjointness of $E,G$, the lower form bound for $G$ and Fredholm index zero. Pairing the perturbation $ELL^*$ between the two nullspaces gives
$$
 \langle Gf,ELL^*g\rangle=\langle L^*f,L^*g\rangle,
 \qquad f,g\in\mathcal N .
$$
This pairing is nonsingular by hypothesis. Here is a determinant justification. The ordinary trace-class perturbation of identity
$$
 Y(z)=(I-EG(z))e^{EG(z)}
$$
has the same adjoint nullspace at zero and right nullspace $\mathcal N$, since the exponential acts as multiplication by $e$ on $\mathcal N$. The derivative pairing gains just that factor, as the differentiated exponential term pairs to zero. Add a finite-rank map $P$ taking the right nullspace isomorphically onto the adjoint nullspace and zero on its orthogonal complement. Then $Y(0)+P$ is invertible. For $Y(z)(Y(0)+P)^{-1}$ the constant term is identity on the range of $Y(0)$ and zero on its orthogonal complement. In this decomposition the invertible diagonal block stays invertible, and the other Schur complement has a nonsingular linear term by the pairing. Triangular factorization, with identity-plus-finite-rank off-diagonal factors of determinant one, proves the stated order.

**Why the macroscopic solution exists.** Suppose this block had zero nullspace. Apply the order test to $A$. Both microscopic blocks are positive type, each contributing one independent nonzero moment on its own interval. Hence $L^*$ is injective on the two-dimensional nullspace and (9) has a nonzero quadratic leading term. By (8) the ratio would be nonzero for large $T$, contradicting (1). Thus the macroscopic nullspace has dimension exactly one.

\newpage

## 9. The prefactor

For $Q$ only the first microscopic solution remains. The macroscopic block is unchanged. Its solution gives a nonzero moment on the second interval by Section 7, whereas the microscopic solution has zero moment there. The two moment vectors are independent. Applying Section 8 to $Q$ yields
$$
 {\cal D}_Q(z)=b z^2,\qquad b\ne0 .
$$
By (8) and positivity of both finite determinants, $b>0$. Therefore (2) gives
$$
 F_d\sim \frac{4T^2}{\pi^2}e^{-T/2}\, b
                  \left(\frac{2}{\pi^2 T}\right)^2 .
$$
Since $d e^{-T}\to16$, the answer is
$$
                  \boxed{\displaystyle
                   \lim_{d\to\infty,\ d\ {\rm even}}\sqrt d\,F_d
                       =\frac{64}{\pi^6}{\cal D}_Q(1)>0 .}
$$
The polynomial evaluation at one supplies an expression in fixed operators. We make no claim of a numerical enclosure for it.

### Context and limits

The sign change, trace-class decomposition and central binomial sequence also appear in our [original work](https://github.com/OpenRSI-Foundation/physics-commons/issues/14215). The comparison in that work allowed a growing error in the logarithm of the determinant. Keeping the end corrections in (8) is essential for the constant. The artificial reference uses the odd-extension inverse directly. For related work on actual truncated convolutions with singular symbols, see H. Widom, [On the Inverse and Determinant of Certain Truncated Wiener-Hopf Operators](https://arxiv.org/abs/math/0605076v3), introduction. No asymptotic theorem for those operators is used here.

The proof concerns the stated infinite half-filled chain at even displacement. It does not address a change of filling or boundary scattering law, or a thermodynamic limit taken jointly with the displacement.
